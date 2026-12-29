/*!
 * \file algebraical/poly/factor.hpp
 * \brief The factorisation of a \ref algebraical::polynomial "polynomial": its square-free decomposition (Yun's
 *        algorithm over the integers and the rationals, its variant with `p`-th roots over `GF(p)`), its
 *        factorisation into irreducibles over `GF(p)` (distinct-degree, then Cantor and Zassenhaus's equal-degree
 *        splitting) and over the integers and the rationals (Zassenhaus's: a factorisation modulo a prime, lifted by
 *        Hensel's lemma past Mignotte's bound, whose factors are recombined), and the irreducibility test over
 *        `GF(p)`.
 *
 *        Over the integers Zassenhaus's recombination tries the subsets of the modular factors by increasing size, so
 *        its worst case is exponential in their number (the Swinnerton-Dyer polynomials, irreducible over the integers,
 *        split into linear factors modulo every prime); from ten modular factors, van Hoeij's lattice reduction replaces it:
 *        the traces of the factors, reduced by LLL, give the recombination without trying the subsets.
 */
#ifndef ALGEBRAICAL_POLY_FACTOR_HPP
#define ALGEBRAICAL_POLY_FACTOR_HPP

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/random.hpp"
#include "../core/stop.hpp"
#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../matrix/functions.hpp"
#include "../matrix/lattice.hpp"
#include "../ntheory/primes.hpp"
#include "../rational/value.hpp"
#include "functions.hpp"
#include "polynomial.hpp"

namespace algebraical {

  //! \brief A factor and its multiplicity. \tparam R The coefficient ring.
  template <ring R>
  struct polynomial_factor
  {
    polynomial<R> factor;       //!< The factor.
    std::uint64_t multiplicity; //!< Its multiplicity, positive.

    //! \brief Equality of both members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const polynomial_factor& other) const = default;
  };

  /*!
   * \brief A polynomial as a unit (a constant) times a product of factors with their multiplicities:
   *        `p = unit · Π factor^multiplicity`.
   *
   *        Over the integers, the unit is the content with the sign of the leading coefficient and each factor is
   *        primitive with a positive leading coefficient; over the rationals and `GF(p)`, the unit is the leading
   *        coefficient and each factor is monic. The zero polynomial is the unit zero with no factor.
   * \tparam R The coefficient ring.
   */
  template <ring R>
  struct polynomial_factorization
  {
    R                                   unit;    //!< The constant factor.
    std::vector<polynomial_factor<R>>   factors; //!< The factors, each of degree at least 1.

    //! \brief Equality of both members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const polynomial_factorization& other) const = default;
  };

  namespace detail {

    //! \brief A product of the irreducible factors of one degree. \see distinct_degree
    struct degree_part
    {
      polynomial<zmod> product; //!< The product, monic.
      std::int64_t     degree;  //!< The degree of each of its irreducible factors.
    };

    //! \brief A factorisation in progress by Hensel's lemma: `f ≡ g · h` and `s · g + t · h ≡ 1`.
    struct hensel_pair
    {
      polynomial<zmod> g; //!< The first factor, led by `f`'s leading coefficient.
      polynomial<zmod> h; //!< The second factor, monic.
      polynomial<zmod> s; //!< `g`'s Bézout coefficient.
      polynomial<zmod> t; //!< `h`'s Bézout coefficient.
    };

    //! \brief A square-free polynomial's monic factors modulo a prime. \see choose_prime
    struct modular_image
    {
      integer                       prime;   //!< The prime.
      std::vector<polynomial<zmod>> factors; //!< The monic irreducible factors modulo it.
    };

    //! \brief Throws unless a residue polynomial's modulus is prime. \param[in] p The polynomial.
    //! \throws std::domain_error when it is not.
    constexpr void require_prime_modulus(const polynomial<zmod>& p)
    {
      if (!ntheory::is_prime(p.context())) {
        throw std::domain_error {"polynomial: factorisation needs a prime modulus"};
      }
    }

    //! \brief The representatives in `[0, n)` of a residue polynomial's coefficients. \param[in] p The polynomial.
    //! \return Them, the constant first.
    [[nodiscard]] constexpr std::vector<integer> values(const polynomial<zmod>& p)
    {
      std::vector<integer> out;
      out.reserve(p.coefficients().size());
      for (const zmod& c : p.coefficients()) {
        out.push_back(c.value());
      }
      return out;
    }

    //! \brief The image of an integer polynomial modulo `n`. \param[in] p The polynomial. \param[in] n The modulus.
    //! \return `p mod n`.
    [[nodiscard]] constexpr polynomial<zmod> reduce(const polynomial<integer>& p,
                                                    const integer&             n)
    {
      return polynomial<zmod>::from_integers(p.coefficients(), n);
    }

    //! \brief A residue polynomial's representatives in `[0, n)` read modulo another modulus.
    //! \param[in] p The polynomial. \param[in] n The new modulus. \return The polynomial modulo `n`.
    [[nodiscard]] constexpr polynomial<zmod> rebase(const polynomial<zmod>& p,
                                                    const integer&          n)
    {
      return polynomial<zmod>::from_integers(values(p), n);
    }

    //! \brief A residue polynomial's representatives in `(−n/2, n/2]`, as integers. \param[in] p The polynomial.
    //! \return The integer polynomial.
    [[nodiscard]] constexpr polynomial<integer> symmetric(const polynomial<zmod>& p)
    {
      const integer&       n {p.context()};
      std::vector<integer> out;
      out.reserve(p.coefficients().size());
      for (const zmod& c : p.coefficients()) {
        integer v {c.value()};
        if ((v << 1U) > n) {
          v -= n;
        }
        out.push_back(std::move(v));
      }
      return polynomial<integer> {std::move(out)};
    }

    //! \brief The primitive part of a rational polynomial, as an integer polynomial: `p / content(p)`, its
    //!        coefficients coprime integers, the sign kept. \param[in] p The polynomial, nonzero.
    //! \return The integer polynomial.
    [[nodiscard]] constexpr polynomial<integer> integer_part(const polynomial<rational>& p)
    {
      const rational       scale {rational {1} / content(p)};
      std::vector<integer> out;
      out.reserve(p.coefficients().size());
      for (const rational& c : p.coefficients()) {
        out.push_back((c * scale).numerator());
      }
      return polynomial<integer> {std::move(out)};
    }

    //! \brief An integer polynomial, monic over the rationals. \param[in] p The polynomial, nonzero.
    //! \return `p / lc(p)`.
    [[nodiscard]] constexpr polynomial<rational> monic_rational(const polynomial<integer>& p)
    {
      std::vector<rational> out;
      out.reserve(p.coefficients().size());
      for (const integer& c : p.coefficients()) {
        out.emplace_back(c, p.leading());
      }
      return polynomial<rational> {std::move(out)};
    }

    //! \brief The quotient over the integers of `a` by a divisor known to divide it. \param[in] a The dividend.
    //! \param[in] b The divisor. \return `a / b`.
    [[nodiscard]] constexpr polynomial<integer> divide_known(const polynomial<integer>& a,
                                                             const polynomial<integer>& b)
    {
      return divide_if_exact(a, b).value_or(polynomial<integer> {});
    }

    //! \brief Factors ordered by degree, then by their coefficients from the leading one down.
    //! \param[in] a,b The factors. \param[in] key The coefficients' order key. \return Whether `a` comes first.
    template <ring R, class Key>
    [[nodiscard]] constexpr bool precedes(const polynomial_factor<R>& a,
                                          const polynomial_factor<R>& b,
                                          Key                         key)
    {
      if (a.factor.degree() != b.factor.degree()) {
        return a.factor.degree() < b.factor.degree();
      }
      return std::ranges::lexicographical_compare(a.factor.coefficients() | std::views::reverse,
                                                  b.factor.coefficients() | std::views::reverse,
                                                  std::ranges::less {},
                                                  key,
                                                  key);
    }

    /*!
     * \brief Yun's square-free decomposition of a primitive integer polynomial with a positive leading coefficient:
     *        `f = Π a_i^i`, the `a_i` square-free and pairwise coprime. Every division is exact (Gauss's lemma: each
     *        divisor is primitive and divides in `Q[x]`).
     * \param[in] f The polynomial, of degree at least 1.
     * \return The `a_i` of degree at least 1, with `i`, by increasing `i`.
     */
    [[nodiscard]] constexpr std::vector<polynomial_factor<integer>> yun(const polynomial<integer>& f)
    {
      std::vector<polynomial_factor<integer>> out;
      const polynomial<integer>               slope {derivative(f)};
      const polynomial<integer>               a     {gcd(f, slope)};
      polynomial<integer>                     b     {divide_known(f, a)};
      polynomial<integer>                     c     {divide_known(slope, a)};
      std::uint64_t                           i     {1};
      while (b.degree() > 0) {
        const polynomial<integer> e {c - derivative(b)};
        polynomial<integer>       g {gcd(b, e)};
        b = divide_known(b, g);
        c = divide_known(e, g);
        if (g.degree() > 0) {
          out.push_back({.factor = std::move(g), .multiplicity = i});
        }
        ++i;
      }
      return out;
    }

    //! \brief The polynomial whose `p`-th power is `c(x) = g(x^p)` over `GF(p)`, the Frobenius being the identity on
    //!        `GF(p)`: `g`'s coefficients are `c`'s at the multiples of `p`. \param[in] c The polynomial.
    //! \param[in] p The characteristic. \return `g`.
    [[nodiscard]] constexpr polynomial<zmod> pth_root(const polynomial<zmod>& c,
                                                      std::uint64_t           p)
    {
      std::vector<zmod> out;
      for (std::size_t k {0}; k < c.coefficients().size(); k += static_cast<std::size_t>(p)) {
        out.push_back(c.coefficients()[k]);
      }
      return polynomial<zmod> {std::move(out), c.context()};
    }

    /*!
     * \brief The square-free decomposition over `GF(p)` of a monic polynomial: Yun's loop on the factors whose
     *        multiplicity `p` does not divide, then the same on the `p`-th root of what remains, the multiplicities
     *        times `p`.
     * \param[in] f The polynomial, monic, modulo a prime. \param[in] stop Polled at each GCD; none by default.
     * \return The square-free and pairwise coprime monic factors with their multiplicities, by increasing
     *         multiplicity. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<polynomial_factor<zmod>> square_free_modular(polynomial<zmod> f,
                                                                                     stop_flag        stop = nullptr)
    {
      std::vector<polynomial_factor<zmod>> out;
      std::uint64_t                        scale {1};
      while (f.degree() > 0) {
        algebraical::detail::throw_if_stopped(stop);
        polynomial<zmod> c {gcd(f, derivative(f), stop)};
        polynomial<zmod> w {f / c};
        std::uint64_t    i {1};
        while (w.degree() > 0) {
          algebraical::detail::throw_if_stopped(stop);
          polynomial<zmod> y {gcd(w, c, stop)};
          polynomial<zmod> z {w / y};
          if (z.degree() > 0) {
            out.push_back({.factor = std::move(z), .multiplicity = i * scale});
          }
          c = c / y;
          w = std::move(y);
          ++i;
        }
        // What remains is a p-th power: p is at most its degree, so one limb.
        if (c.degree() > 0) {
          const std::uint64_t p {f.context().limbs()[0]};
          scale *= p;
          f      = pth_root(c, p);
        }
        else {
          f = std::move(c);
        }
      }
      std::ranges::sort(out, {}, &polynomial_factor<zmod>::multiplicity);
      return out;
    }

    //! \brief A polynomial modulo `x^count`: its first coefficients. \param[in] p The polynomial.
    //! \param[in] count The coefficient count. \return `p mod x^count`.
    [[nodiscard]] constexpr polynomial<zmod> truncate(const polynomial<zmod>& p,
                                                      std::size_t             count)
    {
      const std::vector<zmod>& c   {p.coefficients()};
      const auto               end {static_cast<std::ptrdiff_t>(std::min(count, c.size()))};
      return polynomial<zmod> {std::vector<zmod>(c.begin(), std::next(c.begin(), end)), p.context()};
    }

    //! \brief A polynomial's coefficients reversed within a length: `x^(length − 1) · p(1/x)`. \param[in] p The
    //! polynomial, of degree below `length`. \param[in] length The length. \return The reversal.
    [[nodiscard]] constexpr polynomial<zmod> reverse(const polynomial<zmod>& p,
                                                     std::size_t             length)
    {
      std::vector<zmod> out(length, p.zero());
      for (std::size_t k {0}; k < p.coefficients().size(); ++k) {
        out[length - 1 - k] = p.coefficients()[k];
      }
      return polynomial<zmod> {std::move(out), p.context()};
    }

    /*!
     * \brief The inverse of a power series by Newton's iteration, `g ← g + g · (1 − h · g)`, each step doubling the
     *        precision.
     * \param[in] h The series, its constant term a unit.
     * \param[in] count The precision, at least 1.
     * \return `h^(−1) mod x^count`.
     */
    [[nodiscard]] constexpr polynomial<zmod> series_inverse(const polynomial<zmod>& h,
                                                            std::size_t             count)
    {
      const polynomial<zmod> one    {one_like(h)};
      polynomial<zmod>       g      {std::vector<zmod> {h.one() / h.coefficient(0)}, h.context()};
      std::size_t            length {1};
      while (length < count) {
        length = std::min(2 * length, count);
        const polynomial<zmod> e {one - truncate(truncate(h, length) * g, length)};
        g = truncate(g + (g * e), length);
      }
      return g;
    }

    //! \brief The modulus degree from which \ref reduce divides by Newton's method rather than the schoolbook's.
    inline constexpr std::int64_t newton_threshold {16};

    //! \brief A monic modulus with the inverse of its reversal, which reduces by two products (Newton's division).
    struct reducer
    {
      polynomial<zmod> modulus; //!< `m`, monic, of degree `n`.
      polynomial<zmod> inverse; //!< `rev(m)^(−1) mod x^n`, from \ref newton_threshold on (zero below).
    };

    //! \brief The reducer of a monic modulus. \param[in] m The modulus, monic, of degree at least 1.
    //! \return It.
    [[nodiscard]] constexpr reducer make_reducer(const polynomial<zmod>& m)
    {
      reducer r {.modulus = m, .inverse = zero_like(m)};
      if (m.degree() >= newton_threshold) {
        const auto n {static_cast<std::size_t>(m.degree())};
        r.inverse = series_inverse(reverse(m, n + 1), n);
      }
      return r;
    }

    /*!
     * \brief `a mod m` by Newton's division: the quotient's top coefficients are those of `rev(a) · rev(m)^(−1)`.
     * \param[in] a The polynomial, of degree below `2n`.
     * \param[in] r The modulus's reducer.
     * \return The remainder, of degree below `n`.
     */
    [[nodiscard]] constexpr polynomial<zmod> reduce(const polynomial<zmod>& a,
                                                    const reducer&          r)
    {
      const std::int64_t n {r.modulus.degree()};
      if (a.degree() < n) {
        return a;
      }
      if (n < newton_threshold) {
        return a % r.modulus;
      }
      const auto             length   {static_cast<std::size_t>(a.degree() + 1)};
      const std::size_t      count    {length - static_cast<std::size_t>(n)};
      const polynomial<zmod> quotient {
        reverse(truncate(truncate(reverse(a, length), count) * truncate(r.inverse, count), count), count)};
      return a - (quotient * r.modulus);
    }

    //! \brief `base^e mod m` by squaring. \param[in] base The base, reduced modulo `m`. \param[in] e The exponent.
    //! \param[in] r The modulus's reducer. \param[in] stop Polled at each squaring; none by default.
    //! \return The power, reduced. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr polynomial<zmod> power_mod(const polynomial<zmod>& base,
                                                       const integer&          e,
                                                       const reducer&          r,
                                                       stop_flag               stop = nullptr)
    {
      polynomial<zmod> out {one_like(base)};
      for (std::size_t i {e.bit_length()}; i > 0; --i) {
        algebraical::detail::throw_if_stopped(stop);
        out = reduce(out * out, r);
        if (e.test_bit(i - 1)) {
          out = reduce(out * base, r);
        }
      }
      return out;
    }

    /*!
     * \brief The Frobenius map `h ↦ h^p` modulo `m` as a table: `x^(i·p) mod m` for `i < n`, each packed into one
     *        integer by Kronecker's substitution, so that `h^p = Σ h_i · x^(i·p)` (the `h_i` are fixed by the
     *        Frobenius) is a sum of integer multiples, unpacked and reduced once.
     */
    struct frobenius_table
    {
      std::vector<integer> rows;  //!< `x^(i·p) mod m`, packed.
      std::size_t          width; //!< The bit width of a place, room for a sum of `n` products below `p²`.
      integer              p;     //!< The characteristic.
    };

    //! \brief The Frobenius table modulo a monic `m`. \param[in] r The modulus's reducer. \param[in] stop Polled
    //! at each squaring and row; none by default. \return The table. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr frobenius_table make_frobenius(const reducer& r,
                                                           stop_flag      stop = nullptr)
    {
      const integer&         p     {r.modulus.context()};
      const auto             n     {static_cast<std::size_t>(r.modulus.degree())};
      const polynomial<zmod> x     {reduce(polynomial<zmod>::monomial(r.modulus.one(), 1), r)};
      const polynomial<zmod> xp    {power_mod(x, p, r, stop)};
      frobenius_table        table {.rows = {}, .width = (2 * p.bit_length()) + static_cast<std::size_t>(std::bit_width(n)) + 2, .p = p};
      polynomial<zmod>       row   {one_like(x)};
      for (std::size_t i {0}; i < n; ++i) {
        algebraical::detail::throw_if_stopped(stop);
        table.rows.push_back(kronecker_pack(values(row), table.width));
        row = reduce(row * xp, r);
      }
      return table;
    }

    //! \brief `h^p mod m` from the Frobenius table. \param[in] h The polynomial, reduced modulo `m`.
    //! \param[in] table The table. \return `h^p mod m`.
    [[nodiscard]] constexpr polynomial<zmod> frobenius(const polynomial<zmod>& h,
                                                       const frobenius_table&  table)
    {
      integer sum;
      for (std::size_t i {0}; i < h.coefficients().size(); ++i) {
        sum += h.coefficients()[i].value() * table.rows[i];
      }
      return polynomial<zmod>::from_integers(kronecker_unpack(sum, table.rows.size(), table.width), table.p);
    }

    /*!
     * \brief The distinct-degree factorisation of a monic square-free polynomial over `GF(p)`: for `d = 1, 2, …`,
     *        `gcd(f, x^(p^d) − x)` is the product of its irreducible factors of degree `d`, each divided out in turn;
     *        what is left once `2d` passes its degree is irreducible. The powers `x^(p^d)` are taken modulo the
     *        whole `f`, by its Frobenius table, which serves for every divisor of it.
     * \param[in] f The polynomial, monic, square-free, of degree at least 1, modulo a prime.
     * \param[in] stop A flag that stops it, polled at each degree; none by default.
     * \return The products of the factors of each degree present, by increasing degree.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<degree_part> distinct_degree(const polynomial<zmod>& f,
                                                                     stop_flag               stop = nullptr)
    {
      std::vector<degree_part> out;
      const reducer            r     {make_reducer(f)};
      const frobenius_table    table {make_frobenius(r, stop)};
      const polynomial<zmod>   x     {polynomial<zmod>::monomial(f.one(), 1)};
      polynomial<zmod>         h     {reduce(x, r)};
      polynomial<zmod>         rest  {f};
      std::int64_t             d     {0};
      while (2 * (d + 1) <= rest.degree()) {
        algebraical::detail::throw_if_stopped(stop);
        ++d;
        h = frobenius(h, table);
        polynomial<zmod> g {gcd(rest, h - x, stop)};
        if (g.degree() > 0) {
          rest                    = rest / g;
          out.push_back({.product = std::move(g), .degree = d});
        }
      }
      if (rest.degree() > 0) {
        const std::int64_t degree {rest.degree()};
        out.push_back({.product = std::move(rest), .degree = degree});
      }
      return out;
    }

    //! \brief A random polynomial over `GF(p)` with `count` coefficients. \param[in,out] random The generator.
    //! \param[in] count The coefficient count. \param[in] p The modulus. \return The polynomial.
    [[nodiscard]] constexpr polynomial<zmod> random_polynomial(splitmix64&    random,
                                                               std::size_t    count,
                                                               const integer& p)
    {
      std::vector<integer> values;
      values.reserve(count);
      std::vector<limb> digits(p.limbs().size() + 1);
      for (std::size_t k {0}; k < count; ++k) {
        for (limb& digit : digits) {
          digit = random.next();
        }
        values.push_back(integer::from_limbs(digits));
      }
      return polynomial<zmod>::from_integers(values, p);
    }

    /*!
     * \brief Cantor and Zassenhaus's equal-degree factorisation over `GF(p)`: a random `a` splits `f` by
     *        `gcd(f, a^((p^d − 1)/2) − 1)` for an odd `p` and by `gcd(f, a + a² + a⁴ + … + a^(2^(d − 1)))` (the
     *        trace) for `p = 2`, each with probability at least one half; the parts are split in turn. The generator
     *        has a fixed seed, so the factors come in the same order on every run.
     * \param[in] f The polynomial, monic, the product of distinct irreducibles of degree `d`, modulo a prime.
     * \param[in] d The degree of its factors.
     * \param[out] out Receives the irreducible factors, monic.
     * \param[in] stop A flag that stops it, polled at each split tried, each squaring of the power and each term of
     *            the trace; none by default.
     * \throws algebraical::stopped when `stop` is set.
     */
    constexpr void equal_degree(const polynomial<zmod>&        f,
                                std::int64_t                   d,
                                std::vector<polynomial<zmod>>& out,
                                stop_flag                      stop = nullptr)
    {
      const integer&                p       {f.context()};
      const bool                    two     {p == 2};
      integer                       half    {};
      if (!two && f.degree() != d) { // (p^d − 1) / 2, needed only to split, and not by the trace for p = 2
        half = (pow(p, exponent(d)) - 1) >> 1U;
      }
      splitmix64                    random  {0x9E3779B97F4A7C15ULL};
      std::vector<polynomial<zmod>> pending {f};
      while (!pending.empty()) {
        algebraical::detail::throw_if_stopped(stop);
        polynomial<zmod> u {std::move(pending.back())};
        pending.pop_back();
        if (u.degree() == d) {
          out.push_back(std::move(u));
        }
        else {
          const reducer          r {make_reducer(u)};
          const polynomial<zmod> a {random_polynomial(random, static_cast<std::size_t>(u.degree()), p)};
          polynomial<zmod>       b {a};
          if (two) {
            polynomial<zmod> square {a};
            for (std::int64_t i {1}; i < d; ++i) {
              algebraical::detail::throw_if_stopped(stop);
              square = reduce(square * square, r);
              b     += square;
            }
          }
          else {
            b = power_mod(a, half, r, stop) - one_like(u);
          }
          polynomial<zmod> g {gcd(u, b, stop)};
          if (g.degree() > 0 && g.degree() < u.degree()) {
            pending.push_back(u / g);
            pending.push_back(std::move(g));
          }
          else {
            pending.push_back(std::move(u));
          }
        }
      }
    }

    //! \brief The irreducible factors over `GF(p)` of a monic square-free polynomial. \param[in] f The polynomial,
    //! monic, square-free, of degree at least 1, modulo a prime. \param[in] stop A flag that stops it; none by
    //! default. \return Its monic irreducible factors. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr std::vector<polynomial<zmod>> factor_square_free_modular(const polynomial<zmod>& f,
                                                                                     stop_flag               stop = nullptr)
    {
      std::vector<polynomial<zmod>> out;
      for (const degree_part& part : distinct_degree(f, stop)) {
        equal_degree(part.product, part.degree, out, stop);
      }
      return out;
    }

    /*!
     * \brief A prime modulo which a square-free primitive integer polynomial keeps its degree and stays square-free,
     *        with its factors there: of the first three such odd primes, the one with the fewest factors, which
     *        bounds the recombination's work.
     * \param[in] f The polynomial, square-free, primitive, of degree at least 2. \param[in] stop Polled at each prime.
     * \return The prime and the monic factors modulo it.
     */
    [[nodiscard]] constexpr modular_image choose_prime(const polynomial<integer>& f,
                                                       stop_flag                  stop)
    {
      modular_image best  {.prime = integer {}, .factors = {}};
      integer       p     {2};
      std::size_t   tries {0};
      while (tries < 3 && best.factors.size() != 1) {
        algebraical::detail::throw_if_stopped(stop);
        p = ntheory::next_prime(p);
        if (!(f.leading() % p).is_zero()) {
          const polynomial<zmod> image {monic(reduce(f, p))};
          if (gcd(image, derivative(image)).degree() == 0) {
            std::vector<polynomial<zmod>> factors {factor_square_free_modular(image)};
            ++tries;
            if (best.factors.empty() || factors.size() < best.factors.size()) {
              best = {.prime = p, .factors = std::move(factors)};
            }
          }
        }
      }
      return best;
    }

    /*!
     * \brief One step of Hensel's lemma, quadratic (von zur Gathen and Gerhard, algorithm 15.10): from a
     *        factorisation `f ≡ g · h` modulo `m` with `s · g + t · h ≡ 1`, `h` monic, the same modulo `m²`.
     * \param[in] f The integer polynomial.
     * \param[in] in `g`, `h`, `s`, `t` modulo `m`.
     * \param[in] next `m²`.
     * \return `g`, `h`, `s`, `t` modulo `m²`.
     */
    [[nodiscard]] constexpr hensel_pair hensel_step(const polynomial<integer>& f,
                                                    const hensel_pair&         in,
                                                    const integer&             next)
    {
      const polynomial<zmod>             g  {rebase(in.g, next)};
      const polynomial<zmod>             h  {rebase(in.h, next)};
      const polynomial<zmod>             s  {rebase(in.s, next)};
      const polynomial<zmod>             t  {rebase(in.t, next)};
      const polynomial<zmod>             e  {reduce(f, next) - (g * h)};
      const polynomial_division<zmod>    qr {div_rem(s * e, h)};
      const polynomial<zmod>             g2 {g + (t * e) + (qr.quotient * g)};
      const polynomial<zmod>             h2 {h + qr.remainder};
      const polynomial<zmod>             b  {(s * g2) + (t * h2) - one_like(g2)};
      const polynomial_division<zmod>    cd {div_rem(s * b, h2)};
      return {.g = g2, .h = h2, .s = s - cd.remainder, .t = t - (t * b) - (cd.quotient * g2)};
    }

    /*!
     * \brief The multifactor Hensel lifting along a balanced tree: `f ≡ lc(f) · Π factors` modulo `p` becomes the
     *        same modulo `m`, each half lifted as a pair, then each half's factors in turn.
     * \param[in] f The integer polynomial, its leading coefficient prime to `p`.
     * \param[in] factors The monic factors modulo `p`, at least one.
     * \param[in] p The prime.
     * \param[in] m The target modulus, `p^(2^k)`.
     * \param[out] out Receives the lifted monic factors modulo `m`, in the order of `factors`.
     * \param[in] stop Polled at each step.
     */
    constexpr void hensel_lift(const polynomial<integer>&             f,
                               std::span<const polynomial<zmod>>      factors,
                               const integer&                         p,
                               const integer&                         m,
                               std::vector<polynomial<zmod>>&         out,
                               stop_flag                              stop)
    {
      if (factors.size() == 1) {
        out.push_back(monic(reduce(f, m)));
        return;
      }
      const std::size_t half {factors.size() / 2};
      polynomial<zmod>  g    {polynomial<zmod> {std::vector<zmod> {zmod {f.leading(), p}}, p}};
      polynomial<zmod>  h    {one_like(g)};
      for (std::size_t i {0}; i < factors.size(); ++i) {
        if (i < half) {
          g *= factors[i];
        }
        else {
          h *= factors[i];
        }
      }
      const polynomial_bezout<zmod> bezout {gcdext(g, h)};
      hensel_pair                   pair   {.g = std::move(g), .h = std::move(h), .s = bezout.s, .t = bezout.t};
      integer                       at     {p};
      while (at < m) {
        algebraical::detail::throw_if_stopped(stop);
        at   = at * at;
        pair = hensel_step(f, pair, at);
      }
      hensel_lift(polynomial<integer> {values(pair.g)}, factors.first(half), p, m, out, stop);
      hensel_lift(polynomial<integer> {values(pair.h)}, factors.subspan(half), p, m, out, stop);
    }

    //! \brief The next combination of `pick.size()` indices below `n`, in lexicographic order.
    //! \param[in,out] pick The indices, increasing. \param[in] n The bound. \return Whether there was one.
    [[nodiscard]] constexpr bool next_combination(std::vector<std::size_t>& pick,
                                                  std::size_t               n) noexcept
    {
      const std::size_t k {pick.size()};
      std::size_t       i {k};
      while (i > 0 && pick[i - 1] == n - k + i - 1) {
        --i;
      }
      if (i == 0) {
        return false;
      }
      ++pick[i - 1];
      for (std::size_t j {i}; j < k; ++j) {
        pick[j] = pick[j - 1] + 1;
      }
      return true;
    }

    /*!
     * \brief Zassenhaus's recombination: the subsets of the lifted factors, by increasing size, whose product times
     *        `lc(f)`, read in `(−m/2, m/2]`, has a primitive part that divides `f`; each found is divided out with
     *        its factors. Since `m` passes twice Mignotte's bound times `|lc(f)|`, every true factor shows so.
     * \param[in] f The polynomial, square-free, primitive, with a positive leading coefficient.
     * \param[in] lifted Its monic factors modulo `m`.
     * \param[out] out Receives its irreducible factors. \param[in] stop Polled at each subset.
     */
    constexpr void recombine(polynomial<integer>               f,
                             std::vector<polynomial<zmod>>     lifted,
                             std::vector<polynomial<integer>>& out,
                             stop_flag                         stop)
    {
      const integer m    {lifted.front().context()};
      std::size_t   size {1};
      while (2 * size <= lifted.size()) {
        std::vector<std::size_t> pick(size);
        std::iota(pick.begin(), pick.end(), std::size_t {0});
        bool found {false};
        bool more  {true};
        while (more && !found) {
          algebraical::detail::throw_if_stopped(stop);
          polynomial<zmod> product {polynomial<zmod> {std::vector<zmod> {zmod {f.leading(), m}}, m}};
          for (const std::size_t i : pick) {
            product *= lifted[i];
          }
          const polynomial<integer>                candidate {primitive_part(symmetric(product))};
          const std::optional<polynomial<integer>> quotient  {divide_if_exact(f, candidate)};
          if (quotient.has_value()) {
            f = *quotient;
            out.push_back(candidate);
            for (std::size_t j {pick.size()}; j > 0; --j) {
              lifted.erase(std::next(lifted.begin(), static_cast<std::ptrdiff_t>(pick[j - 1])));
            }
            found = true;
          }
          else {
            more = next_combination(pick, lifted.size());
          }
        }
        if (!found) {
          ++size;
        }
      }
      out.push_back(std::move(f));
    }

    //! \brief From this many modular factors on, van Hoeij's lattice reduction replaces Zassenhaus's subsets.
    inline constexpr std::size_t van_hoeij_threshold {10};

    //! \brief At most this many traces join the lattice at each reduction.
    inline constexpr std::size_t van_hoeij_batch {4};

    /*!
     * \brief The power sums `Σ (c · α)^j`, `j = 1 … count`, of the roots `α` of a monic polynomial modulo `m`, by
     *        Newton's identities, in `[0, m)`.
     * \param[in] g The polynomial, monic, modulo `m`.
     * \param[in] c The scale (the leading coefficient of the integer polynomial, which makes the sums integers).
     * \param[in] count The number of sums.
     * \return The sums, `out[j − 1]` for `j`.
     */
    [[nodiscard]] constexpr std::vector<integer> scaled_power_sums(const polynomial<zmod>& g,
                                                                   const integer&          c,
                                                                   std::size_t             count)
    {
      const integer&             m {g.context()};
      const std::vector<integer> a {values(g)};
      const std::size_t          d {a.size() - 1};
      std::vector<integer>       sums(count + 1);
      for (std::size_t k {1}; k <= count; ++k) {
        integer s {};
        if (k <= d) {
          s = integer {static_cast<std::uint64_t>(k)} *a[d - k];
        }
        for (std::size_t i {1}; i < k && i <= d; ++i) {
          s += a[d - i] * sums[k - i];
        }
        sums[k] = div_rem(-s, m, rounding::euclidean).remainder;
      }
      std::vector<integer> out;
      integer              power {1};
      for (std::size_t k {1}; k <= count; ++k) {
        power = (power * c) % m;
        out.push_back(div_rem(sums[k] * power, m, rounding::euclidean).remainder);
      }
      return out;
    }

    //! \brief A residue in `(−m/2, m/2]`. \param[in] x The value. \param[in] m The modulus. \return It.
    [[nodiscard]] constexpr integer balanced(const integer& x,
                                             const integer& m)
    {
      integer v {div_rem(x, m, rounding::euclidean).remainder};
      if ((v << 1U) > m) {
        v -= m;
      }
      return v;
    }

    /*!
     * \brief The blocks of the lifted factors that a lattice basis spans, when its reduced row echelon form is the
     *        indicator vectors of a partition (each column one 1, zeros elsewhere).
     * \param[in] basis The basis, of the lattice in `Z^r` that holds the true factors' indicator vectors.
     * \return The blocks, or nothing when the form is not a partition.
     */
    [[nodiscard]] constexpr std::optional<std::vector<std::vector<std::size_t>>> partition_of(
      const matrix<integer>& basis)
    {
      std::vector<rational> entries;
      for (const integer& x : basis.entries()) {
        entries.emplace_back(x);
      }
      const row_echelon<rational>           form {rref(matrix<rational> {basis.rows(), basis.columns(), std::move(entries), {}})};
      std::vector<std::vector<std::size_t>> blocks(basis.rows());
      for (std::size_t j {0}; j < basis.columns(); ++j) {
        std::size_t found {0};
        std::size_t at    {0};
        for (std::size_t i {0}; i < basis.rows(); ++i) {
          const rational& x {form.reduced(i, j)};
          if (!x.is_zero()) {
            if (x != rational {1}) {
              return std::nullopt;
            }
            ++found;
            at = i;
          }
        }
        if (found != 1) {
          return std::nullopt;
        }
        blocks[at].push_back(j);
      }
      return blocks;
    }

    /*!
     * \brief The factors the blocks of a partition give, when each divides: the product of a block's lifted factors
     *        times `lc(f)`, read in `(−m/2, m/2]`, its primitive part dividing what is left of `f`.
     * \param[in] f The polynomial.
     * \param[in] lifted Its monic factors modulo `m`.
     * \param[in] blocks The partition of their indices.
     * \return The factors, or nothing when a block's does not divide.
     */
    [[nodiscard]] constexpr std::optional<std::vector<polynomial<integer>>> block_factors(
      const polynomial<integer>&                   f,
      const std::vector<polynomial<zmod>>&         lifted,
      const std::vector<std::vector<std::size_t>>& blocks)
    {
      const integer&                   m    {lifted.front().context()};
      polynomial<integer>              rest {f};
      std::vector<polynomial<integer>> out;
      for (const std::vector<std::size_t>& block : blocks) {
        polynomial<zmod> product {polynomial<zmod> {std::vector<zmod> {zmod {f.leading(), m}}, m}};
        for (const std::size_t i : block) {
          product *= lifted[i];
        }
        polynomial<integer>                      candidate {primitive_part(symmetric(product))};
        const std::optional<polynomial<integer>> quotient  {divide_if_exact(rest, candidate)};
        if (!quotient.has_value()) {
          return std::nullopt;
        }
        rest = *quotient;
        out.push_back(std::move(candidate));
      }
      return out;
    }

    /*!
     * \brief Van Hoeij's factorisation (the knapsack of traces, reduced by LLL): the lattice in `Z^r` that holds the
     *        indicator vector of every true factor's set of lifted factors shrinks as traces join it, until its
     *        reduced row echelon form is a partition whose blocks divide `f`.
     *
     *        With `R = |lc(f)| + max |f_i|`, every `lc(f) · α` has modulus at most `R` (Cauchy), so the `j`-th power
     *        sum of a true factor's `lc(f) · α` is an integer of modulus at most `n · R^j`. The lattice spanned by
     *        `[C · B | B · T mod m]` and `[0 | m · I]` (`B` the current basis, `T` the lifted factors' power sums,
     *        `C = n · R^j` for the batch's last `j`) holds each true factor's vector `(C · w, its sums)` of squared
     *        norm at most `C² · (r + traces)`; after LLL, a last vector whose Gram–Schmidt norm passes that bound
     *        holds no such vector and is dropped. The first `r` coordinates of the rest, divided by `C`, span the new
     *        lattice, which still holds every true `w`. A partition whose blocks all divide `f` is then the
     *        factorisation: each true set is a union of blocks (a 0/1 vector in their span) and each block's factor
     *        divides `f`, so the two partitions are one. A trace joins a batch only when `m` is well past `C` (the
     *        gap LLL needs); when no trace is left to join, the lifting goes on to `m²`.
     * \param[in] f The polynomial, square-free, primitive, with a positive leading coefficient, of degree n.
     * \param[in] image The prime and the monic factors modulo it, at least two.
     * \param[in] start The first modulus, a power of the prime past the reconstruction bound.
     * \param[out] out Receives the irreducible factors of `f`.
     * \param[in] stop Polled at each round, through the lifting and the reductions.
     */
    constexpr void van_hoeij(const polynomial<integer>&        f,
                             const modular_image&              image,
                             const integer&                    start,
                             std::vector<polynomial<integer>>& out,
                             stop_flag                         stop)
    {
      const std::size_t r       {image.factors.size()};
      const std::size_t n       {static_cast<std::size_t>(f.degree())};
      integer           radius  {abs(f.leading())};
      integer           largest {};
      for (std::size_t i {0}; i < n; ++i) {
        largest = std::max(largest, abs(f.coefficient(i)));
      }
      radius += largest;
      matrix<integer> basis {matrix<integer>::identity(r)};
      integer         m     {start};
      while (true) {
        std::vector<polynomial<zmod>> lifted;
        hensel_lift(f, image.factors, image.prime, m, lifted, stop);
        std::vector<std::vector<integer>> sums;
        sums.reserve(lifted.size());
        for (const polynomial<zmod>& g : lifted) {
          sums.push_back(scaled_power_sums(g, f.leading(), n));
        }
        const std::size_t precision {m.bit_length()};
        std::size_t       j         {1};
        bool              more      {true};
        while (more) {
          // The batch: traces j, j + 1, … while m stays past C by the gap.
          const std::size_t limit {std::min(n + 1 - j, van_hoeij_batch)};
          std::size_t       count {0};
          integer           scale {integer {static_cast<std::uint64_t>(n)} *pow(radius, j)};
          while (count < limit && scale.bit_length() + ((basis.rows() + count + 1) / 2) + 16 < precision) {
            ++count;
            scale *= radius;
          }
          more = count > 0;
          if (more) {
            scale = integer {static_cast<std::uint64_t>(n)} *pow(radius, j + count - 1);
            const std::size_t    s {basis.rows()};
            std::vector<integer> rows;
            for (std::size_t k {0}; k < s; ++k) {
              for (std::size_t i {0}; i < r; ++i) {
                rows.push_back(scale * basis(k, i));
              }
              for (std::size_t t {0}; t < count; ++t) {
                integer entry {};
                for (std::size_t i {0}; i < r; ++i) {
                  entry += basis(k, i) * sums[i][j + t - 1];
                }
                rows.push_back(balanced(entry, m));
              }
            }
            for (std::size_t t {0}; t < count; ++t) {
              rows.insert(rows.end(), r, integer {});
              for (std::size_t u {0}; u < count; ++u) {
                rows.push_back(u == t ? m : integer {});
              }
            }
            lll_reduction reduction {matrix<integer> {s + count, r + count, std::move(rows), {}}, rational {3, 4}, false};
            reduction.floating_pass(stop);
            reduction.run(stop);
            const std::vector<integer> d       {reduction.determinants()};
            const matrix<integer>      reduced {std::move(reduction).result().form};
            const integer              bound   {scale * scale * integer {static_cast<std::uint64_t>(r + count)}};
            std::size_t                kept    {reduced.rows()};
            while (kept > 1 && d[kept] > bound * d[kept - 1]) { // the all-ones vector keeps one
              --kept;
            }
            std::vector<integer> projected;
            for (std::size_t k {0}; k < kept; ++k) {
              for (std::size_t i {0}; i < r; ++i) {
                projected.push_back(reduced(k, i) / scale);
              }
            }
            basis = lll_floating(nonzero_rows(hermite_form(matrix<integer> {kept, r, std::move(projected), {}})), rational {3, 4},
                                 stop);
            if (basis.rows() == 1) {
              out.push_back(f);
              return;
            }
            const std::optional<std::vector<std::vector<std::size_t>>> blocks {partition_of(basis)};
            if (blocks.has_value()) {
              std::optional<std::vector<polynomial<integer>>> factors {block_factors(f, lifted, *blocks)};
              if (factors.has_value()) {
                out.insert(out.end(), factors->begin(), factors->end());
                return;
              }
            }
            j += count;
          }
        }
        m = m * m;
      }
    }

    /*!
     * \brief The irreducible factors over the integers of a square-free primitive polynomial with a positive
     *        leading coefficient: Zassenhaus's algorithm, with van Hoeij's recombination past a few modular factors.
     * \param[in] f The polynomial, of degree at least 1.
     * \param[out] out Receives its factors, primitive with positive leading coefficients.
     * \param[in] stop Polled at each prime tried, each Hensel step, each subset and each round of van Hoeij's.
     */
    constexpr void factor_square_free_integer(const polynomial<integer>&        f,
                                              std::vector<polynomial<integer>>& out,
                                              stop_flag                         stop)
    {
      if (f.degree() == 1) {
        out.push_back(f);
        return;
      }
      const modular_image image {choose_prime(f, stop)};
      if (image.factors.size() == 1) {
        out.push_back(f);
        return;
      }
      // Mignotte: a factor of degree at most n has coefficients at most sqrt(n + 1) · 2^n · |f|_∞; times |lc(f)| for
      // the multiple of it the recombination reads, and twice that to read it in (−m/2, m/2].
      integer largest;
      for (const integer& c : f.coefficients()) {
        largest = std::max(largest, abs(c));
      }
      const std::size_t n     {static_cast<std::size_t>(f.degree())};
      const integer     bound {((isqrt(integer {n + 1}) + 1) * largest * f.leading()) << (n + 1)};
      integer           m     {image.prime};
      while (m <= bound) {
        m = m * m;
      }
      if (image.factors.size() >= van_hoeij_threshold) {
        van_hoeij(f, image, m, out, stop);
        return;
      }
      std::vector<polynomial<zmod>> lifted;
      hensel_lift(f, image.factors, image.prime, m, lifted, stop);
      recombine(f, std::move(lifted), out, stop);
    }
  } // namespace detail

  /*!
   * \brief The square-free decomposition over the integers, by Yun's algorithm: `p = unit · Π a_i^i`, the `a_i`
   *        square-free, pairwise coprime, primitive with positive leading coefficients.
   * \param[in] p The polynomial.
   * \return The unit (the content, with the leading coefficient's sign) and the `a_i` of degree at least 1 with
   *         their `i`, by increasing `i`; the unit zero and no factor for zero.
   */
  [[nodiscard]] constexpr polynomial_factorization<integer> square_free_decomposition(const polynomial<integer>& p)
  {
    if (p.is_zero()) {
      return {.unit = integer {}, .factors = {}};
    }
    integer unit {content(p)};
    if (p.leading().is_negative()) {
      unit = -unit;
    }
    const polynomial<integer> primitive {detail::divide_exact(p, unit)};
    if (primitive.degree() == 0) {
      return {.unit = std::move(unit), .factors = {}};
    }
    return {.unit = std::move(unit), .factors = detail::yun(primitive)};
  }

  /*!
   * \brief The square-free decomposition over the rationals: `p = unit · Π a_i^i`, the `a_i` square-free, pairwise
   *        coprime and monic.
   * \param[in] p The polynomial.
   * \return The unit (the leading coefficient) and the `a_i` of degree at least 1 with their `i`, by increasing
   *         `i`; the unit zero and no factor for zero.
   */
  [[nodiscard]] constexpr polynomial_factorization<rational> square_free_decomposition(const polynomial<rational>& p)
  {
    polynomial_factorization<rational> out {.unit = p.leading(), .factors = {}};
    if (p.degree() > 0) {
      for (const polynomial_factor<integer>& part :
           square_free_decomposition(detail::integer_part(p)).factors) {
        out.factors.push_back({.factor = detail::monic_rational(part.factor), .multiplicity = part.multiplicity});
      }
    }
    return out;
  }

  /*!
   * \brief The square-free decomposition over `GF(p)`: `p = unit · Π a_i^i`, the `a_i` square-free, pairwise
   *        coprime and monic; the multiplicities that the characteristic divides come from `p`-th roots.
   * \param[in] p The polynomial, modulo a prime. \param[in] stop Polled at each GCD; none by default.
   * \return The unit (the leading coefficient) and the `a_i` of degree at least 1 with their `i`, by increasing
   *         `i`; the unit zero and no factor for zero.
   * \throws std::domain_error when the modulus is not prime. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial_factorization<zmod> square_free_decomposition(const polynomial<zmod>& p,
                                                                                   stop_flag               stop = nullptr)
  {
    detail::require_prime_modulus(p);
    polynomial_factorization<zmod> out {.unit = p.leading(), .factors = {}};
    if (p.degree() > 0) {
      out.factors = detail::square_free_modular(monic(p), stop);
    }
    return out;
  }

  /*!
   * \brief The factorisation into irreducibles over `GF(p)`: square-free decomposition, distinct-degree
   *        factorisation, then Cantor and Zassenhaus's equal-degree splitting.
   * \param[in] p The polynomial, modulo a prime.
   * \param[in] stop A flag that stops the factorisation, polled at each degree of the distinct-degree factorisation
   *            and each split tried; none by default.
   * \return The unit (the leading coefficient) and the monic irreducible factors with their multiplicities, by
   *         degree, then by coefficients from the leading one down; the unit zero and no factor for zero.
   * \throws std::domain_error when the modulus is not prime. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial_factorization<zmod> factor(const polynomial<zmod>& p,
                                                                stop_flag               stop = nullptr)
  {
    const polynomial_factorization<zmod> square_free {square_free_decomposition(p, stop)};
    polynomial_factorization<zmod>       out         {.unit = square_free.unit, .factors = {}};
    for (const polynomial_factor<zmod>& part : square_free.factors) {
      for (polynomial<zmod>& irreducible : detail::factor_square_free_modular(part.factor, stop)) {
        out.factors.push_back({.factor = std::move(irreducible), .multiplicity = part.multiplicity});
      }
    }
    std::ranges::sort(out.factors,
                      [](const polynomial_factor<zmod>& a, const polynomial_factor<zmod>& b) {
                        return detail::precedes(a, b, &zmod::value);
                      });
    return out;
  }

  /*!
   * \brief The factorisation into irreducibles over the integers, by Zassenhaus's algorithm on each square-free
   *        part.
   * \param[in] p The polynomial.
   * \return The unit (the content, with the leading coefficient's sign) and the irreducible factors, primitive with
   *         positive leading coefficients, with their multiplicities, by degree, then by coefficients from the
   *         leading one down; the unit zero and no factor for zero.
   * \param[in] stop A flag that stops the factorisation, polled at each prime tried, each Hensel step, each subset
   *            and each step of the lattice reductions; none by default.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial_factorization<integer> factor(const polynomial<integer>& p,
                                                                   stop_flag                  stop = nullptr)
  {
    polynomial_factorization<integer> square_free {square_free_decomposition(p)};
    polynomial_factorization<integer> out         {.unit = std::move(square_free.unit), .factors = {}};
    for (const polynomial_factor<integer>& part : square_free.factors) {
      std::vector<polynomial<integer>> irreducibles;
      detail::factor_square_free_integer(part.factor, irreducibles, stop);
      for (polynomial<integer>& irreducible : irreducibles) {
        out.factors.push_back({.factor = std::move(irreducible), .multiplicity = part.multiplicity});
      }
    }
    std::ranges::sort(out.factors,
                      [](const polynomial_factor<integer>& a, const polynomial_factor<integer>& b) {
                        return detail::precedes(a, b, std::identity {});
                      });
    return out;
  }

  /*!
   * \brief The factorisation into irreducibles over the rationals: those over the integers of the primitive part,
   *        made monic.
   * \param[in] p The polynomial.
   * \return The unit (the leading coefficient) and the monic irreducible factors with their multiplicities, in the
   *         order of the integers' factors; the unit zero and no factor for zero.
   * \param[in] stop A flag that stops the factorisation, as for the integers; none by default.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial_factorization<rational> factor(const polynomial<rational>& p,
                                                                    stop_flag                   stop = nullptr)
  {
    polynomial_factorization<rational> out {.unit = p.leading(), .factors = {}};
    if (p.degree() > 0) {
      for (const polynomial_factor<integer>& part : factor(detail::integer_part(p), stop).factors) {
        out.factors.push_back({.factor = detail::monic_rational(part.factor), .multiplicity = part.multiplicity});
      }
    }
    return out;
  }

  /*!
   * \brief Whether a polynomial is irreducible over `GF(p)`: of degree at least 1, square-free, and one product in
   *        its distinct-degree factorisation, of its own degree.
   * \param[in] p The polynomial, modulo a prime. \param[in] stop Polled at each degree; none by default.
   * \return Whether it is.
   * \throws std::domain_error when the modulus is not prime. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bool is_irreducible(const polynomial<zmod>& p,
                                              stop_flag               stop = nullptr)
  {
    detail::require_prime_modulus(p);
    if (p.degree() < 1) {
      return false;
    }
    const polynomial<zmod> f {monic(p)};
    if (gcd(f, derivative(f), stop).degree() > 0) {
      return false;
    }
    const std::vector<detail::degree_part> parts {detail::distinct_degree(f, stop)};
    return parts.size() == 1 && parts.front().degree == f.degree();
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_FACTOR_HPP
