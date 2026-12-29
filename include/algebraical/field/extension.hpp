/*!
 * \file algebraical/field/extension.hpp
 * \brief \ref algebraical::gfq "gfq<P, K>", the finite field `GF(P^K)` as `GF(P)[a] / (f(a))` for a prime `P` below
 *        2^64 and a monic irreducible `f` of degree `K`, all fixed at compile time: an element is its `K` coefficients
 *        in the basis `1, a, …, a^(K − 1)`, each one word, held in an array (no allocation), and its ring's context is
 *        empty, as \ref algebraical::gf "gf<P>"'s is.
 *
 *        `f` defaults to the least monic irreducible polynomial of degree `K` (its coefficients read as the digits of
 *        a number in base `P`, the constant first), found during compilation by Rabin's test: `f` is irreducible
 *        when `a^(P^K) = a` modulo `f` and `gcd(a^(P^(K/q)) − a, f) = 1` for every prime `q` dividing `K`. A given
 *        `f` is checked by the same test. Products are schoolbook products reduced by `f`; the inverse comes from the
 *        extended Euclidean algorithm over `GF(P)`; the trace and the norm from the Frobenius map `x ↦ x^P`.
 */
#ifndef ALGEBRAICAL_FIELD_EXTENSION_HPP
#define ALGEBRAICAL_FIELD_EXTENSION_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "../core/error.hpp"
#include "../core/limb.hpp"
#include "../integer/value.hpp"
#include "../ntheory/primes.hpp"
#include "gf.hpp"
#include "ring.hpp"

namespace algebraical {

  namespace detail {

    using word_modulus = ntheory::detail::modulus64; //!< A prime made ready for products of words.

    //! \brief `a · b mod p`: below 2^32 the product fits a word and one remainder takes it, which costs a constant
    //!        evaluation far fewer steps than the double-word division. \param[in] a,b The factors, in `[0, p)`.
    //! \param[in] m The prime. \return The product.
    [[nodiscard]] constexpr limb ext_word_mul(limb                a,
                                              limb                b,
                                              const word_modulus& m) noexcept
    {
      return m.value <= limb {0xFFFFFFFFU} ? (a * b) % m.value : m.mul(a, b);
    }

    //! \brief `a += b` coefficientwise modulo `p`. \param[in,out] a The sum. \param[in] b The addend, as long.
    //! \param[in] m The prime.
    constexpr void ext_add(std::span<limb>       a,
                           std::span<const limb> b,
                           const word_modulus&   m) noexcept
    {
      for (std::size_t i {0}; i < a.size(); ++i) {
        a[i] = m.add(a[i], b[i]);
      }
    }

    //! \brief `a −= b` coefficientwise modulo `p`. \param[in,out] a The difference. \param[in] b The subtrahend.
    //! \param[in] m The prime.
    constexpr void ext_sub(std::span<limb>       a,
                           std::span<const limb> b,
                           const word_modulus&   m) noexcept
    {
      for (std::size_t i {0}; i < a.size(); ++i) {
        a[i] = gf_sub(a[i], b[i], m.value);
      }
    }

    /*!
     * \brief Reduces a polynomial modulo the monic `f` in place: each coefficient of degree `t >= k`, from the top,
     *        times `f`, is taken away at degrees `t − k` to `t − 1`.
     * \param[in,out] r The polynomial, low coefficient first; its first `k` coefficients are the remainder.
     * \param[in] f The coefficients of `f` below its leading 1, `k` of them.
     * \param[in] m The prime.
     */
    constexpr void ext_reduce(std::span<limb>       r,
                              std::span<const limb> f,
                              const word_modulus&   m) noexcept
    {
      // Raw pointers in the inner loops: a constant evaluation counts every call of a span's operator[].
      const std::size_t k     {f.size()};
      const limb        p     {m.value};
      limb*             out   {r.data()};
      const limb*       below {f.data()};
      for (std::size_t t {r.size()}; t > k; --t) {
        const limb c   {out[t - 1]};
        limb*      row {out + (t - 1 - k)};
        if (p <= limb {0xFFFFFFFFU}) {
          for (std::size_t j {0}; j < k; ++j) {
            row[j] = (row[j] + (p - ((c * below[j]) % p))) % p; // NOLINT(clang-analyzer-core.DivideZero): p, a prime, is at least 2
          }
        }
        else {
          for (std::size_t j {0}; j < k; ++j) {
            row[j] = gf_sub(row[j], m.mul(c, below[j]), p);
          }
        }
        out[t - 1] = 0;
      }
    }

    /*!
     * \brief `a ·= b` modulo `f`: the schoolbook product, then its reduction. `a` and `b` may be one array.
     * \param[in,out] a The product, `k` coefficients. \param[in] b The factor, `k` coefficients.
     * \param[in] f The modulus below its leading 1. \param[out] scratch `2k − 1` words. \param[in] m The prime.
     */
    constexpr void ext_mul(std::span<limb>       a,
                           std::span<const limb> b,
                           std::span<const limb> f,
                           std::span<limb>       scratch,
                           const word_modulus&   m) noexcept
    {
      const std::size_t k {f.size()};
      const limb        p {m.value};
      limb*             s {scratch.data()};
      const limb*       x {a.data()};
      const limb*       y {b.data()};
      std::ranges::fill(scratch, limb {0});
      // A square modulo a large prime takes each cross product once, doubled: k(k + 1)/2 products rather than k².
      const bool square {x == y};
      for (std::size_t i {0}; i < k; ++i) {
        if (p <= limb {0xFFFFFFFFU}) { // products below 2^64, sums below 2^33; a product costs no more than a test
          for (std::size_t j {0}; j < k; ++j) {
            // p is a modulus64's value, at least 2: the analyzer loses it through a field moved from.
            s[i + j] = (s[i + j] + ((x[i] * y[j]) % p)) % p; // NOLINT(clang-analyzer-core.DivideZero)
          }
        }
        else {
          const std::size_t first {square ? i : 0};
          for (std::size_t j {first}; j < k; ++j) {
            const limb product {m.mul(x[i], y[j])};
            s[i + j] = m.add(s[i + j], square && j != i ? m.add(product, product) : product);
          }
        }
      }
      ext_reduce(scratch, f, m);
      std::ranges::copy(scratch.first(k), a.begin());
    }

    //! \brief A polynomial over `GF(p)` without its zero top coefficients. \param[in,out] r The polynomial.
    constexpr void ext_trim(std::vector<limb>& r) noexcept
    {
      while (!r.empty() && r.back() == 0) {
        r.pop_back();
      }
    }

    /*!
     * \brief The remainder and the quotient of `a` by the nonzero `b` over `GF(p)`.
     * \param[in,out] a The dividend, at least as long as `b` (Euclid's algorithm divides each remainder by a shorter
     *        one); the remainder on return, trimmed. \param[in] b The divisor, trimmed, nonzero.
     * \param[in] m The prime. \return The quotient, trimmed.
     */
    [[nodiscard]] constexpr std::vector<limb> ext_div_rem(std::vector<limb>&       a,
                                                          const std::vector<limb>& b,
                                                          const word_modulus&      m)
    {
      std::vector<limb> q(a.size() - b.size() + 1, 0);
      const limb        inverse {m.pow(b.back(), m.value - 2)};
      for (std::size_t i {q.size()}; i > 0; --i) {
        const limb c {ext_word_mul(a[i - 1 + b.size() - 1], inverse, m)};
        q[i - 1] = c;
        for (std::size_t j {0}; j < b.size(); ++j) {
          a[i - 1 + j] = gf_sub(a[i - 1 + j], ext_word_mul(c, b[j], m), m.value);
        }
      }
      ext_trim(a);
      ext_trim(q);
      return q;
    }

    //! \brief `a − b · c` over `GF(p)`, trimmed. \param[in] a,b,c The operands. \param[in] m The prime.
    //! \return The difference.
    [[nodiscard]] constexpr std::vector<limb> ext_sub_product(const std::vector<limb>& a,
                                                              const std::vector<limb>& b,
                                                              const std::vector<limb>& c,
                                                              const word_modulus&      m)
    {
      std::vector<limb> out(std::max(a.size(), b.size() + c.size()), 0);
      std::ranges::copy(a, out.begin());
      for (std::size_t i {0}; i < b.size(); ++i) {
        for (std::size_t j {0}; j < c.size(); ++j) {
          out[i + j] = gf_sub(out[i + j], ext_word_mul(b[i], c[j], m), m.value);
        }
      }
      ext_trim(out);
      return out;
    }

    /*!
     * \brief The inverse of `a` modulo the irreducible `f`, by the extended Euclidean algorithm over `GF(p)`.
     * \param[in] a The element, `k` coefficients. \param[in] f The modulus below its leading 1.
     * \param[in] m The prime.
     * \return The inverse, `k` coefficients.
     * \throws algebraical::division_by_zero when `a` is zero.
     */
    [[nodiscard]] constexpr std::vector<limb> ext_inverse(std::span<const limb> a,
                                                          std::span<const limb> f,
                                                          const word_modulus&   m)
    {
      std::vector<limb> r1 {a.begin(), a.end()};
      ext_trim(r1);
      if (r1.empty()) {
        throw division_by_zero {"gfq: division by zero"};
      }
      std::vector<limb> r0 {f.begin(), f.end()};
      r0.push_back(1);
      std::vector<limb> s0 {};
      std::vector<limb> s1 {1};
      // gcd(f, a) = 1: the remainders fall to a nonzero constant.
      while (r1.size() > 1) {
        const std::vector<limb> q {ext_div_rem(r0, r1, m)};
        std::vector<limb>       s {ext_sub_product(s0, q, s1, m)};
        std::swap(r0, r1);
        std::swap(s0, s1);
        s1 = std::move(s);
      }
      const limb        scale {m.pow(r1.front(), m.value - 2)};
      std::vector<limb> out(f.size(), 0);
      for (std::size_t i {0}; i < s1.size(); ++i) {
        out[i] = ext_word_mul(s1[i], scale, m);
      }
      return out;
    }

    //! \brief `base^e` modulo `f`, from the top bit. \param[in,out] base The base; the power on return.
    //! \param[in] e The exponent's magnitude. \param[in] f The modulus below its leading 1. \param[in] m The prime.
    constexpr void ext_pow(std::span<limb>       base,
                           const integer&        e,
                           std::span<const limb> f,
                           const word_modulus&   m)
    {
      // Windows of four bits past 16 bits of exponent (the powers 1 to 15 made first), one bit below.
      const std::size_t              k      {f.size()};
      const std::size_t              bits   {e.bit_length()};
      const std::size_t              window {bits > 16 ? std::size_t {4} : std::size_t {1}};
      std::vector<limb>              scratch((2 * k) - 1, 0);
      std::vector<std::vector<limb>> powers {std::vector<limb>(k, 0), std::vector<limb> {base.begin(), base.end()}};
      powers[0][0] = 1;
      for (std::size_t i {2}; i < (std::size_t {1} << window); ++i) {
        std::vector<limb> next {powers[i - 1]};
        ext_mul(next, base, f, scratch, m);
        powers.push_back(std::move(next));
      }
      std::vector<limb> result {powers[0]};
      for (std::size_t top {((bits + window - 1) / window) * window}; top > 0; top -= window) {
        std::size_t digit {0};
        for (std::size_t bit {top}; bit > top - window; --bit) {
          ext_mul(result, result, f, scratch, m);
          digit = (digit << 1U) | (e.test_bit(bit - 1) ? 1U : 0U);
        }
        ext_mul(result, powers[digit], f, scratch, m);
      }
      std::ranges::copy(result, base.begin());
    }

    /*!
     * \brief `h(g)` modulo `f`, by Horner's rule: `k` products modulo `f`.
     * \param[in] h The polynomial composed, `k` coefficients. \param[in] g The one substituted, `k` coefficients.
     * \param[in] f The modulus below its leading 1. \param[in] m The prime.
     * \return `h(g) mod f`, `k` coefficients.
     */
    [[nodiscard]] constexpr std::vector<limb> ext_compose(std::span<const limb> h,
                                                          std::span<const limb> g,
                                                          std::span<const limb> f,
                                                          const word_modulus&   m)
    {
      const std::size_t k {f.size()};
      std::vector<limb> scratch((2 * k) - 1, 0);
      std::vector<limb> out(k, 0);
      for (std::size_t i {k}; i > 0; --i) {
        ext_mul(out, g, f, scratch, m);
        out[0] = m.add(out[0], h[i - 1]);
      }
      return out;
    }

    /*!
     * \brief `base^e` modulo `f`; a negative exponent powers the inverse.
     * \param[in,out] base The base, nonzero when `e` is negative; the power on return.
     * \param[in] e The exponent. \param[in] f The modulus below its leading 1. \param[in] m The prime.
     * \throws algebraical::division_by_zero when `e` is negative and `base` is zero.
     */
    constexpr void ext_power(std::span<limb>       base,
                             const integer&        e,
                             std::span<const limb> f,
                             const word_modulus&   m)
    {
      if (e.is_negative()) {
        const std::vector<limb> inverse {ext_inverse(base, f, m)};
        std::ranges::copy(inverse, base.begin());
      }
      ext_pow(base, abs(e), f, m);
    }

    /*!
     * \brief The trace or the norm of `x` into `GF(p)`: the sum or the product of its conjugates `x^(p^i)`,
     *        `0 <= i < k`, whose value is a constant.
     * \param[in] x The element. \param[in] f The modulus below its leading 1. \param[in] m The prime.
     * \param[in] norm Whether the norm (the product) rather than the trace (the sum).
     * \return It, in `[0, p)`.
     */
    [[nodiscard]] constexpr limb ext_trace_or_norm(std::span<const limb> x,
                                                   std::span<const limb> f,
                                                   const word_modulus&   m,
                                                   bool                  norm)
    {
      const std::size_t k         {f.size()};
      std::vector<limb> scratch((2 * k) - 1, 0);
      std::vector<limb> total     {x.begin(), x.end()};
      std::vector<limb> conjugate {x.begin(), x.end()};
      for (std::size_t i {1}; i < k; ++i) {
        ext_pow(conjugate, integer {m.value}, f, m);
        if (norm) {
          ext_mul(total, conjugate, f, scratch, m);
        }
        else {
          ext_add(total, conjugate, m);
        }
      }
      return total[0];
    }

    /*!
     * \brief Rabin's test: whether the monic `f` of degree `k` is irreducible over `GF(p)`.
     * \param[in] f The coefficients of `f` below its leading 1, `k >= 1` of them.
     * \param[in] m The prime.
     * \return Whether it is.
     */
    [[nodiscard]] constexpr bool ext_is_irreducible(std::span<const limb> f,
                                                    const word_modulus&   m)
    {
      const std::size_t k {f.size()};
      if (k == 1) {
        return true;
      }
      // h[j] = a^(p^j) modulo f: h[j − 1]^p, or, for a large p, h[j − 1](h[1]), since (Σ c_i a^i)^p = Σ c_i (a^p)^i
      // over GF(p): k products of a composition rather than log p of a power.
      std::vector<std::vector<limb>> h {std::vector<limb>(k, 0)};
      h[0][1] = 1;
      // For a small p the power costs fewer products (log p of them) than the composition (k).
      const integer p       {m.value};
      const bool    compose {p.bit_length() > k};
      for (std::size_t j {1}; j <= k; ++j) {
        std::vector<limb> next {h[j - 1]};
        if (j == 1 || !compose) {
          ext_pow(next, p, f, m);
        }
        else {
          next = ext_compose(h[j - 1], h[1], f, m);
        }
        h.push_back(std::move(next));
      }
      if (h[k] != h[0]) {
        return false;
      }
      std::vector<limb> full {f.begin(), f.end()};
      full.push_back(1);
      std::size_t rest       {k};
      for (std::size_t q {2}; q <= rest; ++q) {
        if (rest % q == 0) { // q is the least prime factor left
          while (rest % q == 0) {
            rest /= q;
          }
          // gcd(a^(p^(k/q)) − a, f): Euclid until a remainder vanishes; the last nonzero one has degree 0 when 1.
          std::vector<limb> a {h[k / q]};
          a[1]                = gf_sub(a[1], 1, m.value);
          ext_trim(a);
          std::vector<limb> b {full};
          while (!a.empty()) {
            static_cast<void>(ext_div_rem(b, a, m));
            std::swap(a, b);
          }
          if (b.size() > 1) {
            return false;
          }
        }
      }
      return true;
    }

    /*!
     * \brief Whether the monic `f` of degree `k >= 2` has a root among the first 64 elements of `GF(p)` (all of them
     *        for a small `p`): a quick test that rejects most reducible candidates before Rabin's.
     * \param[in] f The coefficients of `f` below its leading 1. \param[in] m The prime.
     * \return Whether such a root was found; false for degree 1.
     */
    [[nodiscard]] constexpr bool has_small_root(std::span<const limb> f,
                                                const word_modulus&   m) noexcept
    {
      const std::size_t k      {f.size()};
      const limb        points {std::min(m.value, limb {64})};
      for (limb x {0}; k > 1 && x < points; ++x) {
        limb value {1}; // Horner from the leading 1
        for (std::size_t i {k}; i > 0; --i) {
          value = m.add(m.mul(value, x), f[i - 1]);
        }
        if (value == 0) {
          return true;
        }
      }
      return false;
    }

    /*!
     * \brief The least monic irreducible polynomial of degree `k` over `GF(p)`, its coefficients below the leading 1
     *        read as the digits of a number in base `p`, the constant first (a nonzero constant from `k = 2`).
     * \param[in] p The prime. \param[in] k The degree, positive.
     * \return Its coefficients below the leading 1.
     * \throws std::domain_error when `p` is not a prime below 2^64.
     */
    [[nodiscard]] constexpr std::vector<limb> least_irreducible(limb        p,
                                                                std::size_t k)
    {
      if (p < 2 || !ntheory::is_prime(integer {p})) {
        throw std::domain_error {"gfq: the characteristic is not a prime"};
      }
      const word_modulus m {p};
      std::vector<limb>  f(k, 0);
      f[0] = k == 1 ? 0 : 1;
      while (has_small_root(f, m) || !ext_is_irreducible(f, m)) {
        // The next number in base p; a degree k has irreducible polynomials, so the count never runs out.
        std::size_t i {0};
        while (f[i] == p - 1) {
          f[i] = 0;
          ++i;
        }
        ++f[i];
      }
      return f;
    }

    //! \brief The least monic irreducible polynomial of degree `K` over `GF(P)`, as a template argument.
    //! \return Its coefficients below the leading 1. \tparam P The prime. \tparam K The degree.
    template <std::uint64_t P, std::size_t K>
    [[nodiscard]] constexpr std::array<std::uint64_t, K> default_modulus()
    {
      const std::vector<limb>       f   {least_irreducible(P, K)};
      std::array<std::uint64_t, K>  out {};
      std::ranges::copy(f, out.begin());
      return out;
    }

    //! \brief \ref default_modulus, computed once for each field. \tparam P The prime. \tparam K The degree.
    template <std::uint64_t P, std::size_t K>
    inline constexpr std::array<std::uint64_t, K> default_modulus_v {default_modulus<P, K>()};

    /*!
     * \brief An element in text, a polynomial in `a` from the top, `c*a^i` its terms; `0` for zero.
     * \param[in] c The coefficients, low first. \param[in] base The base, in `[2, 36]`.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string ext_text(std::span<const limb> c,
                                                 unsigned              base)
    {
      std::string out;
      if (base < 2 || base > 36) { // zero's text too
        throw std::invalid_argument {"gfq: the base must be in [2, 36]"};
      }
      for (std::size_t i {c.size()}; i > 0; --i) {
        const limb coefficient {c[i - 1]};
        if (coefficient != 0) {
          if (!out.empty()) {
            out += " + ";
          }
          const std::string digits {integer {coefficient}.to_string(base)};
          if (i == 1) {
            out += digits;
          }
          else {
            out += (coefficient == 1 ? std::string {} : digits + "*") + "a" +
                   (i == 2 ? std::string {} : "^" + integer {i - 1}.to_string(base));
          }
        }
      }
      return out.empty() ? "0" : out;
    }

    //! \brief Throws for more coefficients than the degree. \param[in] count The count. \param[in] k The degree.
    //! \throws std::invalid_argument when `count > k`.
    constexpr void require_coefficient_count(std::size_t count,
                                             std::size_t k)
    {
      if (count > k) {
        throw std::invalid_argument {"gfq: more coefficients than the degree"};
      }
    }
  } // namespace detail

  /*!
   * \brief An element of the finite field `GF(P^K) = GF(P)[a] / (f(a))`: `K` coefficients in `GF(P)`, low first, in
   *        the basis `1, a, …, a^(K − 1)`, `a` the class of the variable.
   *
   *        The ring operators and `/` (division by zero throws `algebraical::division_by_zero`, a `std::domain_error`), `inverse`, `pow`, `frobenius`
   *        (`x^P`), `trace` and `norm` into `GF(P)`, and the text, a polynomial in `a`. Made from an integer (its
   *        image in `GF(P)`), from coefficients, or from \ref generator.
   * \tparam P The characteristic, a prime below 2^64.
   * \tparam K The degree, positive.
   * \tparam F The coefficients of the monic irreducible modulus below its leading 1, the constant first, checked
   *         irreducible during compilation; all zero, the default, selects the least one
   *         (\ref detail::least_irreducible), found once for each `P` and `K` (`x^K`, which they would be, is
   *         reducible from `K = 2`, and is the least for `K = 1`).
   */
  template <std::uint64_t P, std::size_t K, std::array<std::uint64_t, K> F = std::array<std::uint64_t, K> {}>
  class gfq
  {
    static_assert(K >= 1, "gfq: the degree must be positive");
    static_assert(P >= 2 && ntheory::is_prime(integer {P}), "gfq: P must be a prime");

    //! \brief Whether `F` asks for the least irreducible modulus.
    static constexpr bool defaulted_ {std::ranges::all_of(F, [](std::uint64_t c) { return c == 0; })};

    static_assert(std::ranges::all_of(F, [](std::uint64_t c) { return c < P; }),
                  "gfq: the modulus' coefficients must be below P");
    static_assert(defaulted_ || detail::ext_is_irreducible(F, detail::word_modulus {P}),
                  "gfq: the modulus must be irreducible");

    //! \brief The modulus below its leading 1: `F`, or the least irreducible one. \return It.
    [[nodiscard]] static consteval std::array<std::uint64_t, K> chosen_modulus()
    {
      if constexpr (defaulted_) {
        return detail::default_modulus_v<P, K>;
      }
      else {
        return F;
      }
    }

  public:

    //! \brief Zero.
    constexpr gfq() noexcept = default;

    //! \brief The image of a built-in integer, in `GF(P)`. \param[in] value The value, any integer.
    template <builtin_integer T>
    constexpr explicit gfq(T value) noexcept
    {
      coefficients_[0] = detail::gf_reduce_word(value < T {0}, static_cast<limb>(value), P);
    }

    //! \brief The image of an integer, in `GF(P)`. \param[in] value The value, any integer.
    constexpr explicit gfq(const integer& value) noexcept
    {
      coefficients_[0] = detail::gf_reduce(value, P);
    }

    /*!
     * \brief The element of given coefficients, low first, each reduced modulo `P`; missing ones are zero.
     * \param[in] coefficients At most `K` coefficients.
     * \return The element.
     * \throws std::invalid_argument when there are more than `K`.
     */
    [[nodiscard]] static constexpr gfq from_coefficients(std::span<const integer> coefficients)
    {
      detail::require_coefficient_count(coefficients.size(), K);
      gfq out {};
      for (std::size_t i {0}; i < coefficients.size(); ++i) {
        out.coefficients_[i] = detail::gf_reduce(coefficients[i], P);
      }
      return out;
    }

    //! \brief `a`, the class of the variable (`a = 0 − f(0)` when `K` is 1). \return It.
    [[nodiscard]] static constexpr gfq generator() noexcept
    {
      gfq out {};
      if constexpr (K == 1) {
        out.coefficients_[0] = detail::gf_sub(0, modulus_[0], P);
      }
      else {
        out.coefficients_[1] = 1;
      }
      return out;
    }

    //! \brief The characteristic. \return `P`.
    [[nodiscard]] static constexpr integer characteristic()
    {
      return integer {P};
    }

    //! \brief The order of the field. \return `P^K`.
    [[nodiscard]] static constexpr integer order()
    {
      return pow(integer {P}, K);
    }

    //! \brief The modulus below its leading 1, the constant first. \return Its `K` coefficients.
    [[nodiscard]] static constexpr const std::array<std::uint64_t, K>& modulus() noexcept
    {
      return modulus_;
    }

    //! \brief The coefficients, low first, each in `[0, P)`. \return Them.
    [[nodiscard]] constexpr const std::array<std::uint64_t, K>& coefficients() const noexcept
    {
      return coefficients_;
    }

    //! \brief Whether the element is zero. \return Whether it is.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return std::ranges::all_of(coefficients_, [](limb c) { return c == 0; });
    }

    /*!
     * \brief The element in text: a polynomial in `a`, from the top (`2*a^2 + a + 3`); `0` for zero.
     * \param[in] base The base, in `[2, 36]`.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      return detail::ext_text(coefficients_, base);
    }

    //! \brief The element itself. \return A copy.
    [[nodiscard]] constexpr gfq operator+() const noexcept
    {
      return *this;
    }

    //! \brief The negation. \return `−x`.
    [[nodiscard]] constexpr gfq operator-() const noexcept
    {
      gfq out {};
      detail::ext_sub(out.coefficients_, coefficients_, arithmetic_);
      return out;
    }

    //! \brief `x += y`. \param[in] other `y`. \return `x`.
    constexpr gfq& operator+=(const gfq& other) noexcept
    {
      detail::ext_add(coefficients_, other.coefficients_, arithmetic_);
      return *this;
    }

    //! \brief `x −= y`. \param[in] other `y`. \return `x`.
    constexpr gfq& operator-=(const gfq& other) noexcept
    {
      detail::ext_sub(coefficients_, other.coefficients_, arithmetic_);
      return *this;
    }

    //! \brief `x ·= y`. \param[in] other `y`. \return `x`.
    constexpr gfq& operator*=(const gfq& other) noexcept
    {
      std::array<limb, (2 * K) - 1> scratch {};
      detail::ext_mul(coefficients_, other.coefficients_, modulus_, scratch, arithmetic_);
      return *this;
    }

    /*!
     * \brief `x /= y`, `x` times the inverse of `y`.
     * \param[in] other `y`, nonzero.
     * \return `x`.
     * \throws algebraical::division_by_zero when `y` is zero.
     */
    constexpr gfq& operator/=(const gfq& other)
    {
      return *this *= inverse(other);
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr gfq operator+(gfq        a,
                                                 const gfq& b) noexcept
    {
      a += b;
      return a;
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a − b`.
    [[nodiscard]] friend constexpr gfq operator-(gfq        a,
                                                 const gfq& b) noexcept
    {
      a -= b;
      return a;
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr gfq operator*(gfq        a,
                                                 const gfq& b) noexcept
    {
      a *= b;
      return a;
    }

    //! \brief The quotient. \param[in] a,b The operands, `b` nonzero. \return `a / b`.
    //! \throws algebraical::division_by_zero when `b` is zero.
    [[nodiscard]] friend constexpr gfq operator/(gfq        a,
                                                 const gfq& b)
    {
      a /= b;
      return a;
    }

    //! \brief Equality. \param[in] a,b The operands. \return Whether `a == b`.
    [[nodiscard]] friend constexpr bool operator==(const gfq& a,
                                                   const gfq& b) noexcept = default;

    /*!
     * \brief The inverse, by the extended Euclidean algorithm over `GF(P)`.
     * \param[in] x The element, nonzero.
     * \return `x⁻¹`.
     * \throws algebraical::division_by_zero when `x` is zero.
     */
    [[nodiscard]] friend constexpr gfq inverse(const gfq& x)
    {
      const std::vector<limb> found {detail::ext_inverse(x.coefficients_, modulus_, arithmetic_)};
      gfq                     out   {};
      std::ranges::copy(found, out.coefficients_.begin());
      return out;
    }

    /*!
     * \brief `x^e`; a negative exponent powers the inverse.
     * \param[in] x The base; nonzero when `e` is negative.
     * \param[in] e The exponent; `x^0` is 1.
     * \return The power.
     * \throws algebraical::division_by_zero when `e` is negative and `x` is zero.
     */
    [[nodiscard]] friend constexpr gfq pow(const gfq&     x,
                                           const integer& e)
    {
      gfq out {x};
      detail::ext_power(out.coefficients_, e, modulus_, arithmetic_);
      return out;
    }

    //! \brief The Frobenius map, `x^P`, the field's automorphism over `GF(P)`. \param[in] x The element.
    //! \return `x^P`.
    [[nodiscard]] friend constexpr gfq frobenius(const gfq& x)
    {
      return pow(x, integer {P});
    }

    //! \brief The trace into `GF(P)`, `x + x^P + … + x^(P^(K − 1))`. \param[in] x The element. \return The trace.
    [[nodiscard]] friend constexpr gf<P> trace(const gfq& x)
    {
      return gf<P> {detail::ext_trace_or_norm(x.coefficients_, modulus_, arithmetic_, false)};
    }

    //! \brief The norm into `GF(P)`, `x · x^P ⋯ x^(P^(K − 1))`. \param[in] x The element. \return The norm.
    [[nodiscard]] friend constexpr gf<P> norm(const gfq& x)
    {
      return gf<P> {detail::ext_trace_or_norm(x.coefficients_, modulus_, arithmetic_, true)};
    }

  private:

    static constexpr detail::word_modulus          arithmetic_ {P};                //!< `P`, ready for products.
    static constexpr std::array<std::uint64_t, K>  modulus_    {chosen_modulus()}; //!< The modulus below its 1.

    std::array<std::uint64_t, K> coefficients_                 {};                 //!< The coefficients, low first, each in `[0, P)`.
  };

  //! \brief The field `GF(P^K)`: one field, its context empty, since the modulus is the type's.
  //! \tparam P The characteristic. \tparam K The degree. \tparam F The modulus below its leading 1.
  template <std::uint64_t P, std::size_t K, std::array<std::uint64_t, K> F>
  struct ring_traits<gfq<P, K, F>>
  {
    using context_type = no_context;       //!< The field is in the type.

    static constexpr bool is_field {true}; //!< The modulus is irreducible.

    //! \brief The context of an element. \return The empty context.
    [[nodiscard]] static constexpr context_type context(const gfq<P, K, F>& /* x */) noexcept
    {
      return {};
    }

    //! \brief The image of an integer. \param[in] value The integer. \return Its image in `GF(P)`.
    [[nodiscard]] static constexpr gfq<P, K, F> from_integer(const integer& value,
                                                             const context_type& /* context */) noexcept
    {
      return gfq<P, K, F> {value};
    }
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_EXTENSION_HPP
