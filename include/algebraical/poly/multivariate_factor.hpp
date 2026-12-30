/*!
 * \file algebraical/poly/multivariate_factor.hpp
 * \brief The factorisation into irreducibles of \ref algebraical::mpolynomial "polynomials in several variables"
 *        over the integers, the rationals and prime fields.
 *
 *        Its one key idea: a square-free polynomial `f`, primitive in a main variable `x`, is put at a point `a` of
 *        the others where its leading coefficient `lc` in `x` does not vanish and it stays square-free; the
 *        univariate image `f(x, a)` is factored over the integers, and its factors are lifted by Wang's method, one
 *        variable at a time, modulo a prime `P` above twice the factors' coefficient bound that divides neither the
 *        image's leading coefficient nor its discriminant (so that the images stay coprime), each variable's
 *        lifting stopping once the error vanishes. The factors' leading coefficients are imposed: Wang's
 *        precomputation shares the factors of `lc` out among them from their values at the point, the point drawn
 *        so that those values have primes of their own; else `lc` is imposed on every factor, `lc^(r − 1) · f`
 *        lifting to the true factors times divisors of `lc`. When the lifted factors do not multiply back (the image
 *        split further than `f`), they are lifted again, monic, as power series in the shifted variables, and
 *        recombined as Zassenhaus does: the subsets by increasing size, each product times the leading coefficient
 *        `l` of what is left shifted back, read in `(−P/2, P/2]`, kept when it divides `l` times what is left (its
 *        primitive part in `x` then divides what is left). The content in `x` and the square-free parts (Yun's
 *        algorithm in `x`) come first, by multivariate GCDs; a polynomial in `x` alone is factored as a univariate
 *        one.
 *
 *        Over a prime field `GF(p)` the same, with no prime to choose: the point is drawn in `GF(p)`, the image
 *        factored over it, Wang's lifting runs with `lc` on every factor (a lifting with no error left is then the
 *        factorisation), else the series and the recombination. The square-free parts come from Yun's algorithm in
 *        characteristic `p`, in a variable whose derivative does not vanish: what it leaves, of vanishing derivative
 *        in that variable, is factored again, and a polynomial whose derivatives all vanish is the `p`-th power of
 *        one with its exponents divided by `p`. A field too small for any point to serve (the leading coefficient
 *        vanishes or the image has a square at each of the points drawn) goes through Kronecker's substitution `x_w ↦
 *        t^(b_w)`: the univariate image factored, the products of subsets of its factors read back and kept when
 *        they divide.
 */
#ifndef ALGEBRAICAL_POLY_MULTIVARIATE_FACTOR_HPP
#define ALGEBRAICAL_POLY_MULTIVARIATE_FACTOR_HPP

#include <algorithm>
#include <numeric>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../core/size.hpp"
#include "../core/stop.hpp"
#include "../field/zmod.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../ntheory/primes.hpp"
#include "../rational/value.hpp"
#include "factor.hpp"
#include "functions.hpp"
#include "multivariate.hpp"
#include "multivariate_gcd.hpp"
#include "polynomial.hpp"

namespace algebraical {

  //! \brief An irreducible factor of a \ref algebraical::mpolynomial "mpolynomial" and its multiplicity.
  //! \tparam R The coefficient ring.
  template <class R>
  struct mpolynomial_factor
  {
    mpolynomial<R> factor;       //!< The factor, of total degree at least 1.
    std::size_t    multiplicity; //!< Its multiplicity, at least 1.

    //! \brief Equality of both members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const mpolynomial_factor& other) const = default;
  };

  //! \brief A factorisation of a \ref algebraical::mpolynomial "mpolynomial": a constant times its factors' powers.
  //! \tparam R The ring.
  template <class R>
  struct mpolynomial_factorization
  {
    R                                  unit;    //!< The constant factor.
    std::vector<mpolynomial_factor<R>> factors; //!< The factors.

    //! \brief Equality of both members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const mpolynomial_factorization& other) const = default;
  };

  namespace detail::mfactor {

    using zpoly = mpolynomial<zmod>;

    //! \brief How many acceptable points are tried, the one whose univariate image has the fewest factors kept.
    inline constexpr std::size_t point_count {3};

    //! \brief How many are tried at most while none passes Wang's test.
    inline constexpr std::size_t point_limit {9};

    //! \brief A term's degree in the variables other than `v`. \param[in] p The polynomial. \param[in] k The term.
    //! \param[in] v The main variable. \return It.
    template <class R>
    [[nodiscard]] constexpr std::uint64_t other_degree(const mpolynomial<R>& p,
                                                       std::size_t           k,
                                                       std::size_t           v)
    {
      return total_degree_of(p.exponents(k)) - p.exponents(k)[v];
    }

    //! \brief The greatest degree of a term in the variables other than `v`. \param[in] p The polynomial, nonzero.
    //! \param[in] v The main variable. \return It.
    template <class R>
    [[nodiscard]] constexpr std::uint64_t other_degree(const mpolynomial<R>& p,
                                                       std::size_t           v)
    {
      std::uint64_t out {0};
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        out = std::max(out, other_degree(p, k, v));
      }
      return out;
    }

    //! \brief The terms of degree at most `d` in the variables other than `v`: a power series truncated.
    //! \param[in] p The polynomial. \param[in] v The main variable. \param[in] d The degree. \return Them.
    [[nodiscard]] constexpr zpoly truncated(const zpoly&  p,
                                            std::size_t   v,
                                            std::uint64_t d)
    {
      std::vector<monomial_term<zmod>> terms;
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        if (other_degree(p, k, v) <= d) {
          terms.push_back({.exponents   = std::vector<std::uint64_t>(p.exponents(k).begin(), p.exponents(k).end()),
                           .coefficient = p.coefficient(k)});
        }
      }
      return zpoly::from_terms(p.variables(), terms, p.context(), p.order());
    }

    //! \brief A polynomial with each variable but `v` moved by the point's value: `p(x_w + a_w)`.
    //! \param[in] p The polynomial. \param[in] point One value per variable (`v`'s unused). \param[in] v The main
    //! variable. \return The shifted polynomial.
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> shifted(const mpolynomial<R>& p,
                                                   std::span<const R>    point,
                                                   std::size_t           v)
    {
      mpolynomial<R> out {p};
      for (std::size_t w {0}; w < p.variables(); ++w) {
        if (w == v || point[w].is_zero()) {
          continue;
        }
        const std::vector<mpolynomial<R>> c      {out.coefficients_in(w)};
        const mpolynomial<R>              linear {mpolynomial<R>::variable(w, p.variables(), p.context(), p.order()) +
                                                  mpolynomial<R>::constant(point[w], p.variables(), p.order())};
        mpolynomial<R>                    sum    {p.variables(), p.context(), p.order()};
        for (std::size_t k {c.size()}; k > 0; --k) {
          sum = (sum * linear) + c[k - 1];
        }
        out = std::move(sum);
      }
      return out;
    }

    //! \brief An integer polynomial modulo `m`. \param[in] p The polynomial. \param[in] m The modulus. \return It.
    [[nodiscard]] constexpr zpoly reduced(const mpolynomial<integer>& p,
                                          const integer&              m)
    {
      std::vector<monomial_term<zmod>> terms;
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        terms.push_back({.exponents   = std::vector<std::uint64_t>(p.exponents(k).begin(), p.exponents(k).end()),
                         .coefficient = zmod {p.coefficient(k), m}});
      }
      return zpoly::from_terms(p.variables(), terms, m, p.order());
    }

    //! \brief A polynomial modulo `m` read with coefficients in `(−m/2, m/2]`. \param[in] p The polynomial.
    //! \return It, over the integers.
    [[nodiscard]] constexpr mpolynomial<integer> symmetric(const zpoly& p)
    {
      std::vector<monomial_term<integer>> terms;
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        integer c {p.coefficient(k).value()};
        if (c + c > p.context()) {
          c -= p.context();
        }
        terms.push_back({.exponents   = std::vector<std::uint64_t>(p.exponents(k).begin(), p.exponents(k).end()),
                         .coefficient = std::move(c)});
      }
      return mpolynomial<integer>::from_terms(p.variables(), terms, {}, p.order());
    }

    //! \brief A polynomial in `x_v` alone as a univariate one. \param[in] p The polynomial, free of the others.
    //! \param[in] v The variable. \return It.
    template <class R>
    [[nodiscard]] constexpr polynomial<R> univariate(const mpolynomial<R>& p,
                                                     std::size_t           v)
    {
      const std::int64_t degree {p.degree(v)}; // −1 for zero
      std::vector<R>     c(degree < 0 ? 0 : detail::checked_sum(detail::checked_size(degree), 1), p.zero());
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        c[static_cast<std::size_t>(p.exponents(k)[v])] = p.coefficient(k); // at most the degree
      }
      return polynomial<R> {std::move(c), p.context()};
    }

    //! \brief The leading coefficient in a variable. \param[in] p The polynomial, nonzero. \param[in] v The
    //! variable. \return It, free of `x_v`.
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> leading_in(const mpolynomial<R>& p,
                                                      std::size_t           v)
    {
      return nonzero_coefficients_in(p, v).back();
    }

    //! \brief The sum of the coefficients' absolute values. \param[in] p The polynomial. \return It.
    [[nodiscard]] constexpr integer norm1(const mpolynomial<integer>& p)
    {
      integer out {};
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        out += abs(p.coefficient(k));
      }
      return out;
    }

    /*!
     * \brief The inverse of a power series free of `x_v` whose constant term is nonzero, truncated at degree `d`,
     *        by Newton's iteration (`u ← u·(2 − c·u)` doubles the degree reached).
     * \param[in] c The series. \param[in] v The main variable. \param[in] d The degree. \return The inverse.
     */
    [[nodiscard]] constexpr zpoly series_inverse(const zpoly&  c,
                                                 std::size_t   v,
                                                 std::uint64_t d)
    {
      const std::vector<std::uint64_t> origin(c.variables(), 0);
      const zmod                       one     {c.one()};
      const zpoly                      two     {zpoly::constant(one + one, c.variables(), c.order())};
      zpoly                            out     {zpoly::constant(one / c.coefficient_of(origin), c.variables(), c.order())};
      std::uint64_t                    reached {0};
      while (reached < d) {
        reached = std::min((2 * reached) + 1, d);
        out     = truncated(out * (two - truncated(c * out, v, reached)), v, reached);
      }
      return out;
    }

    /*!
     * \brief Hensel's lifting, linear, of a factorisation of a monic power series in `x_v` from `y = 0`: the
     *        factors `g_i` of `F ≡ Π g_i` truncated at degree `d` in the others, each monic in `x_v`.
     * \param[in] target `F`, monic in `x_v`, truncated at `d`. \param[in] images The factors at `y = 0`, monic and
     *            pairwise coprime, their product `F(x, 0)`. \param[in] v The main variable. \param[in] d The degree.
     * \param[in] stop Polled at each degree. \return The lifted factors.
     */
    [[nodiscard]] constexpr std::vector<zpoly> hensel(const zpoly&                         target,
                                                      const std::vector<polynomial<zmod>>& images,
                                                      std::size_t                          v,
                                                      std::uint64_t                        d,
                                                      stop_flag                            stop)
    {
      const std::size_t  n {target.variables()};
      std::vector<zpoly> base;
      std::vector<zpoly> inverse; // s_i, the inverse of Π_(j≠i) g_j modulo g_i, so that Σ s_i Π_(j≠i) g_j = 1
      for (std::size_t i {0}; i < images.size(); ++i) {
        polynomial<zmod> others {polynomial<zmod>::monomial(target.one(), 0)};
        for (std::size_t j {0}; j < images.size(); ++j) {
          if (j != i) {
            others = others * images[j];
          }
        }
        base.push_back(zpoly::from_univariate(images[i], v, n, target.order()));
        inverse.push_back(zpoly::from_univariate(gcdext(others, images[i]).s % images[i], v, n, target.order()));
      }
      std::vector<zpoly> out {base};
      for (std::uint64_t k {1}; k <= d; ++k) {
        throw_if_stopped(stop);
        zpoly product {out.front()};
        for (std::size_t i {1}; i < out.size(); ++i) {
          product = truncated(product * out[i], v, k);
        }
        // The error has terms of degree k alone; each factor takes its share s_i · e mod g_i, of degree below g_i's.
        const zpoly error {truncated(target, v, k) - product};
        for (std::size_t i {0}; i < out.size(); ++i) {
          out[i] = out[i] + pseudo_remainder(error * inverse[i], base[i], v, stop);
        }
      }
      return out;
    }

    //! \brief A point for the variables other than the main one, and the factors of the polynomial there.
    struct evaluation
    {
      std::vector<integer>             point;        //!< One value per variable, the main one's 0.
      polynomial<integer>              image;        //!< `f(x, a)`.
      std::vector<polynomial<integer>> factors;      //!< Its irreducible factors over the integers.
      integer                          discriminant; //!< Its discriminant, nonzero.
      integer                          content;      //!< Its content, with its leading coefficient's sign.
      bool                             separated;    //!< Whether the values of `lc`'s factors pass Wang's test.
    };

    constexpr void factor_primitive(const mpolynomial<integer>&               p,
                                    std::size_t                               multiplicity,
                                    std::vector<mpolynomial_factor<integer>>& out,
                                    stop_flag                                 stop);

    /*!
     * \brief The factorisation of a nonzero polynomial over the integers, its factors unsorted.
     * \param[in] p The polynomial, nonzero. \param[in] stop Polled by the factorisations. \return It.
     */
    [[nodiscard]] constexpr mpolynomial_factorization<integer> factor_integer(const mpolynomial<integer>& p,
                                                                              stop_flag                   stop)
    {
      mpolynomial_factorization<integer> out {.unit = content(p, stop), .factors = {}};
      if (p.leading_coefficient().is_negative()) {
        out.unit = -out.unit;
      }
      factor_primitive(exact_quotient(p, mpolynomial<integer>::constant(out.unit, p.variables(), p.order()), stop), 1,
                       out.factors, stop);
      return out;
    }

    /*!
     * \brief Wang's test of a point: each value of a factor of `lc` has a prime factor that divides neither the
     *        values before it nor the image's content times `lc`'s, so that the factors of the image's leading
     *        coefficients tell which factors of `lc` they hold.
     * \param[in] values The factors' values, nonzero. \param[in] first The contents' product, nonzero.
     * \return Whether it passes.
     */
    [[nodiscard]] constexpr bool separated(std::span<const integer> values,
                                           const integer&           first)
    {
      std::vector<integer> kept {abs(first)};
      for (const integer& e : values) {
        integer q {abs(e)};
        for (std::size_t k {kept.size()}; k > 0; --k) {
          integer r {kept[k - 1]};
          while (r != integer {1}) {
            r = gcd(r, q);
            q = q / r;
          }
          if (q == integer {1}) {
            return false;
          }
        }
        kept.push_back(std::move(q));
      }
      return true;
    }

    //! \brief A step of SplitMix64, the points' generator. \param[in,out] state The state. \return A value.
    [[nodiscard]] constexpr std::uint64_t next_random(std::uint64_t& state) noexcept
    {
      state            += 0x9E3779B97F4A7C15ULL;
      std::uint64_t z  {state};
      z                 = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
      z                 = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
      return z ^ (z >> 31U);
    }

    /*!
     * \brief The point: the origin first, then values drawn in a range that widens; one is acceptable when the
     *        leading coefficient in `x_v` does not vanish there and the image is square-free. Of \ref point_count
     *        acceptable ones (up to \ref point_limit while none passes Wang's test) the one with the fewest factors
     *        is kept, at once when it is irreducible.
     * \param[in] f The polynomial, square-free, primitive in `x_v`. \param[in] v The main variable.
     * \param[in] leads The factorisation of `f`'s leading coefficient in `x_v`; of points with as many factors, one
     *            that passes Wang's test (\ref separated) is kept. \param[in] stop Polled at each point.
     * \return The point and its image's factors.
     */
    [[nodiscard]] constexpr evaluation choose_point(const mpolynomial<integer>&               f,
                                                    std::size_t                               v,
                                                    const mpolynomial_factorization<integer>& leads,
                                                    stop_flag                                 stop)
    {
      const mpolynomial<integer>   lead       {leading_in(f, v)};
      evaluation                   best       {};
      std::size_t                  rank       {0};
      std::size_t                  found      {0};
      std::uint64_t                state      {0};
      for (std::uint64_t attempt {0}; found < point_count || (!best.separated && found < point_limit); ++attempt) {
        throw_if_stopped(stop);
        // Past the first points, wide ranges, so that the factors of lc take values with primes of their own.
        const std::uint64_t  range {found < point_count ? (2 * attempt) + 1 : (64 * attempt) + 1};
        std::vector<integer> point(f.variables());
        mpolynomial<integer> image {f};
        for (std::size_t w {0}; w < f.variables(); ++w) {
          if (w != v) {
            point[w] = integer {next_random(state) % range} - integer {range / 2};
            image    = image.substitute(w, point[w]);
          }
        }
        if (lead(point).is_zero()) {
          continue;
        }
        const polynomial<integer> u    {univariate(image, v)};
        integer                   disc {discriminant(u)};
        if (disc.is_zero()) {
          continue;
        }
        polynomial_factorization<integer> split {factor(u, stop)};
        std::vector<polynomial<integer>>  factors;
        factors.reserve(split.factors.size());
        for (polynomial_factor<integer>& g : split.factors) {
          factors.push_back(std::move(g.factor));
        }
        std::vector<integer> values;
        values.reserve(leads.factors.size());
        for (const mpolynomial_factor<integer>& t : leads.factors) {
          values.push_back(t.factor(point));
        }
        const bool passes     {separated(values, split.unit * leads.unit)};
        // Fewer factors first, then a point that passes the test.
        const std::size_t key {(2 * factors.size()) + (passes ? 0U : 1U)};
        if ((found == 0) || (key < rank)) {
          rank = key;
          evaluation candidate {.point        = std::move(point),
                                .image        = u,
                                .factors      = std::move(factors),
                                .discriminant = std::move(disc),
                                .content      = std::move(split.unit),
                                .separated    = passes};

          best = std::move(candidate);
        }
        ++found;
        if (best.factors.size() == 1) {
          found = point_limit;
        }
      }
      return best;
    }

    //! \brief The next subset of a given size, in lexicographic order. \param[in,out] subset The indices,
    //! increasing. \param[in] n The set's size. \return Whether there was one.
    [[nodiscard]] constexpr bool next_subset(std::vector<std::size_t>& subset,
                                             std::size_t               n)
    {
      std::size_t k {subset.size()};
      while (k > 0 && subset[k - 1] == n - subset.size() + k - 1) {
        --k;
      }
      if (k == 0) {
        return false;
      }
      ++subset[k - 1];
      for (std::size_t j {k}; j < subset.size(); ++j) {
        subset[j] = subset[j - 1] + 1;
      }
      return true;
    }

    /*!
     * \brief The next way to take `size` factors from groups of equal ones, `counts[i] ≤ limits[i]` of group `i`, in
     *        decreasing lexicographic order from the greedy one: each sub-multiset once, where \ref next_subset would
     *        take one of `m` equal factors in `C(m, k)` ways.
     * \param[in,out] counts How many of each group, `size` in all. \param[in] limits The groups' sizes.
     * \return Whether there was a next one; `counts` is left as it was when not.
     */
    [[nodiscard]] constexpr bool next_counts(std::vector<std::size_t>&       counts,
                                             const std::vector<std::size_t>& limits)
    {
      std::size_t taken {0};
      std::size_t room  {0};
      for (std::size_t i {counts.size()}; i > 0; --i) {
        if (counts[i - 1] > 0 && room > taken) {
          --counts[i - 1];
          std::size_t left {taken + 1};
          for (std::size_t j {i}; j < counts.size(); ++j) {
            counts[j]  = std::min(limits[j], left);
            left      -= counts[j];
          }
          return true;
        }
        taken += counts[i - 1];
        room  += limits[i - 1];
      }
      return false;
    }

    //! \brief The first counts of \ref next_counts, the first groups filled. \param[in] limits The groups' sizes.
    //! \param[in] size How many in all, at most their sum. \return The counts.
    [[nodiscard]] constexpr std::vector<std::size_t> first_counts(const std::vector<std::size_t>& limits,
                                                                  std::size_t                     size)
    {
      std::vector<std::size_t> counts (limits.size());
      for (std::size_t i {0}; i < limits.size(); ++i) {
        counts[i]  = std::min(limits[i], size);
        size      -= counts[i];
      }
      return counts;
    }

    //! \brief The images, monic, of a point's factors modulo a prime. \param[in] chosen The point.
    //! \param[in] prime The prime. \return Them.
    [[nodiscard]] constexpr std::vector<polynomial<zmod>> monic_images(const evaluation& chosen,
                                                                       const integer&    prime)
    {
      std::vector<polynomial<zmod>> out;
      for (const polynomial<integer>& g : chosen.factors) {
        std::vector<zmod> c;
        for (const integer& x : g.coefficients()) {
          c.emplace_back(x, prime);
        }
        out.push_back(monic(polynomial<zmod> {std::move(c), prime}));
      }
      return out;
    }

    //! \brief The product of polynomials. \param[in] factors Them, at least one. \param[in] stop Polled at each term.
    //! \return It.
    [[nodiscard]] constexpr zpoly product_of(std::span<const zpoly> factors,
                                             stop_flag              stop)
    {
      zpoly out {factors.front()};
      for (std::size_t i {1}; i < factors.size(); ++i) {
        out = product(out, factors[i], stop);
      }
      return out;
    }

    /*!
     * \brief A coefficient of the Taylor expansion in one variable: that of `(x_w − a)^k`, `Σ_j C(j, k) a^(j − k) e_j`
     *        over the coefficients `e_j` of `x_w^j`.
     * \param[in] e The polynomial. \param[in] w The variable. \param[in] a The point. \param[in] k The power.
     * \return It, free of `x_w`.
     */
    [[nodiscard]] constexpr zpoly taylor(const zpoly&  e,
                                         std::size_t   w,
                                         const zmod&   a,
                                         std::uint64_t k)
    {
      std::vector<zpoly> c      {e.coefficients_in(w)};
      zpoly              out    {e.variables(), e.context(), e.order()};
      integer            choose {1}; // C(j, k)
      zmod               power  {e.one()};
      for (std::uint64_t j {k}; j < c.size(); ++j) {
        const auto at {static_cast<std::size_t>(j)}; // below c.size()
        c[at]  *= zmod {choose, e.context()} *power;
        out     = out + c[at];
        choose  = (choose * integer {j + 1}) / integer {j + 1 - k};
        power  *= a;
      }
      return out;
    }

    //! \brief What the multivariate Diophantine equations of Wang's lifting share.
    struct diophantine
    {
      std::vector<polynomial<zmod>>   monic;     //!< The univariate factors made monic, `ĝ_i`.
      std::vector<polynomial<zmod>>   inverse;   //!< `ŝ_i`, with `Σ ŝ_i Π_(j≠i) ĝ_j = 1`.
      std::vector<zmod>               scale;     //!< `l_i / Π l_j`, the `l_i` the starts' leading coefficients.
      std::vector<std::size_t>        variables; //!< The variables lifted, in order.
      std::vector<zmod>               point;     //!< The point, one value per variable.
      std::uint64_t                   degree;    //!< A bound on the solutions' degree in each variable.
      std::size_t                     main;      //!< The main variable.
      std::vector<std::vector<zpoly>> cofactors; //!< By level `l ≥ 1`: `Π_(j≠i) a_j`, the first `l` lifted.
    };

    //! \brief The products of all polynomials but one. \param[in] a The polynomials, nonzero. \return Them.
    [[nodiscard]] constexpr std::vector<zpoly> cofactors_of(const std::vector<zpoly>& a)
    {
      std::vector<zpoly> out;
      for (std::size_t i {0}; i < a.size(); ++i) {
        zpoly b {zpoly::constant(a.front().one(), a.front().variables(), a.front().order())};
        for (std::size_t j {0}; j < a.size(); ++j) {
          if (j != i) {
            b = b * a[j];
          }
        }
        out.push_back(std::move(b));
      }
      return out;
    }

    /*!
     * \brief The solution of `Σ σ_i b_i = c` with `deg_x σ_i < deg_x a_i`, `b_i = Π_(j≠i) a_j` the cofactors of
     *        `levels` (the `a_i` in the main variable and the first `levels` variables lifted): at the point in the
     *        last of them recursively, then its Taylor coefficients one by one (Geddes, Czapor and Labahn's
     *        MultivariateDiophant, modulo a prime); with no variable, `σ_i = (l_i / Π l_j) · (ŝ_i c mod ĝ_i)`.
     * \param[in] d The shared data, its cofactors up to `levels`. \param[in] c The right side.
     * \param[in] levels How many variables are lifted. \param[in] stop Polled at each coefficient.
     * \return The `σ_i`, exact when a solution of the degrees bounded exists.
     */
    [[nodiscard]] constexpr std::vector<zpoly> solve(const diophantine& d,
                                                     const zpoly&       c,
                                                     std::size_t        levels,
                                                     stop_flag          stop)
    {
      std::vector<zpoly> sigma;
      if (levels == 0) {
        const polynomial<zmod> u {univariate(c, d.main)};
        for (std::size_t i {0}; i < d.monic.size(); ++i) {
          sigma.push_back(zpoly::from_univariate(d.scale[i] * ((d.inverse[i] * u) % d.monic[i]), d.main, c.variables(),
                                                 c.order()));
        }
        return sigma;
      }
      const std::size_t         z     {d.variables[levels - 1]};
      const zmod&               alpha {d.point[z]};
      const std::vector<zpoly>& b     {d.cofactors[levels]};
      sigma = solve(d, c.substitute(z, alpha), levels - 1, stop);
      zpoly e                         {c};
      for (std::size_t i {0}; i < b.size(); ++i) {
        e = e - (sigma[i] * b[i]);
      }
      const zpoly step  {zpoly::variable(z, c.variables(), c.context(), c.order()) -
                         zpoly::constant(alpha, c.variables(), c.order())};
      zpoly       power {zpoly::constant(c.one(), c.variables(), c.order())};
      for (std::uint64_t m {1}; m <= d.degree && !e.is_zero(); ++m) {
        throw_if_stopped(stop);
        power = power * step;
        const std::vector<zpoly> delta {solve(d, taylor(e, z, alpha, m), levels - 1, stop)};
        for (std::size_t i {0}; i < sigma.size(); ++i) {
          const zpoly change {delta[i] * power};
          sigma[i] = sigma[i] + change;
          e        = e - (change * b[i]);
        }
      }
      return sigma;
    }

    /*!
     * \brief The coefficients in `x_w` of `p(x_w + a)`, by Horner's rule.
     * \param[in] p The polynomial, nonzero. \param[in] w The variable. \param[in] a The shift.
     * \param[in] stop Polled at each step. \return Them, free of `x_w`, by degree.
     */
    [[nodiscard]] constexpr std::vector<zpoly> shifted(const zpoly& p,
                                                       std::size_t  w,
                                                       const zmod&  a,
                                                       stop_flag    stop)
    {
      const std::vector<zpoly> c    {p.coefficients_in(w)};
      const zpoly              step {zpoly::variable(w, p.variables(), p.context(), p.order()) +
                                     zpoly::constant(a, p.variables(), p.order())};
      zpoly                    out  {p.variables(), p.context(), p.order()};
      for (std::size_t j {c.size()}; j > 0; --j) {
        throw_if_stopped(stop);
        out = (out * step) + c[j - 1];
      }
      return out.coefficients_in(w);
    }

    /*!
     * \brief `Σ c_k (x_w − a)^k`, by Horner's rule.
     * \param[in] c The coefficients, free of `x_w`, at least one. \param[in] w The variable. \param[in] a The shift.
     * \param[in] stop Polled at each step. \return It.
     */
    [[nodiscard]] constexpr zpoly unshifted(const std::vector<zpoly>& c,
                                            std::size_t               w,
                                            const zmod&               a,
                                            stop_flag                 stop)
    {
      const zpoly& first {c.front()};
      const zpoly  step  {zpoly::variable(w, first.variables(), first.context(), first.order()) -
                          zpoly::constant(a, first.variables(), first.order())};
      zpoly        out   {first.variables(), first.context(), first.order()};
      for (std::size_t j {c.size()}; j > 0; --j) {
        throw_if_stopped(stop);
        out = (out * step) + c[j - 1];
      }
      return out;
    }

    /*!
     * \brief The coefficient `k` of a product of series from the series of the product before it and of the factor:
     *        `Σ_j before_j · factor_(k − j)`, zero terms skipped.
     * \param[in] before The product of the factors before, its coefficients up to `k` at least.
     * \param[in] factor The factor's coefficients, up to `k` at least. \param[in] k The degree.
     * \return It.
     */
    [[nodiscard]] constexpr zpoly product_coefficient(const std::vector<zpoly>& before,
                                                      const std::vector<zpoly>& factor,
                                                      std::size_t               k)
    {
      zpoly out {factor[k].variables(), factor[k].context(), factor[k].order()};
      for (std::size_t j {0}; j <= k; ++j) {
        if (!before[j].is_zero() && !factor[k - j].is_zero()) {
          out = out + (before[j] * factor[k - j]);
        }
      }
      return out;
    }

    /*!
     * \brief The coefficients `k` of the products `u_0 ⋯ u_i`, for every `i`, into `prefix[i][k]`.
     * \param[in] series The factors' coefficients. \param[in,out] prefix The products' coefficients, those below `k`
     *        set. \param[in] k The degree.
     */
    constexpr void prefix_coefficients(const std::vector<std::vector<zpoly>>& series,
                                       std::vector<std::vector<zpoly>>&       prefix,
                                       std::size_t                            k)
    {
      prefix.front()[k] = series.front()[k];
      for (std::size_t i {1}; i < series.size(); ++i) {
        prefix[i][k] = product_coefficient(prefix[i - 1], series[i], k);
      }
    }

    //! \brief What Wang's lifting starts from.
    struct lifting
    {
      zpoly                         target; //!< The polynomial whose factors are lifted: `f` times a constant.
      std::vector<polynomial<zmod>> starts; //!< Its factors at the point, in `x_v`, their product its image.
      std::vector<zpoly>            leads;  //!< Each factor's leading coefficient in `x_v`, at the point its start's.
    };

    /*!
     * \brief Wang's lifting of a point's factorisation, one variable at a time, the factors' leading coefficients
     *        imposed (each replaced by its own at the point in the variables not lifted yet), so that each
     *        variable's lifting ends once the error vanishes.
     * \param[in] in The target, the factors at the point and their leading coefficients. \param[in] v The main
     *            variable. \param[in] point The point, one value per variable. \param[in] stop Polled at each degree.
     * \return The factors modulo the prime, or nothing when a variable's lifting ends with an error left.
     */
    [[nodiscard]] constexpr std::optional<std::vector<zpoly>> wang(const lifting&        in,
                                                                   std::size_t           v,
                                                                   std::span<const zmod> point,
                                                                   stop_flag             stop)
    {
      const zpoly&      f {in.target};
      const std::size_t n {f.variables()};
      diophantine       d {.monic     = {},
                           .inverse   = {},
                           .scale     = {},
                           .variables = {},
                           .point     = std::vector<zmod>(point.begin(), point.end()),
                           .degree    = 0,
                           .main      = v,
                           .cofactors = {}};
      for (std::size_t w {0}; w < n; ++w) {
        if (w != v && f.degree(w) > 0) {
          d.variables.push_back(w);
          d.degree = std::max(d.degree, static_cast<std::uint64_t>(f.degree(w)));
        }
      }
      const std::size_t               r      {in.starts.size()};
      std::vector<zpoly>              images {f};
      std::vector<std::vector<zpoly>> leads  {in.leads};
      for (std::size_t t {d.variables.size()}; t > 0; --t) {
        const std::size_t w {d.variables[t - 1]};
        images.push_back(images.back().substitute(w, d.point[w]));
        std::vector<zpoly> next;
        for (const zpoly& g : leads.back()) {
          next.push_back(g.substitute(w, d.point[w]));
        }
        leads.push_back(std::move(next));
      }
      std::ranges::reverse(images); // images[t]: the first t variables lifted
      std::ranges::reverse(leads);
      zmod product {f.one()};
      for (const polynomial<zmod>& g : in.starts) {
        product *= g.leading();
      }
      std::vector<zpoly> u;
      for (const polynomial<zmod>& g : in.starts) {
        d.monic.push_back(monic(g));
        d.scale.push_back(g.leading() / product);
        u.push_back(zpoly::from_univariate(g, v, n, f.order()));
      }
      for (std::size_t i {0}; i < r; ++i) {
        polynomial<zmod> others {polynomial<zmod>::monomial(f.one(), 0)};
        for (std::size_t j {0}; j < r; ++j) {
          if (j != i) {
            others = others * d.monic[j];
          }
        }
        d.inverse.push_back(gcdext(others, d.monic[i]).s % d.monic[i]);
      }
      for (std::size_t t {1}; t < images.size(); ++t) {
        const std::size_t w {d.variables[t - 1]};
        // The cofactors of the factors so far, at each level below.
        d.cofactors.assign(t, {});
        std::vector<zpoly> below {u};
        for (std::size_t l {t - 1}; l > 0; --l) {
          d.cofactors[l] = cofactors_of(below);
          for (zpoly& g : below) {
            g = g.substitute(d.variables[l - 1], d.point[d.variables[l - 1]]);
          }
        }
        for (std::size_t i {0}; i < r; ++i) {
          const zpoly top {variable_power(u[i], v, static_cast<std::uint64_t>(u[i].degree(v)))};
          u[i] = u[i] - (leading_in(u[i], v) * top) + (leads[t][i] * top);
        }
        // In powers of s = x_w − a: the target's and the factors' coefficients, and those of the products u_0 ⋯ u_i,
        // so that the error's coefficient k costs a convolution, not a product of polynomials dense in x_w − a
        // (audit A-17). The factors are tried at k = 1, 2, 4, … and at the end.
        const zmod&                     a      {d.point[w]};
        const zpoly                     zero   {n, f.context(), f.order()};
        std::vector<zpoly>              target {shifted(images[t], w, a, stop)};
        target.resize(std::max(target.size(), std::size_t {2}), zero); // at least one step
        const std::size_t               last   {target.size() - 1};
        std::vector<std::vector<zpoly>> series;
        std::vector<std::vector<zpoly>> prefix(r, std::vector<zpoly>(last + 1, zero));
        for (std::size_t i {0}; i < r; ++i) {
          series.push_back(shifted(u[i], w, a, stop));
          series.back().resize(std::max(series.back().size(), last + 1), zero);
        }
        prefix_coefficients(series, prefix, 0);
        bool        lifted {false};
        std::size_t trial  {1};
        for (std::size_t k {1}; k <= last && !lifted; ++k) {
          throw_if_stopped(stop);
          prefix_coefficients(series, prefix, k);
          const std::vector<zpoly> delta {solve(d, target[k] - prefix.back()[k], t - 1, stop)};
          for (std::size_t i {0}; i < r; ++i) {
            series[i][k] = series[i][k] + delta[i];
          }
          prefix_coefficients(series, prefix, k);
          if (k == trial || k == last) {
            trial *= 2;
            for (std::size_t i {0}; i < r; ++i) {
              u[i] = unshifted(series[i], w, a, stop);
            }
            lifted = images[t] == product_of(u, stop);
          }
        }
        if (!lifted) {
          return std::nullopt;
        }
      }
      return u;
    }

    /*!
     * \brief The lifting with `lc` imposed on every factor: `F = lc^(r − 1) · f`, which a true factorisation divides
     *        into `(lc / lc(h_i)) · h_i`.
     * \param[in] f The polynomial. \param[in] v The main variable. \param[in] chosen The point and its factors.
     * \param[in] prime The prime. \param[in] point The point modulo it. \return What the lifting starts from.
     */
    [[nodiscard]] constexpr lifting common_lifting(const mpolynomial<integer>& f,
                                                   std::size_t                 v,
                                                   const evaluation&           chosen,
                                                   const integer&              prime,
                                                   std::span<const zmod>       point)
    {
      const std::size_t r    {chosen.factors.size()};
      const zpoly       lead {reduced(leading_in(f, v), prime)};
      const zmod        at   {lead(point)};
      lifting           out  {.target = pow(lead, r - 1) * reduced(f, prime),
                              .starts = {},
                              .leads  = std::vector<zpoly>(r, lead)};
      for (const polynomial<zmod>& g : monic_images(chosen, prime)) {
        out.starts.push_back(at * g);
      }
      return out;
    }

    /*!
     * \brief Wang's precomputation of the factors' leading coefficients: a factor of `lc` goes to the image's
     *        factors whose leading coefficient (times the image's content) its value divides, as often as it does;
     *        the constants left are shared out by GCDs, and the content left multiplies every factor (and `f`, to
     *        the power `r − 1`). Nothing when the point fails Wang's test, which keeps the values of `lc`'s
     *        factors from ±1.
     * \param[in] f The polynomial. \param[in] chosen The point and its factors. \param[in] leads The factorisation
     *            of `lc`. \param[in] prime The prime. \return What the lifting starts from, or nothing.
     */
    [[nodiscard]] constexpr std::optional<lifting> wang_lifting(const mpolynomial<integer>&               f,
                                                                const evaluation&                         chosen,
                                                                const mpolynomial_factorization<integer>& leads,
                                                                const integer&                            prime)
    {
      if (!chosen.separated) {
        return std::nullopt;
      }
      std::vector<integer> values;
      values.reserve(leads.factors.size());
      for (const mpolynomial_factor<integer>& t : leads.factors) {
        values.push_back(t.factor(chosen.point));
      }
      const std::size_t                 n  {f.variables()};
      integer                           cs {chosen.content};
      std::vector<mpolynomial<integer>> coefficients;
      std::vector<polynomial<integer>>  starts;
      for (const polynomial<integer>& h : chosen.factors) {
        mpolynomial<integer> c {mpolynomial<integer>::constant(integer {1}, n, f.order())};
        integer              d {h.leading() * cs};
        for (std::size_t k {values.size()}; k > 0; --k) {
          while ((d % values[k - 1]).is_zero()) {
            d = d / values[k - 1];
            c = c * leads.factors[k - 1].factor;
          }
        }
        const integer at    {c(chosen.point)};
        const integer g     {gcd(h.leading(), at)};
        const integer share {at / g};
        starts.push_back(share * h);
        cs = cs / share;
        coefficients.push_back(c * mpolynomial<integer>::constant(h.leading() / g, n, f.order()));
      }
      const mpolynomial<integer> scale {mpolynomial<integer>::constant(cs, n, f.order())};
      lifting                    out   {.target = reduced(f * pow(scale, starts.size() - 1), prime),
                                        .starts = {},
                                        .leads  = {}};
      for (std::size_t i {0}; i < starts.size(); ++i) {
        std::vector<zmod> c;
        for (const integer& x : starts[i].coefficients()) {
          c.emplace_back(x * cs, prime);
        }
        out.starts.emplace_back(std::move(c), prime);
        out.leads.push_back(reduced(coefficients[i] * scale, prime));
      }
      return out;
    }

    /*!
     * \brief The smallest prime above a bound that does not divide a given integer.
     * \param[in] bound The bound, nonnegative. \param[in] avoid The integer, nonzero. \param[in] stop Polled at each
     *            candidate (past thousands of bits each primality test is long). \return The prime.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr integer prime_above(const integer& bound,
                                                const integer& avoid,
                                                stop_flag      stop = nullptr)
    {
      integer prime {bound + integer {1}};
      throw_if_stopped(stop);
      while (!ntheory::is_prime(prime) || (avoid % prime).is_zero()) {
        throw_if_stopped(stop);
        prime += integer {1};
      }
      return prime;
    }

    //! \brief The least bits of the prime tried first by \ref factor_lifted, whose Wang's lifting the product of its
    //!        factors certifies; the proven bound (thousands of bits for high degrees) serves only after.
    inline constexpr std::size_t first_prime_bits {64};

    /*!
     * \brief The bits of the primes \ref factor_lifted tries before the proven bound: from past `2^64` and twice the
     *        largest coefficient of `f`, each twice the last, while below the bound's (the first always).
     * \param[in] f The polynomial. \param[in] bound The bits of the proven bound. \return The bits, increasing.
     */
    [[nodiscard]] constexpr std::vector<std::size_t> trial_prime_bits(const mpolynomial<integer>& f,
                                                                      std::size_t                 bound)
    {
      std::size_t height {0};
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        height = std::max(height, f.coefficient(k).bit_length());
      }
      std::vector<std::size_t> out {std::max(first_prime_bits, height + 1)};
      while (2 * out.back() < bound) {
        out.push_back(2 * out.back());
      }
      return out;
    }

    /*!
     * \brief Zassenhaus's recombination of factors lifted as power series in the shifted variables: their subsets by
     *        increasing size, each product times the leading coefficient `l` of what is left shifted, shifted back
     *        and read over `R`; kept, made primitive in `x_v`, when it divides `l` times what is left (then its
     *        primitive part divides what is left, by Gauss's lemma), a test far cheaper than the primitive part.
     * \tparam R The coefficient ring. \param[in] f The polynomial. \param[in] v The main variable.
     * \param[in] point,back The point and its opposite, modulo the prime. \param[in] left The lifted factors, monic,
     *            truncated at `d`. \param[in] d The degree. \param[in] image A polynomial over `R` modulo the prime.
     * \param[in] read A polynomial modulo the prime read over `R`. \param[in] primitive A polynomial over `R` made
     *            primitive in `x_v`. \param[out] out The factors, appended. \param[in] stop Polled at each subset.
     */
    template <class R, class Image, class Read, class Primitive>
    constexpr void recombine(const mpolynomial<R>&        f,
                             std::size_t                  v,
                             std::span<const zmod>        point,
                             std::span<const zmod>        back,
                             std::vector<zpoly>           left,
                             std::uint64_t                d,
                             const Image&                 image,
                             const Read&                  read,
                             const Primitive&             primitive,
                             std::vector<mpolynomial<R>>& out,
                             stop_flag                    stop)
    {
      mpolynomial<R> rest {f};
      std::size_t    size {1};
      while (2 * size <= left.size()) {
        const mpolynomial<R>     lead   {leading_in(rest, v)};
        const mpolynomial<R>     scaled {lead * rest};
        const zpoly              scale  {shifted<zmod>(image(lead), point, v)};
        std::vector<std::size_t> subset (size);
        for (std::size_t k {0}; k < size; ++k) {
          subset[k] = k;
        }
        bool found {false};
        bool more  {true};
        while (!found && more) {
          throw_if_stopped(stop);
          zpoly candidate {scale};
          for (const std::size_t i : subset) {
            candidate = truncated(candidate * left[i], v, d);
          }
          const mpolynomial<R> c {read(shifted<zmod>(candidate, back, v))};
          if (divide_if_exact(scaled, c, stop)) {
            const mpolynomial<R> h {primitive(c)};
            rest = exact_quotient(rest, h, stop);
            out.push_back(h);
            for (std::size_t k {subset.size()}; k > 0; --k) {
              left.erase(left.begin() + static_cast<std::ptrdiff_t>(subset[k - 1]));
            }
            found = true;
          }
          else {
            more = next_subset(subset, left.size());
          }
        }
        if (!found) {
          ++size;
        }
      }
      out.push_back(rest);
    }

    /*!
     * \brief Whether the lifting with `lc` on every factor may succeed where the precomputed one has failed: not when
     *        `lc` is constant and the image's content is ±1, for the precomputation has then imposed the true
     *        factors' leading coefficients (up to sign), and the other lifting is the same, each factor times
     *        `lc / lc(h_i)`, coefficients that a prime too small for the first cannot hold either.
     * \param[in] f The polynomial. \param[in] v The main variable. \param[in] chosen The point. \return Whether.
     */
    [[nodiscard]] constexpr bool common_lifting_differs(const mpolynomial<integer>& f,
                                                        std::size_t                 v,
                                                        const evaluation&           chosen)
    {
      return !leading_in(f, v).is_constant() || abs(chosen.content) != integer {1};
    }

    /*!
     * \brief Wang's lifting modulo a prime, kept when its factors, read over the integers, multiply back to `f`: with
     *        the leading coefficients precomputed, else (\ref common_lifting_differs) with `lc` imposed on every
     *        factor. The product certifies them whatever the prime: `r` factors of `f`, each of positive degree in
     *        `x_v` (`lc` does not vanish at the point), whose images make up the `r` irreducible factors of the image,
     *        so each is irreducible.
     * \param[in] f The polynomial, its leading coefficient positive. \param[in] v The main variable.
     * \param[in] chosen The point, its image factored into at least two. \param[in] leads The factorisation of
     *            `lc`. \param[in] prime The prime, dividing neither the image's `lc` nor its discriminant.
     * \param[out] out The factors, appended when kept. \param[in] stop Polled at each degree.
     * \return Whether they were kept.
     */
    [[nodiscard]] constexpr bool lifted_at(const mpolynomial<integer>&               f,
                                           std::size_t                               v,
                                           const evaluation&                         chosen,
                                           const mpolynomial_factorization<integer>& leads,
                                           const integer&                            prime,
                                           std::vector<mpolynomial<integer>>&        out,
                                           stop_flag                                 stop)
    {
      const gcd_strategy strategy {.first_prime = default_gcd_strategy.first_prime, .tries = default_gcd_strategy.tries,
                                   .stop        = stop};
      std::vector<zmod>  point;
      point.reserve(chosen.point.size());
      for (const integer& a : chosen.point) {
        point.emplace_back(a, prime);
      }
      const auto accept = [&](const lifting& in) {
                            const std::optional<std::vector<zpoly>> lifted {wang(in, v, point, stop)};
                            if (!lifted) {
                              return false;
                            }
                            std::vector<mpolynomial<integer>> found;
                            mpolynomial<integer>              product {mpolynomial<integer>::constant(integer {1}, f.variables(), f.order())};
                            for (const zpoly& g : *lifted) {
                              const mpolynomial<integer> multiple {symmetric(g)};
                              found.push_back(gcd_normal(exact_quotient(multiple, integer_content_in(multiple, v, strategy), stop)));
                              product = product * found.back();
                            }
                            if (product != f) {
                              return false;
                            }
                            out.insert(out.end(), found.begin(), found.end());
                            return true;
                          };
      const std::optional<lifting> precomputed {wang_lifting(f, chosen, leads, prime)};
      if (precomputed) {
        if (accept(*precomputed)) {
          return true;
        }
        if (!common_lifting_differs(f, v, chosen)) {
          return false;
        }
      }
      return accept(common_lifting(f, v, chosen, prime, point));
    }

    /*!
     * \brief The irreducible factors of a square-free polynomial primitive in `x_v` given a point and a prime: by
     *        Wang's lifting, kept when the factors it gives multiply to `f`; else by the lifting as power series
     *        and the recombination (see the file's description).
     * \param[in] f The polynomial, its leading coefficient positive. \param[in] v The main variable.
     * \param[in] chosen The point, its image factored into at least two. \param[in] leads The factorisation of
     *            `lc`. \param[in] prime The prime, dividing neither the image's leading coefficient nor its
     *            discriminant (so that the images stay coprime). \param[out] out The factors, appended, their leading coefficients positive.
     * \param[in] stop Polled at each degree and subset.
     */
    constexpr void factor_at(const mpolynomial<integer>&               f,
                             std::size_t                               v,
                             const evaluation&                         chosen,
                             const mpolynomial_factorization<integer>& leads,
                             const integer&                            prime,
                             std::vector<mpolynomial<integer>>&        out,
                             stop_flag                                 stop)
    {
      if (lifted_at(f, v, chosen, leads, prime, out, stop)) {
        return;
      }
      std::vector<zmod> point;
      std::vector<zmod> back;
      for (const integer& a : chosen.point) {
        point.emplace_back(a, prime);
        back.emplace_back(-a, prime);
      }
      const gcd_strategy strategy       {.first_prime = default_gcd_strategy.first_prime, .tries = default_gcd_strategy.tries,
                                         .stop        = stop};
      const auto         primitive_part = [v, &strategy](const mpolynomial<integer>& multiple) {
                                            return gcd_normal(exact_quotient(multiple, integer_content_in(multiple, v, strategy),
                                                                             strategy.stop));
                                          };
      const mpolynomial<integer> lead   {leading_in(f, v)};
      const std::uint64_t        d      {other_degree(lead, v) + other_degree(f, v)};
      const zpoly                F      {shifted<zmod>(reduced(f, prime), point, v)};
      const zpoly                target {truncated(F * series_inverse(leading_in(F, v), v, d), v, d)};
      recombine(f, v, point, back, hensel(target, monic_images(chosen, prime), v, d, stop), d,
                [&prime](const mpolynomial<integer>& g) {
                  return reduced(g, prime);
                },
                [](const zpoly& g) {
                  return symmetric(g);
                },
                primitive_part, out, stop);
    }

    /*!
     * \brief The irreducible factors of a square-free polynomial primitive in `x_v`, in which another variable
     *        occurs (see the file's description).
     * \param[in] f The polynomial, its leading coefficient positive. \param[in] v The main variable.
     * \param[out] out The factors, appended, their leading coefficients positive. \param[in] stop Polled at each
     *             point, degree and subset.
     */
    constexpr void factor_lifted(const mpolynomial<integer>&        f,
                                 std::size_t                        v,
                                 std::vector<mpolynomial<integer>>& out,
                                 stop_flag                          stop)
    {
      const mpolynomial_factorization<integer> leads  {factor_integer(leading_in(f, v), stop)};
      const evaluation                         chosen {choose_point(f, v, leads, stop)};
      if (chosen.factors.size() == 1) {
        out.push_back(f);
        return;
      }
      // The proven bound: a factor h of lc(f)·f has |h|_∞ ≤ 2^(Σ deg_w) · |lc(f)·f|_1 (Mahler's measure), P above
      // twice that (x² − y^4000: about 4000 bits). Before it, Wang's lifting modulo smaller primes dividing neither lc
      // nor disc of the image (so that the images stay coprime), each certified by the product: from 64 bits and
      // past twice f's coefficients (x² − 2^200·y^4000: 202 bits), doubled at each failure.
      const integer              avoid {chosen.image.leading() * chosen.discriminant};
      const mpolynomial<integer> lead  {leading_in(f, v)};
      std::uint64_t              bits  {1};
      for (std::size_t w {0}; w < f.variables(); ++w) {
        bits = exponent_sum(bits, exponent_sum(static_cast<std::uint64_t>(lead.degree(w)), static_cast<std::uint64_t>(f.degree(w))));
      }
      const integer bound {(norm1(lead) * norm1(f)) << checked_size(bits)};
      for (const std::size_t size : trial_prime_bits(f, bound.bit_length())) {
        if (lifted_at(f, v, chosen, leads, prime_above(integer {1} << size, avoid, stop), out, stop)) {
          return;
        }
      }
      factor_at(f, v, chosen, leads, prime_above(bound, avoid, stop), out, stop);
    }

    /*!
     * \brief The irreducible factors of a square-free polynomial primitive in `x_v`, of positive degree in it.
     * \param[in] f The polynomial, its leading coefficient positive. \param[in] v The variable.
     * \param[in] multiplicity The multiplicity to give them. \param[out] out The factors, appended.
     * \param[in] stop Polled by the factorisations.
     */
    constexpr void factor_square_free(const mpolynomial<integer>&                 f,
                                      std::size_t                                 v,
                                      std::size_t                                 multiplicity,
                                      std::vector<mpolynomial_factor<integer>>&   out,
                                      stop_flag                                   stop)
    {
      std::vector<mpolynomial<integer>> irreducibles;
      if (other_degree(f, v) == 0) {
        for (const polynomial_factor<integer>& g : factor(univariate(f, v), stop).factors) {
          irreducibles.push_back(mpolynomial<integer>::from_univariate(g.factor, v, f.variables(), f.order()));
        }
      }
      else {
        factor_lifted(f, v, irreducibles, stop);
      }
      for (mpolynomial<integer>& g : irreducibles) {
        out.push_back({.factor = std::move(g), .multiplicity = multiplicity});
      }
    }

    /*!
     * \brief The factors of a primitive polynomial: the variables that divide it, then, in the variable of least
     *        positive degree, the content (recursively) and the square-free parts by Yun's algorithm.
     * \param[in] p The polynomial, primitive over the integers, its leading coefficient positive.
     * \param[in] multiplicity The multiplicity of `p` itself. \param[out] out The factors, appended.
     * \param[in] stop Polled by the GCDs and factorisations.
     */
    constexpr void factor_primitive(const mpolynomial<integer>&               p,
                                    std::size_t                               multiplicity,
                                    std::vector<mpolynomial_factor<integer>>& out,
                                    stop_flag                                 stop)
    {
      const std::vector<std::uint64_t> m {monomial_content(p)};
      std::size_t                      v {p.variables()};
      for (std::size_t w {0}; w < p.variables(); ++w) {
        if (m[w] > 0) {
          out.push_back({.factor       = mpolynomial<integer>::variable(w, p.variables(), {}, p.order()),
                         .multiplicity = checked_product(checked_size(m[w]), multiplicity)});
        }
      }
      mpolynomial<integer> q {without_monomial(p, m)};
      // The main variable: that whose leading coefficient has the least total degree (the lifting imposes it on
      // every factor), then the least degree.
      std::pair<std::int64_t, std::int64_t> best {};
      for (std::size_t w {0}; w < p.variables(); ++w) {
        if (q.degree(w) > 0) {
          const std::pair<std::int64_t, std::int64_t> key {leading_in(q, w).total_degree(), q.degree(w)};
          if (v == p.variables() || key < best) {
            v    = w;
            best = key;
          }
        }
      }
      if (v == p.variables()) {
        return; // 1
      }
      gcd_strategy strategy              {default_gcd_strategy};
      strategy.stop = stop;
      const mpolynomial<integer> content {integer_content_in(q, v, strategy)};
      if (!content.is_constant()) {
        factor_primitive(content, multiplicity, out, stop);
        q = exact_quotient(q, content, stop);
      }
      // Yun: a_i = gcd(b_i, d_i), b_(i+1) = b_i / a_i, d_(i+1) = d_i / a_i − b_(i+1)'.
      const mpolynomial<integer> slope {q.derivative(v)};
      const mpolynomial<integer> first {gcd(q, slope, stop)};
      mpolynomial<integer>       b     {exact_quotient(q, first, stop)};
      mpolynomial<integer>       d     {exact_quotient(slope, first, stop) - b.derivative(v)};
      for (std::size_t i {1}; !b.is_constant(); ++i) {
        const mpolynomial<integer> a {gcd(b, d, stop)};
        if (!a.is_constant()) {
          factor_square_free(a, v, i * multiplicity, out, stop);
        }
        b = exact_quotient(b, a, stop);
        d = exact_quotient(d, a, stop) - b.derivative(v);
      }
    }

    //! \brief A polynomial over the rationals times the least common multiple of its denominators.
    //! \param[in] p The polynomial. \return It, over the integers.
    [[nodiscard]] constexpr mpolynomial<integer> integral(const mpolynomial<rational>& p)
    {
      integer scale {1};
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        scale = lcm(scale, p.coefficient(k).denominator());
      }
      std::vector<monomial_term<integer>> terms;
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        const rational& c {p.coefficient(k)};
        terms.push_back({.exponents   = std::vector<std::uint64_t>(p.exponents(k).begin(), p.exponents(k).end()),
                         .coefficient = c.numerator() * (scale / c.denominator())});
      }
      return mpolynomial<integer>::from_terms(p.variables(), terms, {}, p.order());
    }

    //! \brief The factors in a canonical order: by total degree, then by text, each factor's text written once.
    //! \param[in,out] factors The factors.
    template <class R>
    constexpr void sort_factors(std::vector<mpolynomial_factor<R>>& factors)
    {
      struct keyed
      {
        std::int64_t           degree {};
        std::string            text;
        mpolynomial_factor<R>* factor {};
      };
      std::vector<keyed> keys;
      keys.reserve(factors.size());
      for (mpolynomial_factor<R>& f : factors) {
        keys.push_back({.degree = f.factor.total_degree(), .text = f.factor.to_string(), .factor = &f});
      }
      std::ranges::sort(keys, [](const keyed& a, const keyed& b) {
                          return std::tie(a.degree, a.text) < std::tie(b.degree, b.text);
                        });
      std::vector<mpolynomial_factor<R>> sorted;
      sorted.reserve(factors.size());
      for (const keyed& k : keys) {
        sorted.push_back(std::move(*k.factor));
      }
      factors = std::move(sorted);
    }

    //! \brief How many points are drawn over a prime field before the Kronecker substitution takes over.
    inline constexpr std::size_t field_attempts {64};

    /*!
     * \brief The largest degree, plus one, of the Kronecker substitution: `Π (deg_w f + 1)` coefficients held densely,
     *        about 100 MB of residues, and a univariate factorisation of that degree. Past it the factorisation
     *        throws `std::length_error`.
     */
    inline constexpr std::uint64_t kronecker_bound {std::uint64_t {1} << 20U};

    //! \brief The rounds of \ref point_count points more that \ref field_factor_at draws, looking for an image with
    //!        fewer factors, before the power series: a small field's images split further than the polynomial.
    inline constexpr std::uint64_t field_rounds {16};

    /*!
     * \brief The content in one variable over a prime field: the GCD of the coefficients in it, monic.
     * \param[in] p The polynomial, nonzero. \param[in] v The variable. \param[in] stop Polled by the GCDs.
     * \return It.
     */
    [[nodiscard]] constexpr zpoly field_content(const zpoly& p,
                                                std::size_t  v,
                                                stop_flag    stop)
    {
      const std::vector<zpoly> coefficients {nonzero_coefficients_in(p, v)};
      zpoly                    out          {coefficients.front()};
      for (std::size_t k {1}; k < coefficients.size() && !out.is_constant(); ++k) {
        out = gcd(out, coefficients[k], stop);
      }
      return gcd_normal(out);
    }

    /*!
     * \brief The primitive part in one variable over a prime field, monic. \param[in] p The polynomial, nonzero.
     * \param[in] v The variable. \param[in] stop Polled by the GCDs. \return It.
     */
    [[nodiscard]] constexpr zpoly field_primitive(const zpoly& p,
                                                  std::size_t  v,
                                                  stop_flag    stop)
    {
      return gcd_normal(exact_quotient(p, field_content(p, v, stop), stop));
    }

    //! \brief A point of a prime field for the variables other than the main one, and the image's factors there.
    struct field_evaluation
    {
      std::vector<zmod>             point;   //!< One value per variable, the main one's 0.
      std::vector<polynomial<zmod>> factors; //!< The image's irreducible factors, monic; none when no point serves.
    };

    /*!
     * \brief The number of points of the other variables, `p^(n − 1)`, when at most \ref field_attempts.
     * \param[in] f The polynomial, modulo a prime. \return It, or nothing when larger.
     */
    [[nodiscard]] constexpr std::optional<std::uint64_t> point_space(const zpoly& f)
    {
      const integer count {pow(f.context(), static_cast<std::uint64_t>(f.variables() - 1))};
      if (count > integer {field_attempts}) {
        return std::nullopt;
      }
      return count.to<std::uint64_t>();
    }

    /*!
     * \brief The point over a prime field: the origin first, then random values; one serves when the leading
     *        coefficient in `x_v` does not vanish there and the image is square-free. Of \ref point_count such
     *        points the one with the fewest factors is kept, at once when it is irreducible; none after \ref
     *        field_attempts draws without one (the field too small for the degrees). When there are no more points
     *        than draws (\ref point_space), every one is taken, once, in order, whatever the round, until an image is
     *        irreducible: over GF(2) in two variables there are two, and each image may be of high degree; over
     *        GF(23), `x² − y` splits at `y = 1, 2, 3, 4` and not at 5.
     * \param[in] f The polynomial, square-free and separable in `x_v`. \param[in] v The main variable.
     * \param[in] round The round: the origin first in round 0, the random values seeded by it.
     * \param[in] stop Polled at each point. \return The point and its image's factors.
     */
    [[nodiscard]] constexpr field_evaluation field_point(const zpoly&  f,
                                                         std::size_t   v,
                                                         std::uint64_t round,
                                                         stop_flag     stop)
    {
      const zpoly                        lead   {leading_in(f, v)};
      const zmod                         zero   {f.zero()};
      field_evaluation                   best   {.point = {}, .factors = {}};
      std::size_t                        found  {0};
      std::uint64_t                      state  {round};
      const std::optional<std::uint64_t> all    {point_space(f)};
      const std::uint64_t                p      {all.has_value() ? f.context().to<std::uint64_t>() : 0}; // a word then
      const std::size_t                  wanted {all.has_value() ? std::numeric_limits<std::size_t>::max() : point_count};
      for (std::uint64_t attempt {0}; found < wanted && attempt < all.value_or(field_attempts); ++attempt) {
        throw_if_stopped(stop);
        std::vector<zmod> point (f.variables(), zero);
        std::uint64_t     digits {attempt};
        for (std::size_t w {0}; w < f.variables(); ++w) {
          if (w != v) {
            std::uint64_t value {attempt == 0 && round == 0 ? 0 : next_random(state)};
            if (all.has_value()) {
              value   = digits % p;
              digits /= p;
            }
            point[w] = zmod {integer {value}, f.context()};
          }
        }
        if (lead(point).is_zero()) {
          continue;
        }
        zpoly image {f};
        for (std::size_t w {0}; w < f.variables(); ++w) {
          if (w != v) {
            image = image.substitute(w, point[w]);
          }
        }
        const polynomial<zmod> u {univariate(image, v)};
        if (gcd(u, derivative(u)).degree() > 0) {
          continue;
        }
        std::vector<polynomial<zmod>> factors;
        for (polynomial_factor<zmod>& g : factor(u, stop).factors) {
          factors.push_back(std::move(g.factor));
        }
        if (found == 0 || factors.size() < best.factors.size()) {
          field_evaluation candidate {.point = std::move(point), .factors = std::move(factors)};

          best = std::move(candidate);
        }
        ++found;
        if (best.factors.size() == 1) {
          found = wanted;
        }
      }
      return best;
    }

    /*!
     * \brief The weights of the Kronecker substitution `x_w ↦ t^(b_w)`, `b_w = Π_(u<w) (deg_u f + 1)`, and their
     *        bound `Π (deg_w f + 1)`; nothing when that passes \ref kronecker_bound.
     * \param[in] f The polynomial. \return The weights, the bound last.
     */
    [[nodiscard]] constexpr std::optional<std::vector<std::uint64_t>> kronecker_weights(const zpoly& f)
    {
      // Exact, then read as words: each weight divides the bound, so all fit when it does.
      std::vector<integer> weights {integer {1}};
      for (std::size_t w {0}; w < f.variables(); ++w) {
        weights.push_back(weights.back() * integer {f.degree(w) + 1});
      }
      if (weights.back() > integer {kronecker_bound}) {
        return std::nullopt;
      }
      std::vector<std::uint64_t> out;
      out.reserve(weights.size());
      for (const integer& b : weights) {
        out.push_back(b.to<std::uint64_t>());
      }
      return out;
    }

    /*!
     * \brief The irreducible factors over a prime field too small for any point to serve, by Kronecker's
     *        substitution: `f(t^(b_0), …, t^(b_(n−1)))` factored in one variable, and the products of subsets of its
     *        factors, by increasing size, read back digit by digit and kept when they divide.
     * \details The number of products tried can grow exponentially with the number of factors of the image, so that
     *          the call can take minutes well below \ref kronecker_bound (a product in four variables over GF(2) past
     *          90 s); only \p stop bounds it.
     * \param[in] f The polynomial, square-free, monic. \param[out] out The factors, appended, monic.
     * \param[in] stop Polled at each subset and by the univariate factorisation.
     * \throws std::length_error when the substitution's degree passes \ref kronecker_bound.
     */
    constexpr void field_kronecker(const zpoly&        f,
                                   std::vector<zpoly>& out,
                                   stop_flag           stop)
    {
      const std::optional<std::vector<std::uint64_t>> weights {kronecker_weights(f)};
      if (!weights) {
        throw std::length_error {"mpolynomial: factorisation over a field too small for its degrees"};
      }
      const std::size_t n      {f.variables()};
      std::vector<zmod> dense  (static_cast<std::size_t>(weights->back()), f.zero());
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        std::uint64_t e {0};
        for (std::size_t w {0}; w < n; ++w) {
          e += f.exponents(k)[w] * (*weights)[w];
        }
        dense[static_cast<std::size_t>(e)] = f.coefficient(k);
      }
      // Equal factors are one group, each of its sub-multisets tried once: a power of t alone can count dozens.
      std::vector<polynomial<zmod>> left;
      std::vector<std::size_t>      limits;
      for (polynomial_factor<zmod>& g : factor(polynomial<zmod> {std::move(dense), f.context()}, stop).factors) {
        left.push_back(std::move(g.factor));
        limits.push_back(static_cast<std::size_t>(g.multiplicity)); // at most the degree, below kronecker_bound
      }
      // The polynomial whose substitution is g, each exponent's digits in the weights' bases.
      const auto back = [&](const polynomial<zmod>& g) {
                          std::vector<monomial_term<zmod>> terms;
                          for (std::size_t e {0}; e < g.coefficients().size(); ++e) {
                            if (!g.coefficients()[e].is_zero()) {
                              std::vector<std::uint64_t> exponents (n);
                              for (std::size_t w {0}; w < n; ++w) {
                                exponents[w] = (e / (*weights)[w]) % (static_cast<std::uint64_t>(f.degree(w)) + 1);
                              }
                              terms.push_back({.exponents = std::move(exponents), .coefficient = g.coefficients()[e]});
                            }
                          }
                          return gcd_normal(zpoly::from_terms(n, terms, f.context(), f.order()));
                        };
      zpoly       rest  {f};
      std::size_t total {std::accumulate(limits.begin(), limits.end(), std::size_t {0})};
      std::size_t size  {1};
      while (2 * size <= total) {
        std::vector<std::size_t> counts {first_counts(limits, size)};
        bool                     found  {false};
        bool                     more   {true};
        while (!found && more) {
          throw_if_stopped(stop);
          polynomial<zmod> product {polynomial<zmod>::monomial(f.one(), 0)};
          for (std::size_t i {0}; i < left.size(); ++i) {
            for (std::size_t k {0}; k < counts[i]; ++k) {
              product = product * left[i];
            }
          }
          const zpoly h {back(product)};
          if (std::optional<zpoly> quotient {divide_if_exact(rest, h, stop)}) {
            out.push_back(h);
            rest   = std::move(*quotient);
            total -= size;
            for (std::size_t i {left.size()}; i > 0; --i) {
              limits[i - 1] -= counts[i - 1];
              if (limits[i - 1] == 0) {
                left.erase(left.begin() + static_cast<std::ptrdiff_t>(i - 1));
                limits.erase(limits.begin() + static_cast<std::ptrdiff_t>(i - 1));
              }
            }
            found = true;
          }
          else {
            more = next_counts(counts, limits);
          }
        }
        if (!found) {
          ++size;
        }
      }
      out.push_back(gcd_normal(rest));
    }

    //! \brief Wang's lifting over a prime field at the points of one variable: the point kept, and the factors.
    struct field_lifting
    {
      field_evaluation                  best;   //!< The point with the fewest factors, none when no point served.
      std::optional<std::vector<zpoly>> lifted; //!< The lifted factors, when a lifting ended with no error.
    };

    /*!
     * \brief Wang's lifting over a prime field with `lc` imposed on every factor, at a point given (or that of \ref
     *        field_point's round 0), then at the points of up to \ref field_rounds rounds more, tried again at each
     *        with fewer factors than the kept one; no round more when every point is taken in each (\ref
     *        point_space).
     * \param[in] f The polynomial, square-free, separable and primitive in `x_v`, monic. \param[in] v The main
     *            variable. \param[in] start The point given, or one without factors for round 0's.
     * \param[in] stop Polled at each point and degree. \return The point kept and, when the lifting ended with no
     *         error, the factors, of the same number as its image's.
     */
    [[nodiscard]] constexpr field_lifting field_lift(const zpoly&     f,
                                                     std::size_t      v,
                                                     field_evaluation start,
                                                     stop_flag        stop)
    {
      const zpoly lead {leading_in(f, v)};
      const auto  lift = [&](const field_evaluation& e) {
                           const std::size_t r  {e.factors.size()};
                           const zmod        at {lead(e.point)};
                           lifting           in {.target = pow(lead, r - 1) * f, .starts = {}, .leads = std::vector<zpoly>(r, lead)};
                           for (const polynomial<zmod>& g : e.factors) {
                             in.starts.push_back(at * g);
                           }
                           return wang(in, v, e.point, stop);
                         };
      // Images split further over a small field than the polynomial does, and the lifting then fails: more points,
      // the lifting tried again at each with fewer factors (a point without any counts as one with ever more).
      field_lifting out {.best = std::move(start), .lifted = std::nullopt};
      if (out.best.factors.empty()) {
        out.best = field_point(f, v, 0, stop);
      }
      if (!out.best.factors.empty()) {
        out.lifted = lift(out.best);
      }
      // When every point is taken in each round (\ref point_space), another round finds nothing new.
      const std::uint64_t rounds {point_space(f).has_value() ? 0 : field_rounds};
      for (std::uint64_t round {1}; round <= rounds && !out.lifted.has_value(); ++round) {
        field_evaluation other {field_point(f, v, round, stop)};
        if (other.factors.size() - 1 < out.best.factors.size() - 1) {
          out.best   = std::move(other);
          out.lifted = lift(out.best);
        }
      }
      return out;
    }

    /*!
     * \brief The irreducible factors over a prime field of a square-free polynomial, separable and primitive in
     *        `x_v`, given a point: by Wang's lifting with `lc` imposed on every factor, in `x_v`, else in each other
     *        variable in which the polynomial stays so, the factors its primitive parts when it ends with no error;
     *        else by the lifting as power series in `x_v` and the recombination.
     * \param[in] f The polynomial, monic. \param[in] v The main variable. \param[in] chosen The point, its image
     *            factored into at least two. \param[out] out The factors, appended, monic. \param[in] stop Polled at
     *            each degree and subset.
     */
    constexpr void field_factor_at(const zpoly&            f,
                                   std::size_t             v,
                                   const field_evaluation& chosen,
                                   std::vector<zpoly>&     out,
                                   stop_flag               stop)
    {
      field_lifting                     at_v     {field_lift(f, v, chosen, stop)};
      std::optional<std::vector<zpoly>> lifted   {std::move(at_v.lifted)};
      std::size_t                       variable {v};
      // Some factors split at every point, x³ − a over GF(5) say (every residue a cube there): in another variable,
      // in which f stays separable and primitive (gcd(f, ∂f/∂x_w) = 1, a content dividing both), they may not.
      for (std::size_t w {0}; w < f.variables() && !lifted.has_value(); ++w) {
        if (w != v && gcd(f, f.derivative(w), stop).is_constant()) {
          lifted   = field_lift(f, w, {.point = {}, .factors = {}}, stop).lifted;
          variable = w;
        }
      }
      // Over the field itself a lifting that ends with no error is the factorisation: Π u_i = lc^(r − 1) f, so the
      // primitive parts multiply to f (Gauss), each irreducible as its image is, of the same degree.
      if (lifted.has_value()) {
        for (const zpoly& g : *lifted) {
          out.push_back(field_primitive(g, variable, stop));
        }
        return;
      }
      const field_evaluation& best {at_v.best};
      std::vector<zmod>       back;
      back.reserve(best.point.size());
      for (const zmod& a : best.point) {
        back.push_back(-a);
      }
      const std::uint64_t d      {other_degree(leading_in(f, v), v) + other_degree(f, v)};
      const zpoly         F      {shifted<zmod>(f, best.point, v)};
      const zpoly         target {truncated(F * series_inverse(leading_in(F, v), v, d), v, d)};
      recombine(f, v, best.point, back, hensel(target, best.factors, v, d, stop), d,
                [](const zpoly& g) {
                  return g;
                },
                [](const zpoly& g) {
                  return g;
                },
                [v, stop](const zpoly& g) {
                  return field_primitive(g, v, stop);
                },
                out, stop);
    }

    /*!
     * \brief The irreducible factors over a prime field of a square-free polynomial, separable and primitive in
     *        `x_v`, of positive degree in it: from a point in `x_v`; when none serves (a field too small for the
     *        degrees, as GF(2) often is), from one in another variable in which it stays separable and primitive
     *        (`gcd(f, ∂f/∂x_w) = 1`); only then by Kronecker's substitution, whose degree is the product of all.
     * \param[in] f The polynomial, monic. \param[in] v The variable. \param[in] multiplicity The multiplicity to give
     *            them. \param[out] out The factors, appended. \param[in] stop Polled by the factorisations.
     * \throws std::length_error when Kronecker's substitution serves and its degree passes \ref kronecker_bound.
     */
    constexpr void field_factor_separable(const zpoly&                            f,
                                          std::size_t                             v,
                                          std::size_t                             multiplicity,
                                          std::vector<mpolynomial_factor<zmod>>&  out,
                                          stop_flag                               stop)
    {
      std::vector<zpoly> irreducibles;
      if (other_degree(f, v) == 0) {
        for (const polynomial_factor<zmod>& g : factor(univariate(f, v), stop).factors) {
          irreducibles.push_back(zpoly::from_univariate(g.factor, v, f.variables(), f.order()));
        }
      }
      else {
        field_evaluation chosen {field_point(f, v, 0, stop)};
        std::size_t      main   {v};
        for (std::size_t w {0}; w < f.variables() && chosen.factors.empty(); ++w) {
          if (w != v && gcd(f, f.derivative(w), stop).is_constant()) {
            chosen = field_point(f, w, 0, stop);
            main   = w;
          }
        }
        if (chosen.factors.empty()) {
          field_kronecker(f, irreducibles, stop);
        }
        else if (chosen.factors.size() == 1) {
          irreducibles.push_back(f);
        }
        else {
          field_factor_at(f, main, chosen, irreducibles, stop);
        }
      }
      for (zpoly& g : irreducibles) {
        out.push_back({.factor = std::move(g), .multiplicity = multiplicity});
      }
    }

    /*!
     * \brief The factors over a prime field of a monic polynomial: the variables that divide it; then, in a variable
     *        in which its derivative does not vanish (that of least degree, then of least leading coefficient), the content (recursively),
     *        the separable square-free parts by Yun's algorithm in characteristic `p`, and what is left, free of the
     *        derivative in it, recursively; when every derivative vanishes, `f = h^p` and `h` is factored.
     * \param[in] p The polynomial, monic. \param[in] multiplicity The multiplicity of `p` itself.
     * \param[out] out The factors, appended. \param[in] stop Polled by the GCDs and factorisations.
     */
    constexpr void field_factor_primitive(const zpoly&                           p,
                                          std::size_t                            multiplicity,
                                          std::vector<mpolynomial_factor<zmod>>& out,
                                          stop_flag                              stop)
    {
      const std::size_t                n {p.variables()};
      const std::vector<std::uint64_t> m {monomial_content(p)};
      for (std::size_t w {0}; w < n; ++w) {
        if (m[w] > 0) {
          out.push_back({.factor       = zpoly::variable(w, n, p.context(), p.order()),
                         .multiplicity = checked_product(checked_size(m[w]), multiplicity)});
        }
      }
      zpoly                                 q    {without_monomial(p, m)};
      std::size_t                           v    {n};
      std::pair<std::int64_t, std::int64_t> best {};
      for (std::size_t w {0}; w < n; ++w) {
        if (!q.derivative(w).is_zero()) {
          // The least degree first: an image in x_v splits further than the polynomial with each degree more.
          const std::pair<std::int64_t, std::int64_t> key {q.degree(w), leading_in(q, w).total_degree()};
          if (v == n || key < best) {
            v    = w;
            best = key;
          }
        }
      }
      if (v == n) {
        if (!q.is_constant()) {
          // Every exponent a multiple of p: q = h^p, the coefficients their own p-th powers.
          const std::uint64_t              prime {p.context().to<std::uint64_t>()};
          std::vector<monomial_term<zmod>> terms;
          for (std::size_t k {0}; k < q.term_count(); ++k) {
            std::vector<std::uint64_t> e (q.exponents(k).begin(), q.exponents(k).end());
            for (std::uint64_t& x : e) {
              x /= prime;
            }
            terms.push_back({.exponents = std::move(e), .coefficient = q.coefficient(k)});
          }
          field_factor_primitive(zpoly::from_terms(n, terms, p.context(), p.order()),
                                 checked_product(multiplicity, checked_size(prime)), out, stop);
        }
        return;
      }
      const zpoly content {field_content(q, v, stop)};
      if (!content.is_constant()) {
        field_factor_primitive(content, multiplicity, out, stop);
        q = exact_quotient(q, content, stop);
      }
      // Yun in characteristic p: c = gcd(q, q'), w = q / c; then y = gcd(w, c), z = w / y holds the factors of
      // multiplicity i; what c keeps at the end has a vanishing derivative: the factors of multiplicity a multiple
      // of p, whole (one of multiplicity m with p ∤ m comes out whole at i = m), and those free of x_v but for x_v^p.
      zpoly c {gcd(q, q.derivative(v), stop)};
      zpoly w {exact_quotient(q, c, stop)};
      for (std::size_t i {1}; !w.is_constant(); ++i) {
        const zpoly y {gcd(w, c, stop)};
        const zpoly z {exact_quotient(w, y, stop)};
        if (!z.is_constant()) {
          field_factor_separable(z, v, i * multiplicity, out, stop);
        }
        w = y;
        c = exact_quotient(c, y, stop);
      }
      if (!c.is_constant()) {
        field_factor_primitive(c, multiplicity, out, stop);
      }
    }
  } // namespace detail::mfactor

  /*!
   * \brief The factorisation into irreducibles over the integers (see the file's description).
   * \param[in] p The polynomial.
   * \param[in] stop A flag that stops the factorisation, polled by the GCDs, at each point, each degree of the
   *            lifting and each subset of the recombination; none by default.
   * \return The unit (the content, with the leading coefficient's sign) and the irreducible factors, primitive with
   *         positive leading coefficients, with their multiplicities, by total degree then text; the unit zero and
   *         no factor for zero.
   * \throws std::length_error when the dense form of a polynomial in one variable that the method needs passes the
   *         largest vector, or a multiplicity passes `std::size_t` (both from 2^32 on, on a 32-bit build).
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr mpolynomial_factorization<integer> factor(const mpolynomial<integer>& p,
                                                                    stop_flag                   stop = nullptr)
  {
    mpolynomial_factorization<integer> out {.unit = integer {}, .factors = {}};
    if (p.is_zero()) {
      return out;
    }
    out = detail::mfactor::factor_integer(p, stop);
    detail::mfactor::sort_factors(out.factors);
    return out;
  }

  /*!
   * \brief The factorisation into irreducibles over the rationals: those over the integers of the polynomial
   *        times its denominators, made monic.
   * \param[in] p The polynomial. \param[in] stop A flag that stops the factorisation, as for the integers.
   * \return The unit (the leading coefficient) and the monic irreducible factors with their multiplicities, by
   *         total degree then text; the unit zero and no factor for zero.
   * \throws std::length_error when the dense form of a polynomial in one variable that the method needs passes the
   *         largest vector, or a multiplicity passes `std::size_t` (both from 2^32 on, on a 32-bit build).
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr mpolynomial_factorization<rational> factor(const mpolynomial<rational>& p,
                                                                     stop_flag                    stop = nullptr)
  {
    mpolynomial_factorization<rational> out {.unit = rational {}, .factors = {}};
    if (p.is_zero()) {
      return out;
    }
    out.unit = p.leading_coefficient();
    for (const mpolynomial_factor<integer>& f : factor(detail::mfactor::integral(p), stop).factors) {
      std::vector<monomial_term<rational>> terms;
      for (std::size_t k {0}; k < f.factor.term_count(); ++k) {
        terms.push_back({.exponents   = std::vector<std::uint64_t>(f.factor.exponents(k).begin(), f.factor.exponents(k).end()),
                         .coefficient = rational {f.factor.coefficient(k)} / rational {f.factor.leading_coefficient()}});
      }
      out.factors.push_back({.factor       = mpolynomial<rational>::from_terms(p.variables(), terms, {}, p.order()),
                             .multiplicity = f.multiplicity});
    }
    detail::mfactor::sort_factors(out.factors);
    return out;
  }

  /*!
   * \brief The factorisation into irreducibles over a prime field `GF(p)` (see the file's description).
   * \param[in] p The polynomial, modulo a prime.
   * \param[in] stop A flag that stops the factorisation, polled by the GCDs, at each point, each degree of the
   *            lifting and each subset of the recombination; none by default.
   * \return The unit (the leading coefficient) and the irreducible factors, monic, with their multiplicities, by total
   *         degree then text; the unit zero and no factor for zero.
   * \throws std::domain_error when the modulus is not prime.
   * \throws std::length_error when the field is too small for any point to serve and the Kronecker substitution's
   *         degree passes `2^20`.
   * \throws std::length_error when the dense form of a polynomial in one variable that the method needs passes the
   *         largest vector, or a multiplicity passes `std::size_t` (both from 2^32 on, on a 32-bit build).
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr mpolynomial_factorization<zmod> factor(const mpolynomial<zmod>& p,
                                                                 stop_flag                stop = nullptr)
  {
    if (!ntheory::is_prime(p.context())) {
      throw std::domain_error {"mpolynomial: factorisation needs a prime modulus"};
    }
    mpolynomial_factorization<zmod> out {.unit = p.zero(), .factors = {}};
    if (p.is_zero()) {
      return out;
    }
    out.unit = p.leading_coefficient();
    detail::mfactor::field_factor_primitive(detail::gcd_normal(p), 1, out.factors, stop);
    detail::mfactor::sort_factors(out.factors);
    return out;
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_MULTIVARIATE_FACTOR_HPP
