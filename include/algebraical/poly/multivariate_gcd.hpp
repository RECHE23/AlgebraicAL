/*!
 * \file algebraical/poly/multivariate_gcd.hpp
 * \brief The GCD of two \ref algebraical::mpolynomial "polynomials in several variables" over the integers, the
 *        rationals or a prime field, and the content and primitive part over the integers.
 *
 *        Its one key idea: over the integers, Zippel's sparse modular method. Modulo a word prime, the GCD scaled
 *        so that its leading coefficient in the main variable is `γ`, the GCD of both leading coefficients, has
 *        images that are known exactly (the monic univariate GCD times `γ`), so it is interpolated one parameter at
 *        a time: the first image gives its monomials, and every later one is a small linear system (transposed
 *        Vandermonde) at powers of one point; the primes then combine by the Chinese remainder theorem, and the
 *        result is kept only if it divides both. Past the primes the heuristic GCD of Char, Geddes and Gonnet, then
 *        the subresultant remainder sequence. Over a prime field of word size the same method with that one prime,
 *        the remainder sequence when it fails four draws; over a larger prime the remainder sequence; a composite
 *        modulus is refused.
 */
#ifndef ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP
#define ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "../core/random.hpp"
#include "../core/size.hpp"
#include "../core/stop.hpp"
#include "../field/fq.hpp"
#include "../field/ring.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../ntheory/multimodular.hpp"
#include "../ntheory/primes.hpp"
#include "../rational/value.hpp"
#include "modular.hpp"
#include "multivariate.hpp"

namespace algebraical {

  /*!
   * \brief The content of a polynomial over the integers: the GCD of its coefficients, positive (0 for zero).
   * \param[in] p The polynomial. \param[in] stop Polled at each coefficient. \return The content.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer content(const mpolynomial<integer>& p,
                                          stop_flag                   stop = nullptr)
  {
    integer out {};
    for (std::size_t k {0}; k < p.term_count(); ++k) {
      detail::throw_if_stopped(stop);
      out = gcd(out, p.coefficient(k));
    }
    return out;
  }

  namespace detail {

    /*!
     * \brief The quotient of a division known to be exact. \param[in] a The dividend. \param[in] b A divisor of it.
     * \param[in] stop Polled by the division. \return `a / b`. \throws algebraical::stopped when `stop` is set.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> exact_quotient(const mpolynomial<R>& a,
                                                          const mpolynomial<R>& b,
                                                          stop_flag             stop = nullptr)
    {
      return divide_if_exact(a, b, stop).value_or(mpolynomial<R> {a.variables(), a.context(), a.order()});
    }
  } // namespace detail

  /*!
   * \brief The primitive part of a polynomial over the integers: divided by its content, its leading coefficient
   *        positive (zero for zero).
   * \param[in] p The polynomial. \param[in] stop Polled by the content and the division. \return The primitive part.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr mpolynomial<integer> primitive_part(const mpolynomial<integer>& p,
                                                              stop_flag                   stop = nullptr)
  {
    if (p.is_zero()) {
      return p;
    }
    integer c {content(p, stop)};
    if (p.leading_coefficient().is_negative()) {
      c = -c;
    }
    return detail::exact_quotient(p, mpolynomial<integer>::constant(c, p.variables(), p.order()), stop);
  }

  namespace detail {

    /*!
     * \brief The nonzero coefficients of a polynomial in one variable, by increasing power: unlike
     *        `mpolynomial::coefficients_in`, the powers absent cost nothing, so that `x^(10^9)` is cheap.
     * \param[in] p The polynomial. \param[in] v The variable. \return The coefficients, polynomials free of `x_v`.
     */
    template <class R>
    [[nodiscard]] constexpr std::vector<mpolynomial<R>> nonzero_coefficients_in(const mpolynomial<R>& p,
                                                                                std::size_t           v)
    {
      std::vector<std::size_t> rank(p.term_count());
      for (std::size_t k {0}; k < rank.size(); ++k) {
        rank[k] = k;
      }
      // By power, then by place: the terms of one coefficient keep their order (stable_sort is not constexpr).
      std::ranges::sort(rank, [&p, v](std::size_t i, std::size_t j) {
                          const std::uint64_t a {p.exponents(i)[v]};
                          const std::uint64_t b {p.exponents(j)[v]};
                          return a < b || (a == b && i < j);
                        });
      std::vector<mpolynomial<R>> out;
      std::size_t                 from {0};
      while (from < rank.size()) {
        const std::uint64_t           power {p.exponents(rank[from])[v]};
        std::vector<monomial_term<R>> terms;
        std::size_t                   at    {from};
        while (at < rank.size() && p.exponents(rank[at])[v] == power) {
          std::vector<std::uint64_t> e(p.exponents(rank[at]).begin(), p.exponents(rank[at]).end());
          e[v]                        = 0;
          terms.push_back({.exponents = std::move(e), .coefficient = p.coefficient(rank[at])});
          ++at;
        }
        out.push_back(mpolynomial<R>::from_terms(p.variables(), terms, p.context(), p.order()));
        from = at;
      }
      return out;
    }

    //! \brief The first variable in which either polynomial has positive degree. \param[in] a,b The polynomials.
    //! \return It, or the number of variables when both are constants.
    template <class R>
    [[nodiscard]] constexpr std::size_t main_variable(const mpolynomial<R>& a,
                                                      const mpolynomial<R>& b)
    {
      for (std::size_t v {0}; v < a.variables(); ++v) {
        if (a.degree(v) > 0 || b.degree(v) > 0) {
          return v;
        }
      }
      return a.variables();
    }

    /*!
     * \brief A polynomial made canonical as a GCD: over the integers its leading coefficient positive, over a field
     *        monic.
     * \param[in] p The polynomial, nonzero. \return It.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> gcd_normal(const mpolynomial<R>& p)
    {
      if constexpr (std::same_as<R, integer>) {
        if (p.leading_coefficient().is_negative()) {
          return -p;
        }
        return p;
      }
      else {
        return p * (p.one() / p.leading_coefficient());
      }
    }

    /*!
     * \brief `x_v^k` as a polynomial shaped as `p`. \param[in] p The shape. \param[in] v The variable.
     * \param[in] k The power. \return It.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> variable_power(const mpolynomial<R>& p,
                                                          std::size_t           v,
                                                          std::uint64_t         k)
    {
      std::vector<std::uint64_t> e(p.variables(), 0);
      e[v]                                                          = k;
      return mpolynomial<R>::from_terms(p.variables(), {{.exponents = std::move(e), .coefficient = p.one()}}, p.context(),
                                        p.order());
    }

    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> prs_gcd(const mpolynomial<R>& a,
                                                   const mpolynomial<R>& b,
                                                   stop_flag             stop = nullptr);

    /*!
     * \brief The GCD of two nonzero constants: over the integers theirs, over a field 1.
     * \param[in] a,b The constants. \return It, as a polynomial.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> constant_gcd(const mpolynomial<R>& a,
                                                        const mpolynomial<R>& b)
    {
      if constexpr (std::same_as<R, integer>) {
        return mpolynomial<R>::constant(gcd(a.coefficient(0), b.coefficient(0)), a.variables(), a.order());
      }
      else {
        return mpolynomial<R>::constant(a.one(), a.variables(), a.order());
      }
    }

    /*!
     * \brief The content of a polynomial in one variable: the GCD of its coefficients in it, polynomials free of it.
     * \param[in] p The polynomial, nonzero. \param[in] v The variable. \param[in] stop Polled as \ref prs_gcd does.
     * \return The content, normalised.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> content_in(const mpolynomial<R>& p,
                                                      std::size_t           v,
                                                      stop_flag             stop)
    {
      mpolynomial<R> out {p.variables(), p.context(), p.order()};
      for (const mpolynomial<R>& c : nonzero_coefficients_in(p, v)) {
        out = prs_gcd(out, c, stop);
      }
      return out;
    }

    /*!
     * \brief The pseudo-remainder in one variable: `b`'s leading coefficient in it times the remainder, as often as
     *        the degrees ask, so that no division is needed (a factor free of the variable, which the primitive part
     *        removes).
     * \param[in] a The dividend. \param[in] b The divisor, of positive degree in `v`. \param[in] v The variable.
     * \param[in] stop Polled at each step. \return A remainder of degree in `v` below `b`'s.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> pseudo_remainder(const mpolynomial<R>& a,
                                                            const mpolynomial<R>& b,
                                                            std::size_t           v,
                                                            stop_flag             stop)
    {
      const std::int64_t   top  {b.degree(v)};
      const mpolynomial<R> lead {nonzero_coefficients_in(b, v).back()};
      mpolynomial<R>       r    {a};
      while (!r.is_zero() && r.degree(v) >= top) {
        algebraical::detail::throw_if_stopped(stop);
        const std::int64_t   shift {r.degree(v) - top};
        const mpolynomial<R> head  {nonzero_coefficients_in(r, v).back()};
        r = (lead * r) - (head * variable_power(r, v, static_cast<std::uint64_t>(shift)) * b);
      }
      return r;
    }

    /*!
     * \brief The pseudo-remainder proper: `lc(b)^(deg a − deg b + 1) · a mod b` in one variable, the powers the steps
     *        did not use made up at the end. \param[in] a The dividend, of degree in `v` at least `b`'s.
     * \param[in] b The divisor, of positive degree in `v`. \param[in] v The variable. \param[in] stop Polled at each
     *            step. \return It.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> strict_pseudo_remainder(const mpolynomial<R>& a,
                                                                   const mpolynomial<R>& b,
                                                                   std::size_t           v,
                                                                   stop_flag             stop)
    {
      const std::int64_t   top  {b.degree(v)};
      const mpolynomial<R> lead {nonzero_coefficients_in(b, v).back()};
      mpolynomial<R>       r    {a};
      std::uint64_t        owed {static_cast<std::uint64_t>(a.degree(v) - top + 1)};
      while (!r.is_zero() && r.degree(v) >= top) {
        algebraical::detail::throw_if_stopped(stop);
        const std::int64_t   shift {r.degree(v) - top};
        const mpolynomial<R> head  {nonzero_coefficients_in(r, v).back()};
        r = (lead * r) - (head * variable_power(r, v, static_cast<std::uint64_t>(shift)) * b);
        --owed;
      }
      return r * pow(lead, owed);
    }

    /*!
     * \brief The GCD by the subresultant remainder sequence (Collins, Brown) in the first variable that occurs: the
     *        contents in it by GCDs in the others first; then each pseudo-remainder divided exactly by `β_i`, known
     *        from the leading coefficients (`ψ_(i+1) = (−a_i)^(d_(i−1)) / ψ_i^(d_(i−1) − 1)`, `β_(i+1) = −a_i
     *        ψ_(i+1)^(d_i)`), so that no content is computed along the way, only the last remainder's: the primitive
     *        sequence's content at each step had made GCDs over small prime fields, where Zippel's method runs short of
     *        points, last minutes. Over the integers or a field (an integral domain whose constants' GCD is known).
     * \param[in] a,b The polynomials. \param[in] stop Polled at each pseudo-remainder step (none by default, as
     *            declared above). \return Their GCD, normalised (\ref gcd_normal); zero for two zeros.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> prs_gcd(const mpolynomial<R>& a,
                                                   const mpolynomial<R>& b,
                                                   stop_flag             stop)
    {
      if (a.is_zero()) {
        if (b.is_zero()) {
          return b;
        }
        return gcd_normal(b);
      }
      if (b.is_zero()) {
        return gcd_normal(a);
      }
      const std::size_t v {main_variable(a, b)};
      if (v == a.variables()) {
        return constant_gcd(a, b);
      }
      const mpolynomial<R> ca {content_in(a, v, stop)};
      const mpolynomial<R> cb {content_in(b, v, stop)};
      const mpolynomial<R> c  {prs_gcd(ca, cb, stop)};
      mpolynomial<R>       x  {exact_quotient(a, ca, stop)};
      mpolynomial<R>       y  {exact_quotient(b, cb, stop)};
      if (x.degree(v) < y.degree(v)) {
        std::swap(x, y);
      }
      const mpolynomial<R> one   {mpolynomial<R>::constant(a.one(), a.variables(), a.order())};
      std::int64_t         d     {x.degree(v) - y.degree(v)};
      mpolynomial<R>       beta  {-one}; // (−1)^(d + 1)
      mpolynomial<R>       psi   {-one};
      if (d % 2 != 0) {
        beta = one;
      }
      while (y.degree(v) > 0) {
        const mpolynomial<R> r {strict_pseudo_remainder(x, y, v, stop)};
        if (r.is_zero()) {
          return gcd_normal(c * exact_quotient(y, content_in(y, v, stop), stop));
        }
        const mpolynomial<R> next {exact_quotient(r, beta, stop)};
        const mpolynomial<R> lead {-nonzero_coefficients_in(y, v).back()};
        if (d > 0) {
          psi = exact_quotient(pow(lead, static_cast<std::uint64_t>(d)), pow(psi, static_cast<std::uint64_t>(d - 1)), stop);
        }
        d    = y.degree(v) - next.degree(v);
        beta = lead * pow(psi, static_cast<std::uint64_t>(d));
        x    = std::move(y);
        y    = next;
      }
      return gcd_normal(c); // the primitive parts' GCD is free of v: a constant of the ring
    }

    //! \brief The largest coefficient in absolute value. \param[in] p The polynomial. \return It.
    [[nodiscard]] constexpr integer max_norm(const mpolynomial<integer>& p)
    {
      integer out {};
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        out = std::max(out, abs(p.coefficient(k)));
      }
      return out;
    }

    /*!
     * \brief A polynomial read back from its value at `x_v = ξ`: each integer coefficient split into balanced digits
     *        in base `ξ`, in `(−ξ/2, ξ/2]`, the `k`-th digit the coefficient of `x_v^k`.
     * \param[in] h The value, free of `x_v`. \param[in] xi `ξ`, at least 2. \param[in] v The variable.
     * \return The polynomial.
     */
    [[nodiscard]] constexpr mpolynomial<integer> interpolate(const mpolynomial<integer>& h,
                                                             const integer&              xi,
                                                             std::size_t                 v)
    {
      const integer                        half {xi >> 1U};
      std::vector<monomial_term<integer>>  terms;
      for (std::size_t k {0}; k < h.term_count(); ++k) {
        integer       rest  {h.coefficient(k)};
        std::uint64_t power {0};
        while (!rest.is_zero()) {
          integer digit {div_rem(rest, xi, rounding::euclidean).remainder};
          if (digit > half) {
            digit -= xi;
          }
          rest = div_rem(rest - digit, xi, rounding::toward_zero).quotient;
          if (!digit.is_zero()) {
            std::vector<std::uint64_t> e(h.exponents(k).begin(), h.exponents(k).end());
            e[v]                        = power;
            terms.push_back({.exponents = std::move(e), .coefficient = std::move(digit)});
          }
          ++power;
        }
      }
      return mpolynomial<integer>::from_terms(h.variables(), terms, {}, h.order());
    }

    //! \brief The number of evaluation points the heuristic GCD tries before it gives up.
    inline constexpr int heuristic_tries {6};

    //! \brief The bound at or below which the modular GCD takes no more primes (\ref
    //!        algebraical::detail::word_prime_below "word_prime_below" needs one above 1000; the last prime is 1009).
    inline constexpr limb modular_floor {1010};

    //! \brief The draws of an evaluation point the modular GCD makes before it gives the prime up.
    inline constexpr int point_tries {16};

    //! \brief The draws of points \ref algebraical::detail::prime_field_gcd "prime_field_gcd" makes before the
    //!        subresultant remainder sequence.
    inline constexpr int field_gcd_tries {4};

    //! \brief The methods the GCD over the integers tries, in turn, before the subresultant remainder sequence.
    struct gcd_strategy
    {
      limb      first_prime;    //!< The odd bound below which the modular GCD takes its primes, 0 for none.
      int       tries;          //!< The heuristic GCD's number of points, 0 for none.
      stop_flag stop {nullptr}; //!< Polled at each prime, point and remainder step; none by default.
    };

    //! \brief The strategy of \ref algebraical::gcd "gcd": primes below `2^62`, then six heuristic points.
    inline constexpr gcd_strategy default_gcd_strategy {.first_prime = word_prime_start + 1, .tries = heuristic_tries};

    [[nodiscard]] constexpr mpolynomial<integer> integer_gcd(const mpolynomial<integer>& a,
                                                             const mpolynomial<integer>& b,
                                                             const gcd_strategy&         strategy);

    //! \brief The largest degree of a divisor that \ref remainder_divides reduces by.
    inline constexpr std::uint64_t remainder_degree_limit {64};

    //! \brief The bits past the operands' largest coefficient that a coefficient of \ref remainder_divides's
    //!        remainder may reach before it leaves the question to `divide_if_exact`.
    inline constexpr std::size_t remainder_bit_margin {256};

    /*!
     * \brief Whether `h` divides `f`, from the remainder alone, where both are polynomials in one variable `x_v`, `h`
     *        of degree 1 to \ref remainder_degree_limit with leading coefficient ±1, and the quotient would be far
     *        longer than `f`: `f mod h` by Horner's rule over the gaps between `f`'s exponents, each `x^gap mod h` by
     *        repeated squaring, in as many coefficients as `h` has. A division by `h` stays in the integers, its
     *        leading coefficient being a unit, so the remainder is zero exactly when `h` divides `f`.
     * \param[in] f,h The polynomials, nonzero, of the same shape. \param[in] stop Polled at each product.
     * \return Whether `h` divides `f`; nothing where the case does not apply, or once a coefficient passes the
     *         operands' largest by \ref remainder_bit_margin bits (a root of `h` off the unit circle makes them grow
     *         with the degree), for `divide_if_exact` to decide.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<bool> remainder_divides(const mpolynomial<integer>& f,
                                                                  const mpolynomial<integer>& h,
                                                                  stop_flag                   stop)
    {
      const std::size_t n {f.variables()};
      std::size_t       v {n};
      for (std::size_t w {0}; w < n; ++w) {
        if (f.degree(w) > 0 || h.degree(w) > 0) {
          if (v != n) {
            return std::nullopt; // several variables
          }
          v = w;
        }
      }
      if (v == n || h.degree(v) <= 0 || f.degree(v) < h.degree(v)) {
        return std::nullopt;
      }
      const auto d {static_cast<std::uint64_t>(h.degree(v))};
      const auto e {static_cast<std::uint64_t>(f.degree(v))};
      // About d² products per bit of each gap, against a quotient of up to e − d + 1 terms.
      if (d > remainder_degree_limit ||
          static_cast<std::uint64_t>(f.term_count()) * d * d * static_cast<std::uint64_t>(std::bit_width(e)) >= e - d + 1) {
        return std::nullopt;
      }
      const integer& lead {h.coefficient(0)}; // x_v^d, in one variable the greatest monomial in every order
      if (abs(lead) != integer {1}) {
        return std::nullopt;
      }
      const auto           size {static_cast<std::size_t>(d)};
      std::vector<integer> low(size); // h / lead = x^d + low: x^d is −low modulo h
      std::size_t          bits {0};
      for (std::size_t k {0}; k < h.term_count(); ++k) {
        const std::uint64_t x {h.exponents(k)[v]};
        if (x < d) {
          low[static_cast<std::size_t>(x)] = lead.is_negative() ? -h.coefficient(k) : h.coefficient(k);
        }
        bits = std::max(bits, h.coefficient(k).bit_length());
      }
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        bits = std::max(bits, f.coefficient(k).bit_length());
      }
      const std::size_t limit {bits + remainder_bit_margin};
      const auto        small = [limit](const std::vector<integer>& r) {
                                  return std::ranges::all_of(r, [limit](const integer& c) { return c.bit_length() <= limit; });
                                };
      // a·b mod h, a and b of degree below d.
      const auto times = [&](const std::vector<integer>& a, const std::vector<integer>& b) {
                           algebraical::detail::throw_if_stopped(stop);
                           std::vector<integer> p((2 * size) - 1);
                           for (std::size_t i {0}; i < size; ++i) {
                             if (!a[i].is_zero()) {
                               for (std::size_t j {0}; j < size; ++j) {
                                 if (!b[j].is_zero()) {
                                   p[i + j] += a[i] * b[j];
                                 }
                               }
                             }
                           }
                           for (std::size_t i {p.size() - 1}; i >= size; --i) {
                             if (!p[i].is_zero()) {
                               const integer top {p[i]};
                               for (std::size_t j {0}; j < size; ++j) {
                                 p[i - size + j] -= top * low[j];
                               }
                             }
                           }
                           p.resize(size);
                           return p;
                         };
      std::vector<integer> x(size); // x mod h
      if (size == 1) {
        x[0] = -low[0];
      }
      else {
        x[1] = integer {1};
      }
      // x^g mod h by repeated squaring; nothing once a coefficient is too large.
      const auto power = [&](std::uint64_t g) -> std::optional<std::vector<integer>> {
                           std::vector<integer> out(size);
                           out[0] = integer {1};
                           std::vector<integer> base {x};
                           while (g != 0) {
                             if ((g & 1U) != 0) {
                               out = times(out, base);
                               if (!small(out)) {
                                 return std::nullopt;
                               }
                             }
                             g >>= 1U;
                             if (g != 0) {
                               base = times(base, base);
                               if (!small(base)) {
                                 return std::nullopt;
                               }
                             }
                           }
                           return out;
                         };
      // Horner's rule: f = (…(c_0 x^(e_0 − e_1) + c_1) x^(e_1 − e_2) + …) x^(e_last), its terms from the highest.
      std::vector<integer> r(size);
      std::uint64_t        previous {f.exponents(0)[v]};
      r[0] = f.coefficient(0);
      for (std::size_t k {1}; k <= f.term_count(); ++k) {
        const std::uint64_t                       next {k < f.term_count() ? f.exponents(k)[v] : 0};
        const std::optional<std::vector<integer>> step {power(previous - next)};
        if (!step.has_value()) {
          return std::nullopt;
        }
        r = times(r, *step);
        if (k < f.term_count()) {
          r[0] += f.coefficient(k);
        }
        if (!small(r)) {
          return std::nullopt;
        }
        previous = next;
      }
      return std::ranges::all_of(r, [](const integer& c) { return c.is_zero(); });
    }

    /*!
     * \brief Whether `h` divides `f`: by \ref remainder_divides where it applies, otherwise by `divide_if_exact`.
     * \param[in] f,h The polynomials, nonzero, of the same shape. \param[in] stop Polled as both do.
     * \return It. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr bool divides(const mpolynomial<integer>& f,
                                         const mpolynomial<integer>& h,
                                         stop_flag                   stop)
    {
      const std::optional<bool> quick {remainder_divides(f, h, stop)};
      return quick.has_value() ? *quick : divide_if_exact(f, h, stop).has_value();
    }

    /*!
     * \brief The heuristic GCD of Char, Geddes and Gonnet over the integers: the last variable that occurs evaluated
     *        at `ξ`, the GCD of the values (in one variable fewer), read back by \ref interpolate, its primitive part
     *        kept when it divides both polynomials; at `strategy.tries` points `ξ`, each larger, as SymPy chooses them.
     * \param[in] a,b The polynomials, neither a monomial. \param[in] strategy The methods, for the values' GCD too.
     * \return Their GCD, or nothing when no point succeeded.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<integer>> heuristic_gcd(const mpolynomial<integer>& a,
                                                                              const mpolynomial<integer>& b,
                                                                              const gcd_strategy&         strategy)
    {
      std::size_t v {a.variables() - 1};
      while (a.degree(v) == 0 && b.degree(v) == 0) {
        --v;
      }
      const integer              common {gcd(content(a, strategy.stop), content(b, strategy.stop))};
      const mpolynomial<integer> f      {primitive_part(a, strategy.stop)};
      const mpolynomial<integer> g      {primitive_part(b, strategy.stop)};
      const integer              fn     {max_norm(f)};
      const integer              gn     {max_norm(g)};
      const integer              bound  {(std::min(fn, gn) << 1U) + integer {29}};
      // ξ ≥ 2⌊‖f‖/|lc f|⌋ + 4 > 2(1 + ‖f‖/|lc f|): twice a Cauchy bound on the roots of f, strictly. A common factor k
      // then has |k(ξ)| > ξ/2, while a content read back from balanced digits is at most ξ/2, so that a candidate
      // dividing both is the GCD and not a proper divisor of it (+ 2 let ξ be twice a common root: 2x² − 19999x −
      // 10000 and 2x² − 20001x + 10000, whose GCD x − 10000 came back as 1). The argument holds in one variable and,
      // under lex, for the leading coefficient in the others.
      const integer least               {(std::min(fn / abs(f.leading_coefficient()), gn / abs(g.leading_coefficient())) << 1U) +
                                         integer {4}};
      integer       xi                  {std::max(std::min(bound, integer {99} *isqrt(bound)), least)};
      for (int attempt {0}; attempt < strategy.tries; ++attempt) {
        algebraical::detail::throw_if_stopped(strategy.stop);
        const mpolynomial<integer> fx {f.substitute(v, xi)};
        const mpolynomial<integer> gx {g.substitute(v, xi)};
        if (!fx.is_zero() && !gx.is_zero()) {
          const mpolynomial<integer> h {primitive_part(interpolate(integer_gcd(fx, gx, strategy), xi, v), strategy.stop)};
          if (divides(f, h, strategy.stop) && divides(g, h, strategy.stop)) {
            return h * common;
          }
        }
        xi = (xi * integer {73794} *isqrt(isqrt(xi))) / integer {27011};
      }
      return std::nullopt;
    }

    //! \brief `a + b mod p`. \param[in] a,b Residues. \param[in] p The modulus, below `2^63`. \return It.
    [[nodiscard]] constexpr limb add_mod(limb a,
                                         limb b,
                                         limb p) noexcept
    {
      const limb sum {a + b};
      return sum >= p ? sum - p : sum;
    }

    //! \brief `a^e mod p` by squaring. \param[in] a A residue. \param[in] e The exponent.
    //! \param[in] modulus The prime. \return It.
    [[nodiscard]] constexpr limb word_power(limb                              a,
                                            std::uint64_t                     e,
                                            const ntheory::detail::modulus64& modulus) noexcept
    {
      limb out {1};
      while (e != 0) {
        if ((e & 1U) != 0) {
          out = modulus.mul(out, a);
        }
        a   = modulus.mul(a, a);
        e >>= 1U;
      }
      return out;
    }

    //! \brief A polynomial modulo a word prime, sparse: `n` exponents per term, the monomials distinct, their order
    //!        that of the function that made it.
    struct word_mpoly
    {
      std::size_t                n {0};        //!< The number of variables.
      std::vector<std::uint64_t> exponents;    //!< `n` per term.
      std::vector<limb>          coefficients; //!< One per term, nonzero.

      //! \brief Zero. \param[in] variables The number of variables.
      constexpr explicit word_mpoly(std::size_t variables) :
        n {variables}
      {}

      //! \brief The number of terms. \return It.
      [[nodiscard]] constexpr std::size_t size() const noexcept
      {
        return coefficients.size();
      }

      //! \brief A term's monomial. \param[in] k The term. \return Its exponents.
      [[nodiscard]] constexpr std::span<const std::uint64_t> monomial(std::size_t k) const
      {
        return std::span<const std::uint64_t> {exponents}.subspan(k * n, n);
      }

      //! \brief A term appended. \param[in] e Its exponents. \param[in] c Its coefficient.
      constexpr void push(std::span<const std::uint64_t> e,
                          limb                           c)
      {
        exponents.insert(exponents.end(), e.begin(), e.end());
        coefficients.push_back(c);
      }

      //! \brief The degree in a variable, 0 for zero. \param[in] v The variable. \return It.
      [[nodiscard]] constexpr std::uint64_t degree(std::size_t v) const
      {
        std::uint64_t out {0};
        for (std::size_t k {0}; k < size(); ++k) {
          out = std::max(out, exponents[(k * n) + v]);
        }
        return out;
      }
    };

    //! \brief An integer polynomial modulo a prime, its zero terms dropped. \param[in] f The polynomial.
    //! \param[in] p The prime. \return The image, in `f`'s order.
    [[nodiscard]] constexpr word_mpoly word_image(const mpolynomial<integer>& f,
                                                  limb                        p)
    {
      word_mpoly out {f.variables()};
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        const limb c {word_residue(f.coefficient(k), p)};
        if (c != 0) {
          out.push(f.exponents(k), c);
        }
      }
      return out;
    }

    //! \brief Terms with equal monomials added, in lexicographic order, the zero sums dropped.
    //! \param[in] f The terms. \param[in] p The prime. \return The polynomial.
    [[nodiscard]] constexpr word_mpoly word_combine(const word_mpoly& f,
                                                    limb              p)
    {
      std::vector<std::size_t> order(f.size());
      std::iota(order.begin(), order.end(), std::size_t {0});
      std::ranges::sort(order, [&f](std::size_t i, std::size_t j) {
                          return std::ranges::lexicographical_compare(f.monomial(i), f.monomial(j));
                        });
      word_mpoly sums {f.n};
      for (const std::size_t k : order) {
        if (sums.size() > 0 && std::ranges::equal(sums.monomial(sums.size() - 1), f.monomial(k))) {
          sums.coefficients.back() = add_mod(sums.coefficients.back(), f.coefficients[k], p);
        }
        else {
          sums.push(f.monomial(k), f.coefficients[k]);
        }
      }
      word_mpoly out {f.n};
      for (std::size_t k {0}; k < sums.size(); ++k) {
        if (sums.coefficients[k] != 0) {
          out.push(sums.monomial(k), sums.coefficients[k]);
        }
      }
      return out;
    }

    //! \brief A polynomial modulo a prime with a value put for one variable. \param[in] f The polynomial.
    //! \param[in] y The variable. \param[in] alpha The value. \param[in] modulus The prime. \return It, combined.
    [[nodiscard]] constexpr word_mpoly word_substitute(const word_mpoly&                 f,
                                                       std::size_t                       y,
                                                       limb                              alpha,
                                                       const ntheory::detail::modulus64& modulus)
    {
      word_mpoly                 moved {f.n};
      std::vector<std::uint64_t> e(f.n);
      for (std::size_t k {0}; k < f.size(); ++k) {
        std::ranges::copy(f.monomial(k), e.begin());
        const limb c {modulus.mul(f.coefficients[k], word_power(alpha, e[y], modulus))};
        e[y] = 0;
        moved.push(e, c);
      }
      return word_combine(moved, modulus.value);
    }

    /*!
     * \brief The values of a polynomial at the powers `β^1, β^2, …` of a point for its parameters, as polynomials in
     *        `x_v`: each term's value multiplied, at each step, by its monomial's value at `β` (Zippel's trick, one
     *        product per term and step).
     */
    struct word_walk
    {
      std::vector<limb>          value;  //!< Each term's value at the last step.
      std::vector<limb>          step;   //!< Each term's monomial at `β`.
      std::vector<std::uint64_t> power;  //!< Each term's degree in `x_v`.
      std::size_t                length; //!< The polynomial's degree in `x_v`, plus one.

      /*!
       * \brief The walk of a polynomial. \param[in] f The polynomial. \param[in] v The main variable.
       * \param[in] params The parameters. \param[in] beta Their values. \param[in] modulus The prime.
       */
      constexpr word_walk(const word_mpoly&                 f,
                          std::size_t                       v,
                          std::span<const std::size_t>      params,
                          std::span<const limb>             beta,
                          const ntheory::detail::modulus64& modulus) :
        value {f.coefficients},
        length {checked_sum(checked_size(f.degree(v)), 1)}
      {
        for (std::size_t k {0}; k < f.size(); ++k) {
          limb s {1};
          for (std::size_t i {0}; i < params.size(); ++i) {
            s = modulus.mul(s, word_power(beta[i], f.exponents[(k * f.n) + params[i]], modulus));
          }
          step.push_back(s);
          power.push_back(f.exponents[(k * f.n) + v]);
        }
      }

      /*!
       * \brief The value at the next power of `β`. \param[in] modulus The prime.
       * \return Its coefficients in `x_v`, from the constant up, `length` of them (not trimmed).
       */
      [[nodiscard]] constexpr std::vector<limb> next(const ntheory::detail::modulus64& modulus)
      {
        std::vector<limb> out(length, 0);
        for (std::size_t k {0}; k < value.size(); ++k) {
          value[k]       = modulus.mul(value[k], step[k]);
          const auto at {static_cast<std::size_t>(power[k])}; // below length, a size_t
          out[at]        = add_mod(out[at], value[k], modulus.value);
        }
        return out;
      }
    };

    /*!
     * \brief The solution of Zippel's transposed Vandermonde system `Σ_l c_l r_l^s = a_s`, `s = 1 … q`, in `O(q²)`,
     *        checked against one more equation, `s = q + 1`.
     * \param[in] roots The `r_l`, distinct and nonzero. \param[in] values The `a_s`, at least `q + 1`.
     * \param[in] modulus The prime. \return The `c_l`, or nothing when the check fails.
     */
    [[nodiscard]] constexpr std::optional<std::vector<limb>> transposed_vandermonde(std::span<const limb>             roots,
                                                                                    std::span<const limb>             values,
                                                                                    const ntheory::detail::modulus64& modulus)
    {
      const limb        p      {modulus.value};
      const std::size_t q      {roots.size()};
      // M(z) = Π (z − r_l), from the constant up; then for each l, M(z) / (z − r_l) by synthetic division.
      std::vector<limb> master {1};
      for (const limb r : roots) {
        master.insert(master.begin(), 0);
        for (std::size_t k {0}; k + 1 < master.size(); ++k) {
          master[k] = sub_mod(master[k], modulus.mul(r, master[k + 1]), p);
        }
      }
      std::vector<limb> out;
      out.reserve(q);
      std::vector<limb> quotient(q);
      for (const limb r : roots) {
        quotient[q - 1] = 1;
        for (std::size_t k {q - 1}; k > 0; --k) {
          quotient[k - 1] = add_mod(master[k], modulus.mul(r, quotient[k]), p);
        }
        limb sum   {0};
        limb value {0}; // the quotient at r, by Horner's rule
        for (std::size_t k {q}; k > 0; --k) {
          sum   = add_mod(sum, modulus.mul(quotient[k - 1], values[k - 1]), p);
          value = add_mod(modulus.mul(value, r), quotient[k - 1], p);
        }
        out.push_back(modulus.mul(sum, word_inverse(modulus.mul(r, value), p)));
      }
      limb check {0};
      for (std::size_t l {0}; l < q; ++l) {
        check = add_mod(check, modulus.mul(out[l], word_power(roots[l], q + 1, modulus)), p);
      }
      if (check != values[q]) {
        return std::nullopt;
      }
      return out;
    }

    /*!
     * \brief The polynomial through points, by Newton's divided differences, each column's differences of abscissas
     *        inverted together (Montgomery's trick: one inverse and three products each, where an inverse each made
     *        the `N²/2` inverses the cost). \param[in] xs The abscissas, distinct. \param[in] ys The values.
     * \param[in] modulus The prime. \param[in] stop Polled at each column. \return Its coefficients, from the constant
     * up. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<limb> newton_interpolation(std::span<const limb>             xs,
                                                                   std::vector<limb>                 ys,
                                                                   const ntheory::detail::modulus64& modulus,
                                                                   stop_flag                         stop = nullptr)
    {
      const limb        p {modulus.value};
      const std::size_t n {xs.size()};
      std::vector<limb> prefix(n, 0); // prefix[i]: the product of the column's differences before the i-th
      for (std::size_t j {1}; j < n; ++j) {
        algebraical::detail::throw_if_stopped(stop);
        limb running {1};
        for (std::size_t i {j}; i < n; ++i) {
          prefix[i] = running;
          running   = modulus.mul(running, sub_mod(xs[i], xs[i - j], p));
        }
        limb inverse {word_inverse(running, p)}; // of the product of the differences x_j − x_0 … x_i − x_{i−j}
        for (std::size_t i {n - 1}; i >= j; --i) {
          const limb difference {sub_mod(xs[i], xs[i - j], p)};
          ys[i]   = modulus.mul(sub_mod(ys[i], ys[i - 1], p), modulus.mul(inverse, prefix[i]));
          inverse = modulus.mul(inverse, difference);
        }
      }
      std::vector<limb> out {ys[n - 1]};
      for (std::size_t i {n - 1}; i > 0; --i) {
        // out ← out · (z − x_{i−1}) + y_{i−1}
        out.insert(out.begin(), 0);
        for (std::size_t k {0}; k + 1 < out.size(); ++k) {
          out[k] = sub_mod(out[k], modulus.mul(xs[i - 1], out[k + 1]), p);
        }
        out[0] = add_mod(out[0], ys[i - 1], p);
      }
      return out;
    }

    //! \brief The points of the modular GCD, from SplitMix64: the same sequence on every run and platform.
    struct point_source
    {
      std::uint64_t state {0}; //!< The generator's state.

      //! \brief The next point. \param[in] p The prime. \return It, in `[1, p)`.
      [[nodiscard]] constexpr limb draw(limb p) noexcept
      {
        state           += 0x9E37'79B9'7F4A'7C15U;
        std::uint64_t z {state};
        z                = (z ^ (z >> 30U)) * 0xBF58'476D'1CE4'E5B9U;
        z                = (z ^ (z >> 27U)) * 0x94D0'49BB'1331'11EBU;
        z               ^= z >> 31U;
        return 1 + (z % (p - 1));
      }
    };

    //! \brief A polynomial in `x_v` alone as its dense coefficients, trimmed. \param[in] f The polynomial.
    //! \param[in] v The variable. \return Them, from the constant up.
    [[nodiscard]] constexpr std::vector<limb> word_dense(const word_mpoly& f,
                                                         std::size_t       v)
    {
      std::vector<limb> out(checked_sum(checked_size(f.degree(v)), 1), 0);
      for (std::size_t k {0}; k < f.size(); ++k) {
        out[static_cast<std::size_t>(f.exponents[(k * f.n) + v])] = f.coefficients[k]; // at most the degree
      }
      word_trim(out);
      return out;
    }

    /*!
     * \brief `x^e` modulo a polynomial modulo a prime, by repeated squaring.
     * \param[in] e The exponent. \param[in] g The polynomial's coefficients, trimmed, of degree at least 1.
     * \param[in] modulus The prime. \param[in] stop Polled at each row of each product and each step of each
     *            remainder. \return The remainder's coefficients, trimmed.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<limb> word_power_of_x(std::uint64_t                     e,
                                                              const std::vector<limb>&          g,
                                                              const ntheory::detail::modulus64& modulus,
                                                              stop_flag                         stop = nullptr)
    {
      const limb p     {modulus.value};
      const auto times = [&](const std::vector<limb>& a, const std::vector<limb>& b) {
                           std::vector<limb> out(a.size() + b.size(), 0);
                           for (std::size_t i {0}; i < a.size(); ++i) {
                             detail::throw_if_stopped(stop);
                             for (std::size_t j {0}; j < b.size(); ++j) {
                               out[i + j] = add_mod(out[i + j], modulus.mul(a[i], b[j]), p);
                             }
                           }
                           word_trim(out);
                           word_rem(out, g, modulus, stop);
                           return out;
                         };
      std::vector<limb> result {1};
      std::vector<limb> base   {times({0, 1}, result)};
      for (; e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
          result = times(result, base);
        }
        base = times(base, base);
      }
      return result;
    }

    /*!
     * \brief The monic GCD of two polynomials in `x_v` alone modulo a prime. Euclid's algorithm on the dense
     *        coefficients, but that the one of higher degree, when it has few terms, is first reduced modulo the
     *        other term by term, each `x^e` by repeated squaring: `x^3000000 − 1` and `x − 1` need no word per
     *        degree.
     * \param[in] f,g The polynomials, of positive degree in `x_v`. \param[in] v The variable. \param[in] modulus
     *            The prime. \param[in] stop Polled at each step of the powers and of Euclid's algorithm.
     * \return The GCD's coefficients, monic. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<limb> word_univariate_gcd(const word_mpoly&                 f,
                                                                  const word_mpoly&                 g,
                                                                  std::size_t                       v,
                                                                  const ntheory::detail::modulus64& modulus,
                                                                  stop_flag                         stop = nullptr)
    {
      const bool          swapped {f.degree(v) < g.degree(v)};
      const word_mpoly&   high    {swapped ? g : f};
      const word_mpoly&   low     {swapped ? f : g};
      std::vector<limb>   divisor {word_dense(low, v)};
      const std::uint64_t d       {high.degree(v)};
      // Term by term, each power costs about deg(low)² products per bit of its exponent; densely, the remainder
      // costs deg(low) products per degree of high, and needs a word per degree, which a degree past the largest
      // vector (on a 32-bit build, from 2^32 on) cannot have.
      const std::uint64_t terms   {static_cast<std::uint64_t>(high.size()) * divisor.size()};
      if (d < divisor.max_size() && terms * static_cast<std::uint64_t>(std::bit_width(d)) >= d) {
        return word_gcd(word_dense(high, v), std::move(divisor), modulus, stop);
      }
      const limb        p {modulus.value};
      std::vector<limb> remainder;
      for (std::size_t k {0}; k < high.size(); ++k) {
        const std::vector<limb> power {word_power_of_x(high.exponents[(k * high.n) + v], divisor, modulus, stop)};
        remainder.resize(std::max(remainder.size(), power.size()), 0);
        for (std::size_t i {0}; i < power.size(); ++i) {
          remainder[i] = add_mod(remainder[i], modulus.mul(high.coefficients[k], power[i]), p);
        }
      }
      word_trim(remainder);
      return word_gcd(std::move(divisor), std::move(remainder), modulus, stop);
    }

    /*!
     * \brief The image of the GCD at one more value of the last variable, from the skeleton (its monomials, known
     *        from the first value): its coefficients at `q + 1` powers of a point `β` for the other parameters, the
     *        univariate GCDs in `x_v` made monic and multiplied by `γ`, then one transposed Vandermonde system per
     *        degree in `x_v`.
     * \param[in] f,g The polynomials, the variable already put. \param[in] gamma `γ` so. \param[in] v The main variable.
     * \param[in] params The other parameters. \param[in] skeleton The monomials. \param[in,out] points The points.
     * \param[in] modulus The prime. \return The coefficients, one per skeleton term; nothing when the skeleton or the
     *         point fails.
     */
    [[nodiscard]] constexpr std::optional<std::vector<limb>> sparse_image(const word_mpoly&                 f,
                                                                          const word_mpoly&                 g,
                                                                          const word_mpoly&                 gamma,
                                                                          std::size_t                       v,
                                                                          std::span<const std::size_t>      params,
                                                                          const word_mpoly&                 skeleton,
                                                                          point_source&                     points,
                                                                          const ntheory::detail::modulus64& modulus)
    {
      const limb        p   {modulus.value};
      const std::size_t top {checked_size(skeleton.degree(v))};
      std::vector<limb> beta;
      for (std::size_t i {0}; i < params.size(); ++i) {
        beta.push_back(points.draw(p));
      }
      // Each skeleton monomial's value at β, grouped by its degree in x_v; within a group they must differ.
      std::vector<std::vector<std::size_t>> groups(top + 1);
      std::vector<std::vector<limb>>        roots(top + 1);
      for (std::size_t t {0}; t < skeleton.size(); ++t) {
        limb r {1};
        for (std::size_t i {0}; i < params.size(); ++i) {
          r = modulus.mul(r, word_power(beta[i], skeleton.exponents[(t * skeleton.n) + params[i]], modulus));
        }
        const auto        d {static_cast<std::size_t>(skeleton.exponents[(t * skeleton.n) + v])}; // at most top
        groups[d].push_back(t);
        roots[d].push_back(r);
      }
      std::size_t width {0};
      for (const std::vector<limb>& group : roots) {
        std::vector<limb> sorted {group};
        std::ranges::sort(sorted);
        if (std::ranges::adjacent_find(sorted) != sorted.end()) {
          return std::nullopt;
        }
        width = std::max(width, group.size());
      }
      word_walk                      walk_f {f, v, params, beta, modulus};
      word_walk                      walk_g {g, v, params, beta, modulus};
      word_walk                      walk_c {gamma, v, params, beta, modulus};
      std::vector<std::vector<limb>> samples(top + 1);
      const std::size_t              df     {checked_size(f.degree(v))};
      const std::size_t              dg     {checked_size(g.degree(v))};
      for (std::size_t s {0}; s <= width; ++s) {
        std::vector<limb> a     {walk_f.next(modulus)};
        std::vector<limb> b     {walk_g.next(modulus)};
        const limb        scale {walk_c.next(modulus).front()};
        word_trim(a);
        word_trim(b);
        if (a.size() != df + 1 || b.size() != dg + 1) {
          return std::nullopt; // a leading coefficient vanishes at β^s
        }
        const std::vector<limb> u {word_gcd(std::move(a), std::move(b), modulus)};
        if (u.size() != top + 1) {
          return std::nullopt;
        }
        for (std::size_t k {0}; k <= top; ++k) {
          if (u[k] != 0 && groups[k].empty()) {
            return std::nullopt; // a term the skeleton lacks
          }
          samples[k].push_back(modulus.mul(u[k], scale));
        }
      }
      std::vector<limb> out(skeleton.size());
      for (std::size_t k {0}; k <= top; ++k) {
        if (!groups[k].empty()) {
          const std::optional<std::vector<limb>> c {transposed_vandermonde(roots[k], samples[k], modulus)};
          if (!c.has_value()) {
            return std::nullopt;
          }
          for (std::size_t l {0}; l < groups[k].size(); ++l) {
            out[groups[k][l]] = (*c)[l];
          }
        }
      }
      return out;
    }

    /*!
     * \brief The GCD modulo a prime of two polynomials in `x_v` alone (\ref word_univariate_gcd), scaled so that its
     *        leading coefficient is the constant `γ`: Euclid's algorithm there gives the GCD itself.
     * \param[in] f,g The polynomials, in `x_v` alone, their degrees positive. \param[in] gamma `γ`, a constant.
     * \param[in] v The variable. \param[in] modulus The prime. \param[in] stop Polled as by \ref word_univariate_gcd.
     * \return The GCD, in lexicographic order. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr word_mpoly univariate_image(const word_mpoly&                 f,
                                                        const word_mpoly&                 g,
                                                        const word_mpoly&                 gamma,
                                                        std::size_t                       v,
                                                        const ntheory::detail::modulus64& modulus,
                                                        stop_flag                         stop)
    {
      const std::vector<limb>    u     {word_univariate_gcd(f, g, v, modulus, stop)};
      const limb                 scale {gamma.coefficients.front()};
      word_mpoly                 out   {f.n};
      std::vector<std::uint64_t> e(f.n, 0);
      for (std::size_t k {0}; k < u.size(); ++k) {
        if (u[k] != 0) {
          e[v] = k;
          out.push(e, modulus.mul(u[k], scale));
        }
      }
      return out;
    }

    /*!
     * \brief The GCD modulo a prime of two polynomials in `x_v` and the parameters, scaled so that its leading
     *        coefficient in `x_v` is `γ`, by Zippel's sparse interpolation: the last parameter put at a point, the
     *        image found recursively gives the skeleton; at as many more points as the bound on its degree in that
     *        parameter, \ref sparse_image, or, dense, the image found recursively again, its terms read in the
     *        skeleton's (Brown's dense interpolation, which a small field's colliding monomial values do not stop);
     *        then Newton's interpolation in it.
     * \param[in] f,g The polynomials, their degrees in `x_v` positive. \param[in] gamma `γ`, which divides both
     *        leading coefficients. \param[in] v The main variable. \param[in] params The parameters.
     * \param[in,out] points The points. \param[in] modulus The prime. \param[in] stop Polled at each point.
     * \param[in] dense Whether the images come recursively rather than from the skeleton's sparse system.
     * \return The image, in lexicographic order; nothing when the points or the skeleton fail.
     */
    [[nodiscard]] constexpr std::optional<word_mpoly> zippel_gcd(const word_mpoly&                 f,
                                                                 const word_mpoly&                 g,
                                                                 const word_mpoly&                 gamma,
                                                                 std::size_t                       v,
                                                                 std::span<const std::size_t>      params,
                                                                 point_source&                     points,
                                                                 const ntheory::detail::modulus64& modulus,
                                                                 stop_flag                         stop,
                                                                 bool                              dense = false)
    {
      if (params.empty()) {
        return univariate_image(f, g, gamma, v, modulus, stop);
      }
      const std::size_t                  y     {params.back()};
      const std::span<const std::size_t> rest  {params.first(params.size() - 1)};
      const std::uint64_t                bound {std::min(f.degree(y), g.degree(y)) + gamma.degree(y)};
      const std::uint64_t                df    {f.degree(v)};
      const std::uint64_t                dg    {g.degree(v)};
      std::vector<limb>                  alphas;
      std::vector<limb>                  unlucky; // the dense images' points whose GCD came out too large
      std::vector<std::vector<limb>>     values;
      word_mpoly                         skeleton {f.n};
      while (alphas.size() <= bound) {
        algebraical::detail::throw_if_stopped(stop);
        // A new point at which neither leading coefficient vanishes.
        word_mpoly fa    {f.n};
        word_mpoly ga    {f.n};
        limb       alpha {0};
        bool       found {false};
        for (int attempt {0}; attempt < point_tries && !found; ++attempt) {
          alpha = points.draw(modulus.value);
          if (std::ranges::find(alphas, alpha) == alphas.end() && std::ranges::find(unlucky, alpha) == unlucky.end()) {
            fa    = word_substitute(f, y, alpha, modulus);
            ga    = word_substitute(g, y, alpha, modulus);
            found = fa.degree(v) == df && ga.degree(v) == dg;
          }
        }
        if (!found) {
          return std::nullopt;
        }
        const word_mpoly gamma_a {word_substitute(gamma, y, alpha, modulus)};
        if (alphas.empty() || dense) {
          std::optional<word_mpoly> image {zippel_gcd(fa, ga, gamma_a, v, rest, points, modulus, stop, dense)};
          if (!image.has_value()) {
            return std::nullopt;
          }
          if (image->degree(v) == 0) {
            // Of degree 0 in x_v at one point (both leading coefficients alive there), so everywhere, the image's
            // degree never being below the GCD's: the GCD scaled to γ is γ. Coprime inputs stop here, where the
            // bound + 1 images and their interpolation made the cost quadratic in the degree.
            return gamma;
          }
          if (alphas.empty()) {
            skeleton = std::move(*image);
            values.push_back(skeleton.coefficients);
          }
          // Brown's unlucky points: an image of higher degree in x_v is put aside; one of lower degree shows the
          // points so far unlucky, and the collection starts again from it.
          else if (image->degree(v) > skeleton.degree(v)) {
            unlucky.push_back(alpha);
            continue;
          }
          else if (image->degree(v) < skeleton.degree(v)) {
            unlucky.insert(unlucky.end(), alphas.begin(), alphas.end());
            skeleton = std::move(*image);
            values.assign(1, skeleton.coefficients);
            alphas.assign(1, alpha);
            continue;
          }
          else {
            // Its terms in the skeleton's places, zero where it lacks one; a term the skeleton lacks fails the draw.
            std::vector<limb> row(skeleton.size(), 0);
            for (std::size_t k {0}; k < image->size(); ++k) {
              std::size_t t {0};
              while (t < skeleton.size() && !std::ranges::equal(skeleton.monomial(t), image->monomial(k))) {
                ++t;
              }
              if (t == skeleton.size()) {
                return std::nullopt;
              }
              row[t] = image->coefficients[k];
            }
            values.push_back(std::move(row));
          }
        }
        else {
          std::optional<std::vector<limb>> image {sparse_image(fa, ga, gamma_a, v, rest, skeleton, points, modulus)};
          if (!image.has_value()) {
            return std::nullopt;
          }
          values.push_back(std::move(*image));
        }
        alphas.push_back(alpha);
      }
      word_mpoly                 out {f.n};
      std::vector<limb>          column(alphas.size());
      std::vector<std::uint64_t> e(f.n);
      for (std::size_t t {0}; t < skeleton.size(); ++t) {
        for (std::size_t j {0}; j < alphas.size(); ++j) {
          column[j] = values[j][t];
        }
        const std::vector<limb> c {newton_interpolation(alphas, column, modulus, stop)};
        std::ranges::copy(skeleton.monomial(t), e.begin());
        for (std::size_t k {0}; k < c.size(); ++k) {
          if (c[k] != 0) {
            e[y] = k;
            out.push(e, c[k]);
          }
        }
      }
      return word_combine(out, modulus.value);
    }

    /*!
     * \brief The content over the integers in one variable: the GCD of the coefficients in it, stopping at 1.
     * \param[in] p The polynomial, nonzero. \param[in] v The variable. \param[in] strategy The GCD's methods.
     * \return The content, its leading coefficient positive.
     */
    [[nodiscard]] constexpr mpolynomial<integer> integer_content_in(const mpolynomial<integer>& p,
                                                                    std::size_t                 v,
                                                                    const gcd_strategy&         strategy)
    {
      mpolynomial<integer> out {p.variables(), {}, p.order()};
      for (const mpolynomial<integer>& c : nonzero_coefficients_in(p, v)) {
        out = integer_gcd(out, c, strategy);
        if (out.is_constant() && out.leading_coefficient() == integer {1}) {
          break;
        }
      }
      return out;
    }

    /*!
     * \brief The GCD of two integer polynomials primitive in `x_v` with leading coefficients' GCD `γ`, by primes
     *        (each below the last, from `first_prime`): modulo each, \ref zippel_gcd; the images combined by the
     *        Chinese remainder theorem while their degree in `x_v` and their monomials agree (a smaller degree starts
     *        afresh, a larger one is skipped); once the balanced value repeats or falls well below the moduli, its
     *        primitive part in `x_v` ends the search if it divides both.
     * \param[in] f,g The polynomials. \param[in] v The main variable. \param[in] gamma `γ`.
     * \param[in] strategy The methods, `first_prime` nonzero. \return The GCD, primitive; nothing past the primes.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<integer>> modular_gcd(const mpolynomial<integer>& f,
                                                                            const mpolynomial<integer>& g,
                                                                            std::size_t                 v,
                                                                            const mpolynomial<integer>& gamma,
                                                                            const gcd_strategy&         strategy)
    {
      const std::size_t        n {f.variables()};
      std::vector<std::size_t> params;
      for (std::size_t w {0}; w < n; ++w) {
        if (w != v && (f.degree(w) > 0 || g.degree(w) > 0)) {
          params.push_back(w);
        }
      }
      const auto                 df     {static_cast<std::uint64_t>(f.degree(v))};
      const auto                 dg     {static_cast<std::uint64_t>(g.degree(v))};
      point_source               points {};
      limb                       prime  {strategy.first_prime};
      std::uint64_t              degree {std::numeric_limits<std::uint64_t>::max()};
      std::vector<std::uint64_t> monomials;
      std::vector<integer>       values;
      std::vector<integer>       last;
      integer                    product {1};
      while (prime > modular_floor) {
        algebraical::detail::throw_if_stopped(strategy.stop);
        prime = word_prime_below(prime);
        const ntheory::detail::modulus64 modulus {prime};
        const word_mpoly                 fp      {word_image(f, prime)};
        const word_mpoly                 gp      {word_image(g, prime)};
        if (fp.degree(v) != df || gp.degree(v) != dg) {
          continue; // a leading coefficient vanishes modulo the prime
        }
        const std::optional<word_mpoly> image {zippel_gcd(fp, gp, word_image(gamma, prime), v, params, points, modulus,
                                                          strategy.stop)};
        if (!image.has_value()) {
          continue;
        }
        const std::uint64_t d {image->degree(v)};
        if (d == 0) {
          return mpolynomial<integer>::constant(integer {1}, n, f.order());
        }
        if (d > degree) {
          continue;                                        // the prime is unlucky
        }
        if (d < degree || image->exponents != monomials) { // the primes before were
          degree    = d;
          monomials = image->exponents;
          values.assign(image->size(), integer {});
          last.clear();
          product = integer {1};
        }
        const limb inverse {word_inverse(ntheory::detail::residue(product, prime), prime)};
        for (std::size_t t {0}; t < values.size(); ++t) {
          garner_step(values[t], product, inverse, image->coefficients[t], modulus);
        }
        product *= integer {prime};
        std::vector<integer> balanced {values};
        std::size_t          bits     {0};
        for (integer& c : balanced) {
          balance(c, product);
          bits = std::max(bits, c.bit_length());
        }
        if (balanced == last || bits + modular_gcd_margin < product.bit_length()) {
          std::vector<monomial_term<integer>> terms;
          for (std::size_t t {0}; t < balanced.size(); ++t) {
            terms.push_back({.exponents   = std::vector<std::uint64_t>(image->monomial(t).begin(), image->monomial(t).end()),
                             .coefficient = balanced[t]});
          }
          const mpolynomial<integer> scaled {mpolynomial<integer>::from_terms(n, terms, {}, f.order())};
          const mpolynomial<integer> h      {exact_quotient(scaled, integer_content_in(scaled, v, strategy), strategy.stop)};
          if (divides(f, h, strategy.stop) && divides(g, h, strategy.stop)) {
            return gcd_normal(h);
          }
        }
        last = std::move(balanced);
      }
      return std::nullopt;
    }

    /*!
     * \brief The GCD of a monomial and a polynomial: the GCD of the integer contents times each variable to its
     *        least exponent in both. \param[in] a,b The polynomials, nonzero, one of them a monomial.
     * \return The GCD, its coefficient positive.
     */
    [[nodiscard]] constexpr mpolynomial<integer> monomial_gcd(const mpolynomial<integer>& a,
                                                              const mpolynomial<integer>& b)
    {
      std::vector<std::uint64_t> e(a.exponents(0).begin(), a.exponents(0).end());
      for (const mpolynomial<integer>* p : {&a, &b}) {
        for (std::size_t k {0}; k < p->term_count(); ++k) {
          for (std::size_t v {0}; v < e.size(); ++v) {
            e[v] = std::min(e[v], p->exponents(k)[v]);
          }
        }
      }
      return mpolynomial<integer>::from_terms(a.variables(),
                                              {{.exponents = std::move(e), .coefficient = gcd(content(a), content(b))}},
                                              {}, a.order());
    }

    /*!
     * \brief The GCD of two integer polynomials by the modular method: the contents in the first variable `x_v` that
     *        occurs taken out (their GCD a factor of the answer), `γ` the GCD of the leading coefficients in `x_v`,
     *        then \ref modular_gcd.
     * \param[in] a,b The polynomials, nonzero, neither a monomial. \param[in] strategy The methods.
     * \return The GCD, its leading coefficient positive; nothing past the primes.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<integer>> modular_path(const mpolynomial<integer>& a,
                                                                             const mpolynomial<integer>& b,
                                                                             const gcd_strategy&         strategy)
    {
      const std::size_t          v  {main_variable(a, b)};
      const mpolynomial<integer> ca {integer_content_in(a, v, strategy)};
      const mpolynomial<integer> cb {integer_content_in(b, v, strategy)};
      mpolynomial<integer>       c  {integer_gcd(ca, cb, strategy)};
      const mpolynomial<integer> f  {exact_quotient(a, ca, strategy.stop)};
      const mpolynomial<integer> g  {exact_quotient(b, cb, strategy.stop)};
      if (f.degree(v) == 0 || g.degree(v) == 0) {
        return c; // the primitive part free of x_v is ±1
      }
      const mpolynomial<integer>                gamma {integer_gcd(nonzero_coefficients_in(f, v).back(), nonzero_coefficients_in(g, v).back(),
                                                                   strategy)};
      const std::optional<mpolynomial<integer>> h     {modular_gcd(f, g, v, gamma, strategy)};
      if (!h.has_value()) {
        return std::nullopt;
      }
      return gcd_normal(c * *h);
    }

    /*!
     * \brief The GCD over the integers: of a monomial directly; otherwise by the modular method (\ref modular_path),
     *        then the heuristic GCD, then the subresultant remainder sequence, as `strategy` allows.
     * \param[in] a,b The polynomials. \param[in] strategy The methods.
     * \return The GCD, its leading coefficient positive; zero for two zeros.
     */
    [[nodiscard]] constexpr mpolynomial<integer> integer_gcd(const mpolynomial<integer>& a,
                                                             const mpolynomial<integer>& b,
                                                             const gcd_strategy&         strategy)
    {
      if (!a.is_zero() && !b.is_zero()) {
        if (a.term_count() == 1 || b.term_count() == 1) {
          return monomial_gcd(a, b);
        }
        if (strategy.first_prime != 0) {
          std::optional<mpolynomial<integer>> found {modular_path(a, b, strategy)};
          if (found.has_value()) {
            return std::move(*found);
          }
        }
        std::optional<mpolynomial<integer>> found {heuristic_gcd(a, b, strategy)};
        if (found.has_value()) {
          return std::move(*found);
        }
      }
      return prs_gcd(a, b, strategy.stop);
    }

    /*!
     * \brief The monomial content of a polynomial: each variable's least exponent over its terms.
     * \param[in] p The polynomial, nonzero. \return The exponents.
     */
    template <class R>
    [[nodiscard]] constexpr std::vector<std::uint64_t> monomial_content(const mpolynomial<R>& p)
    {
      std::vector<std::uint64_t> out(p.exponents(0).begin(), p.exponents(0).end());
      for (std::size_t k {1}; k < p.term_count(); ++k) {
        for (std::size_t v {0}; v < out.size(); ++v) {
          out[v] = std::min(out[v], p.exponents(k)[v]);
        }
      }
      return out;
    }

    /*!
     * \brief A polynomial divided by a monomial that divides it. \param[in] p The polynomial, nonzero.
     * \param[in] m The monomial's exponents, each at most the least of `p`'s. \return The quotient.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> without_monomial(const mpolynomial<R>&             p,
                                                            const std::vector<std::uint64_t>& m)
    {
      std::vector<monomial_term<R>> terms;
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        std::vector<std::uint64_t> e(p.exponents(k).begin(), p.exponents(k).end());
        for (std::size_t v {0}; v < e.size(); ++v) {
          e[v] -= m[v];
        }
        terms.push_back({.exponents = std::move(e), .coefficient = p.coefficient(k)});
      }
      return mpolynomial<R>::from_terms(p.variables(), terms, p.context(), p.order());
    }

    //! \brief The draws in a row that \ref dense_image may lose (a value met before, a leading coefficient that
    //!        vanishes) before it gives up: the field is too small.
    inline constexpr std::size_t dense_misses {64};

    /*!
     * \brief The GCD over a field of two polynomials in `x_v` and the parameters, scaled so that its leading coefficient
     *        in `x_v` is `γ`, by Brown's dense interpolation: the last parameter `y` put at drawn points, the image there
     *        found recursively (in `x_v` alone, Euclid's algorithm), Newton's interpolation in `y` through as many
     *        points as the bound on its degree in `y`. Brown's unlucky points, an image of higher degree in `x_v`, are
     *        put aside; one of lower degree shows the points so far unlucky, and the collection starts again from it.
     *        It needs a field with many more elements than the degrees, which an extension of a small prime field
     *        gives (\ref extension_gcd).
     * \param[in] f,g The polynomials, their degrees in `x_v` positive. \param[in] gamma `γ`, which divides both
     *        leading coefficients. \param[in] v The main variable. \param[in] params The parameters.
     * \param[in,out] draw Gives a point of the field at each call. \param[in] stop Polled at each point.
     * \return The image; nothing after \ref dense_misses lost draws in a row.
     */
    template <class R, class Draw>
    [[nodiscard]] constexpr std::optional<mpolynomial<R>> dense_image(const mpolynomial<R>&        f,
                                                                      const mpolynomial<R>&        g,
                                                                      const mpolynomial<R>&        gamma,
                                                                      std::size_t                  v,
                                                                      std::span<const std::size_t> params,
                                                                      Draw&                        draw,
                                                                      stop_flag                    stop)
    {
      const std::size_t n {f.variables()};
      if (params.empty()) {
        // Euclid's algorithm in x_v alone; each pseudo-remainder is a unit times the remainder over a field.
        mpolynomial<R> a {f};
        mpolynomial<R> b {g};
        while (!b.is_zero() && b.degree(v) > 0) {
          mpolynomial<R> r {pseudo_remainder(a, b, v, stop)};
          a = std::move(b);
          b = std::move(r);
        }
        if (!b.is_zero()) {
          return gamma; // a nonzero constant remainder: coprime
        }
        return gcd_normal(a) * gamma;
      }
      const std::size_t                  y     {params.back()};
      const std::span<const std::size_t> rest  {params.first(params.size() - 1)};
      const std::uint64_t                bound {static_cast<std::uint64_t>(std::min(f.degree(y), g.degree(y)) + gamma.degree(y))};
      const mpolynomial<R>               one   {mpolynomial<R>::constant(f.one(), n, f.order())};
      const mpolynomial<R>               x_y   {mpolynomial<R>::variable(y, n, f.context(), f.order())};
      std::vector<R>                     alphas;
      std::vector<R>                     unlucky;
      mpolynomial<R>                     h      {n, f.context(), f.order()};
      mpolynomial<R>                     q      {one}; // Π (y − α_i)
      std::size_t                        misses {0};
      while (alphas.size() <= bound) {
        algebraical::detail::throw_if_stopped(stop);
        const R alpha {draw()};
        if (std::ranges::find(alphas, alpha) != alphas.end() || std::ranges::find(unlucky, alpha) != unlucky.end()) {
          ++misses;
        }
        else {
          const mpolynomial<R> fa {f.substitute(y, alpha)};
          const mpolynomial<R> ga {g.substitute(y, alpha)};
          if (fa.degree(v) != f.degree(v) || ga.degree(v) != g.degree(v)) {
            ++misses;
            unlucky.push_back(alpha);
          }
          else {
            misses = 0;
            std::optional<mpolynomial<R>> image {dense_image(fa, ga, gamma.substitute(y, alpha), v, rest, draw, stop)};
            if (!image.has_value()) {
              return std::nullopt;
            }
            const mpolynomial<R>& found {*image};
            if (found.degree(v) == 0) {
              return gamma; // of degree 0 in x_v at one point, so everywhere (see zippel_gcd): the GCD scaled is γ
            }
            if (alphas.empty() || found.degree(v) <= h.degree(v)) {
              if (found.degree(v) < h.degree(v)) {
                // The points so far unlucky: start again from this one.
                unlucky.insert(unlucky.end(), alphas.begin(), alphas.end());
                alphas.clear();
                h = mpolynomial<R> {n, f.context(), f.order()};
                q = one;
              }
              // Newton: h + (image − h(α)) · q / q(α), so that h(α_i) is the image at every point so far.
              R at {f.one()};
              for (const R& beta : alphas) {
                at *= alpha - beta;
              }
              h += (found - h.substitute(y, alpha)) * mpolynomial<R>::constant(f.one() / at, n, f.order()) * q;
              q *= x_y - mpolynomial<R>::constant(alpha, n, f.order());
              alphas.push_back(alpha);
            }
            else {
              unlucky.push_back(alpha); // an image of higher degree
            }
          }
        }
        if (misses > dense_misses) {
          return std::nullopt;
        }
      }
      return h;
    }

    //! \brief The points drawn by \ref extension_gcd, those listed first (a test's), then random elements of the field.
    struct fq_points
    {
      fq_field           field;  //!< The field.
      splitmix64         random; //!< The random source.
      std::vector<fq>    listed; //!< The points given, drawn first.
      std::size_t        next;   //!< The next listed point.

      //! \brief The next point. \return It.
      [[nodiscard]] constexpr fq operator()()
      {
        if (next < listed.size()) {
          ++next;
          return listed[next - 1];
        }
        std::vector<integer> c;
        for (std::size_t i {0}; i < field.degree(); ++i) {
          c.emplace_back(random.below(field.arithmetic().value));
        }
        return fq::from_coefficients(c, field);
      }
    };

    //! \brief The order of the extension of a small prime field in which \ref extension_gcd draws its points.
    inline constexpr std::size_t extension_bits {16};

    //! \brief A polynomial over a prime field as one over an extension. \param[in] f The polynomial.
    //! \param[in] field The extension. \return It.
    [[nodiscard]] constexpr mpolynomial<fq> lifted(const mpolynomial<zmod>& f,
                                                   const fq_field&          field)
    {
      std::vector<monomial_term<fq>> terms;
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        terms.push_back({.exponents   = std::vector<std::uint64_t>(f.exponents(k).begin(), f.exponents(k).end()),
                         .coefficient = fq {f.coefficient(k).value(), field}});
      }
      return mpolynomial<fq>::from_terms(f.variables(), terms, field, f.order());
    }

    //! \brief A polynomial over an extension of a prime field as one over the prime field, if there is one and its
    //!        coefficients lie there. \param[in] f The polynomial, or nothing. \param[in] p The prime.
    //! \return It, or nothing.
    [[nodiscard]] constexpr std::optional<mpolynomial<zmod>> lowered(const std::optional<mpolynomial<fq>>& f,
                                                                     const integer&                        p)
    {
      if (!f.has_value()) {
        return std::nullopt;
      }
      std::vector<monomial_term<zmod>> terms;
      for (std::size_t k {0}; k < f->term_count(); ++k) {
        const std::span<const limb> c {f->coefficient(k).coefficients()};
        if (!std::ranges::all_of(c.subspan(1), [](limb d) { return d == 0; })) {
          return std::nullopt;
        }
        terms.push_back({.exponents   = std::vector<std::uint64_t>(f->exponents(k).begin(), f->exponents(k).end()),
                         .coefficient = zmod {integer {c[0]}, p}});
      }
      return mpolynomial<zmod>::from_terms(f->variables(), terms, p, f->order());
    }

    /*!
     * \brief The GCD over a small prime field `GF(p)` by \ref dense_image over `GF(p^k)`, `p^k` the first power past
     *        `2^16`: the GCD of polynomials over `GF(p)`, monic, is the same over every extension, so that the
     *        image read back has its coefficients in `GF(p)` (when it does not, a point was unlucky).
     * \param[in] f,g The polynomials, their degrees in `x_v` positive. \param[in] gamma `γ`, which divides both
     *        leading coefficients. \param[in] v The main variable. \param[in] params The parameters.
     * \param[in] seed The points' seed. \param[in] stop Polled at each point.
     * \return The image, over `GF(p)`; nothing when the points failed.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<zmod>> extension_gcd(const mpolynomial<zmod>&     f,
                                                                           const mpolynomial<zmod>&     g,
                                                                           const mpolynomial<zmod>&     gamma,
                                                                           std::size_t                  v,
                                                                           std::span<const std::size_t> params,
                                                                           std::uint64_t                seed,
                                                                           stop_flag                    stop)
    {
      const integer& p {f.context()};
      std::size_t    k {1};
      while (pow(p, k).bit_length() <= extension_bits) {
        ++k;
      }
      fq_points draw {.field = fq_field {p, k}, .random = splitmix64 {seed}, .listed = {}, .next = 0};
      return lowered(dense_image(lifted(f, draw.field), lifted(g, draw.field), lifted(gamma, draw.field), v, params, draw, stop),
                     p);
    }

    //! \brief The bound of the primes for which \ref prime_field_gcd runs: below `2^62` (the word arithmetic's). A
    //!        small field runs short of points, which Zippel's method finds out (the abscissas and the monomials'
    //!        values must be distinct, the answer must divide), and the subresultant remainder sequence takes over.
    //! \param[in] p The modulus. \return Whether it is in range; its primality is checked apart.
    [[nodiscard]] constexpr bool word_field(const integer& p)
    {
      return p < integer {word_prime_start};
    }

    //! \brief A polynomial over a word prime field as a word polynomial. \param[in] f The polynomial.
    //! \param[in] p The prime, its modulus. \return The image, in `f`'s order.
    [[nodiscard]] constexpr word_mpoly word_image(const mpolynomial<zmod>& f,
                                                  limb                     p)
    {
      word_mpoly out {f.variables()};
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        out.push(f.exponents(k), word_residue(f.coefficient(k).value(), p));
      }
      return out;
    }

    //! \brief A word polynomial as one over the prime field. \param[in] f The polynomial. \param[in] modulus The
    //! prime. \param[in] order The monomial order. \return It.
    [[nodiscard]] constexpr mpolynomial<zmod> field_polynomial(const word_mpoly&     f,
                                                               const integer&        modulus,
                                                               const monomial_order& order)
    {
      std::vector<monomial_term<zmod>> terms;
      for (std::size_t k {0}; k < f.size(); ++k) {
        terms.push_back({.exponents   = std::vector<std::uint64_t>(f.monomial(k).begin(), f.monomial(k).end()),
                         .coefficient = zmod {integer {f.coefficients[k]}, modulus}});
      }
      return mpolynomial<zmod>::from_terms(f.n, terms, modulus, order);
    }

    [[nodiscard]] constexpr mpolynomial<zmod> prime_field_gcd(const mpolynomial<zmod>& a,
                                                              const mpolynomial<zmod>& b,
                                                              int                      tries,
                                                              stop_flag                stop);

    /*!
     * \brief The content in one variable over a word prime field, by \ref prime_field_gcd, stopping at 1.
     * \param[in] p The polynomial, nonzero. \param[in] v The variable. \param[in] tries,stop As for
     *            \ref prime_field_gcd. \return The content, monic.
     */
    [[nodiscard]] constexpr mpolynomial<zmod> field_content_in(const mpolynomial<zmod>& p,
                                                               std::size_t              v,
                                                               int                      tries,
                                                               stop_flag                stop)
    {
      const std::vector<mpolynomial<zmod>> c   {nonzero_coefficients_in(p, v)};
      mpolynomial<zmod>                    out {gcd_normal(c.front())};
      for (std::size_t k {1}; k < c.size() && !out.is_constant(); ++k) {
        out = prime_field_gcd(out, c[k], tries, stop);
      }
      return out;
    }

    /*!
     * \brief The GCD over a prime field of word size by Zippel's method, as over the integers with one prime: the
     *        contents in the first variable `x_v` that occurs taken out (their GCD a factor of the answer), `γ` the
     *        GCD of the leading coefficients in `x_v`, then \ref zippel_gcd; its primitive part in `x_v` is the GCD
     *        when it divides both, the points being drawn again otherwise, up to `tries` times sparse and as many
     *        dense, before the subresultant remainder sequence. An image of degree 0 in `x_v` proves the primitive parts coprime: no evaluation
     *        lowers the degree of a GCD whose leading coefficients stay nonzero.
     * \param[in] a,b The polynomials, nonzero, their modulus a prime for which \ref word_field holds.
     * \param[in] tries The number of draws. \param[in] stop Polled at each point and remainder step.
     * \return The GCD, monic.
     */
    [[nodiscard]] constexpr mpolynomial<zmod> prime_field_gcd(const mpolynomial<zmod>& a,
                                                              const mpolynomial<zmod>& b,
                                                              int                      tries,
                                                              stop_flag                stop)
    {
      const std::size_t v {main_variable(a, b)};
      if (v == a.variables()) {
        return constant_gcd(a, b);
      }
      const mpolynomial<zmod> ca {field_content_in(a, v, tries, stop)};
      const mpolynomial<zmod> cb {field_content_in(b, v, tries, stop)};
      mpolynomial<zmod>       c  {prime_field_gcd(ca, cb, tries, stop)};
      const mpolynomial<zmod> f  {exact_quotient(a, ca, stop)};
      const mpolynomial<zmod> g  {exact_quotient(b, cb, stop)};
      if (f.degree(v) == 0 || g.degree(v) == 0) {
        return c; // the primitive part free of x_v is a unit
      }
      const mpolynomial<zmod>  gamma {prime_field_gcd(nonzero_coefficients_in(f, v).back(), nonzero_coefficients_in(g, v).back(),
                                                      tries, stop)};
      std::vector<std::size_t> params;
      for (std::size_t w {0}; w < a.variables(); ++w) {
        if (w != v && (f.degree(w) > 0 || g.degree(w) > 0)) {
          params.push_back(w);
        }
      }
      const integer&                   p       {a.context()};
      const limb                       prime   {p.to<limb>()};
      const ntheory::detail::modulus64 modulus {prime};
      const word_mpoly                 fp      {word_image(f, prime)};
      const word_mpoly                 gp      {word_image(g, prime)};
      const word_mpoly                 lead    {word_image(gamma, prime)};
      point_source                     points  {};
      if (params.empty()) {
        // In x_v alone, Euclid's algorithm modulo p gives the GCD itself: no trial division (whose quotient, for
        // x^3000000 − 1 by x − 1, holds three million terms).
        return gcd_normal(c * field_polynomial(univariate_image(fp, gp, lead, v, modulus, stop), p, a.order()));
      }
      // An image's primitive part in x_v, when it divides both; an image of degree 0, the primitive parts coprime.
      const auto accepted = [&](const mpolynomial<zmod>& scaled) -> std::optional<mpolynomial<zmod>> {
                              if (scaled.degree(v) == 0) {
                                return c;
                              }
                              const mpolynomial<zmod>                       h    {exact_quotient(scaled, field_content_in(scaled, v, tries, stop), stop)};
                              const std::array<const mpolynomial<zmod>*, 2> both {&f, &g};
                              if (std::ranges::all_of(both, [&h, stop](const mpolynomial<zmod>* q) { return divide_if_exact(*q, h, stop).has_value(); })) {
                                return gcd_normal(c * h);
                              }
                              return std::nullopt;
                            };
      // Sparse first, then dense: a small field's monomial values collide, its abscissas do not; then over an
      // extension, for a small field runs short of points.
      for (int attempt {0}; attempt < 3 * tries; ++attempt) {
        std::optional<mpolynomial<zmod>> image {};
        if (attempt < 2 * tries) {
          const std::optional<word_mpoly> word {zippel_gcd(fp, gp, lead, v, params, points, modulus, stop, attempt >= tries)};
          if (word.has_value()) {
            image = field_polynomial(*word, p, a.order());
          }
        }
        else {
          image = extension_gcd(f, g, gamma, v, params, static_cast<std::uint64_t>(attempt), stop);
        }
        if (image.has_value()) {
          std::optional<mpolynomial<zmod>> found {accepted(*image)};
          if (found.has_value()) {
            return std::move(*found);
          }
        }
      }
      return gcd_normal(c * prs_gcd(f, g, stop));
    }
  } // namespace detail

  /*!
   * \brief The greatest common divisor of two polynomials in several variables over the integers or a field (the
   *        rationals, a prime field): over the integers with a positive leading coefficient, its content the GCD of
   *        the contents; over a field monic; zero for two zeros. The monomial contents (each variable's least
   *        exponent) come out first, so that the cost follows the spread of the exponents and not their size. Then,
   *        over the integers Zippel's sparse modular method,
   *        then the heuristic GCD, then the subresultant remainder sequence; over the rationals that of the integer
   *        multiples; over a prime field below `2^62` Zippel's method with that prime (\ref
   *        detail::prime_field_gcd), otherwise the subresultant remainder sequence.
   * \param[in] a,b The polynomials, of the same ring, variables and order.
   * \param[in] stop A flag that stops the computation, polled at each prime, evaluation point and remainder step;
   *            none by default.
   * \return The GCD.
   * \throws std::domain_error when they differ, or over `Z/nZ` when `n` is neither prime nor 1 (a composite modulus
   *         once gave a GCD that was no common divisor: 1 for 2 and 4 modulo 6).
   * \throws std::length_error when the dense form of a polynomial in one variable that the method needs passes the
   *         largest vector (from 2^32 on, on a 32-bit build).
   * \throws algebraical::stopped when `stop` is set.
   */
  template <class R>
  requires std::same_as<R, integer> || field<R>
  [[nodiscard]] constexpr mpolynomial<R> gcd(const mpolynomial<R>& a,
                                             const mpolynomial<R>& b,
                                             stop_flag             stop = nullptr)
  {
    static_cast<void>(a + b); // the same ring, variables and order
    if (!a.is_zero() && !b.is_zero()) {
      // The monomial contents first, so that the degrees left are those of the terms' spread: gcd(x^(10^9), x) is x
      // at once, where the methods below would pay for each power.
      const std::vector<std::uint64_t> ma       {detail::monomial_content(a)};
      const std::vector<std::uint64_t> mb       {detail::monomial_content(b)};
      std::vector<std::uint64_t>       common   (ma.size(), 0);
      bool                             factored {false};
      for (std::size_t v {0}; v < ma.size(); ++v) {
        common[v] = std::min(ma[v], mb[v]);
        factored  = factored || ma[v] != 0 || mb[v] != 0;
      }
      if (factored) {
        const mpolynomial<R> monomial {mpolynomial<R>::from_terms(a.variables(),
                                                                  {{.exponents = std::move(common), .coefficient = a.one()}},
                                                                  a.context(), a.order())};
        return gcd(detail::without_monomial(a, ma), detail::without_monomial(b, mb), stop) * monomial;
      }
    }
    if constexpr (std::same_as<R, integer>) {
      detail::gcd_strategy strategy {detail::default_gcd_strategy};
      strategy.stop = stop;
      return detail::integer_gcd(a, b, strategy);
    }
    else if constexpr (std::same_as<R, rational>) {
      // Over Q: the GCD of the integer multiples, made monic.
      const auto integral = [](const mpolynomial<rational>& p) {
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
                            };
      const mpolynomial<integer>           g {gcd(integral(a), integral(b), stop)};
      std::vector<monomial_term<rational>> terms;
      for (std::size_t k {0}; k < g.term_count(); ++k) {
        terms.push_back({.exponents   = std::vector<std::uint64_t>(g.exponents(k).begin(), g.exponents(k).end()),
                         .coefficient = rational {g.coefficient(k)}});
      }
      mpolynomial<rational> out {mpolynomial<rational>::from_terms(a.variables(), terms, {}, a.order())};
      if (out.is_zero()) {
        return out;
      }
      return detail::gcd_normal(out);
    }
    else {
      if constexpr (std::same_as<R, zmod>) {
        const integer& n {a.context()};
        if (n != integer {1} && !ntheory::is_prime(n)) {
          throw std::domain_error {"mpolynomial: the GCD needs a prime modulus"};
        }
        if (!a.is_zero() && !b.is_zero() && detail::word_field(n)) { // nonzero: n is prime, every polynomial zero mod 1
          return detail::prime_field_gcd(a, b, detail::field_gcd_tries, stop);
        }
      }
      return detail::prs_gcd(a, b, stop);
    }
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP
