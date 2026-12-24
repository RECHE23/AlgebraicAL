/*!
 * \file algebraical/poly/multivariate_gcd.hpp
 * \brief The GCD of two \ref algebraical::mpolynomial "polynomials in several variables" over the integers, the
 *        rationals or a prime field, and the content and primitive part over the integers.
 *
 *        Its one key idea: over the integers, the heuristic GCD of Char, Geddes and Gonnet (SymPy's default) maps
 *        the problem to integers, a variable at a time evaluated at a large integer `ξ`, and reads the GCD back from
 *        the integer GCD's balanced digits in base `ξ`; a candidate is kept only when it divides both polynomials
 *        exactly, so the answer is never wrong, only sometimes not found. Then, as over the fields, the primitive
 *        polynomial remainder sequence in one variable, the others in the coefficients, whose contents are GCDs in
 *        fewer variables.
 */
#ifndef ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP
#define ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "../field/ring.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "multivariate.hpp"

namespace algebraical {

  /*!
   * \brief The content of a polynomial over the integers: the GCD of its coefficients, positive (0 for zero).
   * \param[in] p The polynomial. \return The content.
   */
  [[nodiscard]] constexpr integer content(const mpolynomial<integer>& p)
  {
    integer out {};
    for (std::size_t k {0}; k < p.term_count(); ++k) {
      out = gcd(out, p.coefficient(k));
    }
    return out;
  }

  namespace detail {

    /*!
     * \brief The quotient of a division known to be exact. \param[in] a The dividend. \param[in] b A divisor of it.
     * \return `a / b`.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> exact_quotient(const mpolynomial<R>& a,
                                                          const mpolynomial<R>& b)
    {
      return divide_if_exact(a, b).value_or(mpolynomial<R> {a.variables(), a.context(), a.order()});
    }
  } // namespace detail

  /*!
   * \brief The primitive part of a polynomial over the integers: divided by its content, its leading coefficient
   *        positive (zero for zero).
   * \param[in] p The polynomial. \return The primitive part.
   */
  [[nodiscard]] constexpr mpolynomial<integer> primitive_part(const mpolynomial<integer>& p)
  {
    if (p.is_zero()) {
      return p;
    }
    integer c {content(p)};
    if (p.leading_coefficient().is_negative()) {
      c = -c;
    }
    return detail::exact_quotient(p, mpolynomial<integer>::constant(c, p.variables(), p.order()));
  }

  namespace detail {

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
                                                   const mpolynomial<R>& b);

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
     * \param[in] p The polynomial, nonzero. \param[in] v The variable. \return The content, normalised.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> content_in(const mpolynomial<R>& p,
                                                      std::size_t           v)
    {
      mpolynomial<R> out {p.variables(), p.context(), p.order()};
      for (const mpolynomial<R>& c : p.coefficients_in(v)) {
        if (!c.is_zero()) {
          out = prs_gcd(out, c);
        }
      }
      return out;
    }

    /*!
     * \brief The pseudo-remainder in one variable: `b`'s leading coefficient in it times the remainder, as often as
     *        the degrees ask, so that no division is needed (a factor free of the variable, which the primitive part
     *        removes).
     * \param[in] a The dividend. \param[in] b The divisor, of positive degree in `v`. \param[in] v The variable.
     * \return A remainder of degree in `v` below `b`'s.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> pseudo_remainder(const mpolynomial<R>& a,
                                                            const mpolynomial<R>& b,
                                                            std::size_t           v)
    {
      const std::int64_t   top  {b.degree(v)};
      const mpolynomial<R> lead {b.coefficients_in(v).back()};
      mpolynomial<R>       r    {a};
      while (!r.is_zero() && r.degree(v) >= top) {
        const std::int64_t   shift {r.degree(v) - top};
        const mpolynomial<R> head  {r.coefficients_in(v).back()};
        r = (lead * r) - (head * variable_power(r, v, static_cast<std::uint64_t>(shift)) * b);
      }
      return r;
    }

    /*!
     * \brief The GCD by the primitive remainder sequence in the first variable that occurs, the contents in it by
     *        GCDs in the others: over the integers or a field (an integral domain whose constants' GCD is known).
     * \param[in] a,b The polynomials. \return Their GCD, normalised (\ref gcd_normal); zero for two zeros.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> prs_gcd(const mpolynomial<R>& a,
                                                   const mpolynomial<R>& b)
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
      const mpolynomial<R> ca {content_in(a, v)};
      const mpolynomial<R> cb {content_in(b, v)};
      const mpolynomial<R> c  {prs_gcd(ca, cb)};
      mpolynomial<R>       x  {exact_quotient(a, ca)};
      mpolynomial<R>       y  {exact_quotient(b, cb)};
      if (x.degree(v) < y.degree(v)) {
        std::swap(x, y);
      }
      while (y.degree(v) > 0) {
        const mpolynomial<R> r {pseudo_remainder(x, y, v)};
        x = std::move(y);
        if (r.is_zero()) {
          return gcd_normal(c * x);
        }
        y = exact_quotient(r, content_in(r, v));
      }
      return gcd_normal(c); // y is free of v and primitive in it: a constant of the ring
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

    [[nodiscard]] constexpr mpolynomial<integer> integer_gcd(const mpolynomial<integer>& a,
                                                             const mpolynomial<integer>& b,
                                                             int                         tries);

    /*!
     * \brief The heuristic GCD of Char, Geddes and Gonnet over the integers: the last variable that occurs evaluated
     *        at `ξ`, the GCD of the values (in one variable fewer), read back by \ref interpolate, its primitive part
     *        kept when it divides both polynomials; at `tries` points `ξ`, each larger, as SymPy chooses them.
     * \param[in] a,b The polynomials, nonzero. \param[in] tries The number of points.
     * \return Their GCD, or nothing when no point succeeded.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<integer>> heuristic_gcd(const mpolynomial<integer>& a,
                                                                              const mpolynomial<integer>& b,
                                                                              int                         tries)
    {
      std::size_t v {a.variables()};
      for (std::size_t w {a.variables()}; w > 0; --w) {
        if (a.degree(w - 1) > 0 || b.degree(w - 1) > 0) {
          v = w - 1;
          break;
        }
      }
      const integer common {gcd(content(a), content(b))};
      if (v == a.variables()) {
        return mpolynomial<integer>::constant(common, a.variables(), a.order());
      }
      const mpolynomial<integer> f     {primitive_part(a)};
      const mpolynomial<integer> g     {primitive_part(b)};
      const integer              fn    {max_norm(f)};
      const integer              gn    {max_norm(g)};
      const integer              bound {(std::min(fn, gn) << 1U) + integer {29}};
      // Twice a Cauchy bound on the roots of one of them, so that ξ is not a root of both.
      const integer least              {(std::min(fn / abs(f.leading_coefficient()), gn / abs(g.leading_coefficient())) << 1U) +
                                        integer {2}};
      integer       xi                 {std::max(std::min(bound, integer {99} *isqrt(bound)), least)};
      for (int attempt {0}; attempt < tries; ++attempt) {
        const mpolynomial<integer> fx {f.substitute(v, xi)};
        const mpolynomial<integer> gx {g.substitute(v, xi)};
        if (!fx.is_zero() && !gx.is_zero()) {
          const mpolynomial<integer> h {primitive_part(interpolate(integer_gcd(fx, gx, tries), xi, v))};
          if (divide_if_exact(f, h).has_value() && divide_if_exact(g, h).has_value()) {
            return h * common;
          }
        }
        xi = (xi * integer {73794} *isqrt(isqrt(xi))) / integer {27011};
      }
      return std::nullopt;
    }

    /*!
     * \brief The GCD over the integers: the heuristic GCD at up to `tries` points, then the primitive remainder
     *        sequence.
     * \param[in] a,b The polynomials. \param[in] tries The heuristic's number of points.
     * \return The GCD, its leading coefficient positive; zero for two zeros.
     */
    [[nodiscard]] constexpr mpolynomial<integer> integer_gcd(const mpolynomial<integer>& a,
                                                             const mpolynomial<integer>& b,
                                                             int                         tries)
    {
      if (!a.is_zero() && !b.is_zero()) {
        std::optional<mpolynomial<integer>> found {heuristic_gcd(a, b, tries)};
        if (found.has_value()) {
          return std::move(*found);
        }
      }
      return prs_gcd(a, b);
    }
  } // namespace detail

  /*!
   * \brief The greatest common divisor of two polynomials in several variables over the integers or a field (the
   *        rationals, a prime field): over the integers with a positive leading coefficient, its content the GCD of
   *        the contents; over a field monic; zero for two zeros. Over the integers the heuristic GCD first, then the
   *        primitive remainder sequence; over the rationals that of the integer multiples; over a prime field the
   *        primitive remainder sequence.
   * \param[in] a,b The polynomials, of the same ring, variables and order. \return The GCD.
   * \throws std::domain_error when they differ, or over `Z/nZ` when the modulus meets a zero divisor.
   */
  template <class R>
  requires std::same_as<R, integer> || field<R>
  [[nodiscard]] constexpr mpolynomial<R> gcd(const mpolynomial<R>& a,
                                             const mpolynomial<R>& b)
  {
    static_cast<void>(a + b); // the same ring, variables and order
    if constexpr (std::same_as<R, integer>) {
      return detail::integer_gcd(a, b, detail::heuristic_tries);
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
      const mpolynomial<integer>           g {gcd(integral(a), integral(b))};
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
      return detail::prs_gcd(a, b);
    }
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_MULTIVARIATE_GCD_HPP
