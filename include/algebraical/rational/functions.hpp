/*!
 * \file algebraical/rational/functions.hpp
 * \brief The functions of rationals: absolute value, powers, the roundings to an integer, continued fractions and
 *        their convergents, the best approximation under a bound on the denominator, and the simplest rational of
 *        an interval.
 */
#ifndef ALGEBRAICAL_RATIONAL_FUNCTIONS_HPP
#define ALGEBRAICAL_RATIONAL_FUNCTIONS_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "value.hpp"

namespace algebraical {

  //! \brief The absolute value. \param[in] x The value. \return `|x|`.
  [[nodiscard]] constexpr rational abs(const rational& x)
  {
    if (x.sign() < 0) {
      return -x;
    }
    return x;
  }

  /*!
   * \brief `base^exponent`; a negative exponent raises the reciprocal, and `0^0` is 1.
   * \param[in] base     The base.
   * \param[in] exponent The exponent.
   * \return The power, canonical without reduction (powers of coprime terms are coprime).
   * \throws algebraical::division_by_zero when `base` is zero and `exponent` negative.
   * \throws std::length_error when a term of the power is too large to hold.
   */
  [[nodiscard]] constexpr rational pow(const rational& base,
                                       std::int64_t    exponent)
  {
    rational x {base};
    if (exponent < 0) {
      x = reciprocal(base);
    }
    const std::uint64_t n {exponent < 0 ? 0U - static_cast<std::uint64_t>(exponent) : static_cast<std::uint64_t>(exponent)};
    // The reciprocal's denominator is positive, so the terms' powers are canonical as they stand.
    return rational {rational::canonical_tag {}, pow(x.numerator(), n), pow(x.denominator(), n)};
  }

  //! \brief The largest integer not above `x`. \param[in] x The value. \return `⌊x⌋`.
  [[nodiscard]] constexpr integer floor(const rational& x)
  {
    return div_rem(x.numerator(), x.denominator(), rounding::floor).quotient;
  }

  //! \brief The smallest integer not below `x`. \param[in] x The value. \return `⌈x⌉`.
  [[nodiscard]] constexpr integer ceil(const rational& x)
  {
    return div_rem(x.numerator(), x.denominator(), rounding::ceiling).quotient;
  }

  //! \brief `x` rounded toward zero. \param[in] x The value. \return Its integer part.
  [[nodiscard]] constexpr integer trunc(const rational& x)
  {
    return x.numerator() / x.denominator();
  }

  //! \brief The nearest integer, ties to even (as Python's `round`). \param[in] x The value. \return It rounded.
  [[nodiscard]] constexpr integer round(const rational& x)
  {
    quotient_remainder parts {div_rem(x.numerator(), x.denominator(), rounding::floor)};
    const auto         half  {(parts.remainder << 1) <=> x.denominator()};
    if (half > 0 || (half == 0 && parts.quotient.is_odd())) {
      ++parts.quotient;
    }
    return std::move(parts.quotient);
  }

  /*!
   * \brief The regular continued fraction `[a0; a1, …, ak]` of `x`: `a0 = ⌊x⌋`, the other terms positive, the last
   *        above 1 unless it is the only one.
   * \param[in] x The value.
   * \return The terms.
   */
  [[nodiscard]] constexpr std::vector<integer> continued_fraction(const rational& x)
  {
    std::vector<integer> terms;
    integer              p {x.numerator()};
    integer              q {x.denominator()};
    while (!q.is_zero()) {
      quotient_remainder parts {div_rem(p, q, rounding::floor)};
      terms.push_back(std::move(parts.quotient));
      p = std::move(q);
      q = std::move(parts.remainder);
    }
    return terms;
  }

  /*!
   * \brief The value of the continued fraction `[a0; a1, …, ak]`, by the recurrence of its convergents.
   * \param[in] terms The terms, any integers.
   * \return The value.
   * \throws std::domain_error when there is no term, or when a denominator vanishes along the way.
   */
  [[nodiscard]] constexpr rational from_continued_fraction(std::span<const integer> terms)
  {
    if (terms.empty()) {
      throw std::domain_error {"from_continued_fraction: no term"};
    }
    integer h        {1};
    integer k        {0};
    integer h_before {0};
    integer k_before {1};
    for (const integer& a : terms) {
      integer next_h {(a * h) + h_before};
      integer next_k {(a * k) + k_before};
      h_before = std::move(h);
      k_before = std::move(k);
      h        = std::move(next_h);
      k        = std::move(next_k);
    }
    return rational {std::move(h), std::move(k)};
  }

  /*!
   * \brief The convergents of `x`: the values of the prefixes of its continued fraction, the last one `x`.
   * \param[in] x The value.
   * \return The convergents, alternately below and above `x`.
   */
  [[nodiscard]] constexpr std::vector<rational> convergents(const rational& x)
  {
    std::vector<rational> out;
    integer               h        {1};
    integer               k        {0};
    integer               h_before {0};
    integer               k_before {1};
    for (const integer& a : continued_fraction(x)) {
      integer next_h {(a * h) + h_before};
      integer next_k {(a * k) + k_before};
      h_before = std::move(h);
      k_before = std::move(k);
      h        = std::move(next_h);
      k        = std::move(next_k);
      out.emplace_back(h, k);
    }
    return out;
  }

  /*!
   * \brief The closest rational to `x` whose denominator is at most `max_denominator`, the one of smaller
   *        denominator on a tie (as Python's `Fraction.limit_denominator`): a convergent or a semiconvergent.
   * \param[in] x               The value.
   * \param[in] max_denominator The bound, positive.
   * \return The approximation.
   * \throws std::domain_error when the bound is not positive.
   */
  [[nodiscard]] constexpr rational limit_denominator(const rational& x,
                                                     const integer&  max_denominator)
  {
    if (max_denominator.sign() <= 0) {
      throw std::domain_error {"limit_denominator: the bound must be positive"};
    }
    if (x.denominator() <= max_denominator) {
      return x;
    }
    integer p0 {0};
    integer q0 {1};
    integer p1 {1};
    integer q1 {0};
    integer n  {x.numerator()};
    integer d  {x.denominator()};
    while (true) {
      quotient_remainder parts {div_rem(n, d, rounding::floor)};
      integer            q2    {q0 + (parts.quotient * q1)};
      if (q2 > max_denominator) {
        break;
      }
      integer p2 {p0 + (parts.quotient * p1)};
      p0 = std::move(p1);
      q0 = std::move(q1);
      p1 = std::move(p2);
      q1 = std::move(q2);
      n  = std::move(d);
      d  = std::move(parts.remainder);
    }
    // The semiconvergent of largest denominator within the bound, against the last convergent: the distance between
    // them is 1 / (q1 · (q0 + k·q1)), and the convergent's distance to x is d / (q1 · x.den).
    const integer k     {(max_denominator - q0) / q1};
    const integer bound {q0 + (k * q1)};
    if ((d * bound * 2) <= x.denominator()) {
      return rational {std::move(p1), std::move(q1)};
    }
    return rational {p0 + (k * p1), bound};
  }

  /*!
   * \brief The simplest rational of the closed interval `[low, high]`: the one of smallest denominator, and of
   *        smallest absolute numerator among those (Stern–Brocot): an integer when the interval holds one, the one
   *        nearest to zero.
   * \param[in] low,high The bounds, `low <= high`.
   * \return The simplest rational between them.
   * \throws std::domain_error when `low > high`.
   */
  [[nodiscard]] constexpr rational simplest_between(const rational& low,
                                                    const rational& high)
  {
    if (low > high) {
      throw std::domain_error {"simplest_between: an empty interval"};
    }
    if (low.sign() <= 0 && high.sign() >= 0) {
      return rational {};
    }
    const bool negative {high.sign() < 0};
    rational   a        {low};
    rational   b        {high};
    if (negative) {
      a = -high;
      b = -low;
    }
    // 0 < a <= b: the continued fraction of the answer is the common prefix of those of a and b, then the smallest
    // integer that fits.
    std::vector<integer> terms;
    while (true) {
      integer whole {floor(a)};
      if (a.is_integer()) {
        terms.push_back(std::move(whole));
        break;
      }
      if (b >= rational {whole + 1}) {
        terms.push_back(whole + 1);
        break;
      }
      rational next_a {reciprocal(b - rational {whole})};
      rational next_b {reciprocal(a - rational {whole})};
      terms.push_back(std::move(whole));
      a = std::move(next_a);
      b = std::move(next_b);
    }
    rational out {from_continued_fraction(terms)};
    if (negative) {
      out = -out;
    }
    return out;
  }
} // namespace algebraical

#endif // ALGEBRAICAL_RATIONAL_FUNCTIONS_HPP
