/*!
 * \file algebraical/real/ball.hpp
 * \brief Midpoint-radius balls, \ref algebraical::real::ball (a `bigfloat` midpoint and a radius that bounds the
 *        distance to the value it encloses), carried through arithmetic and the elementary functions.
 *
 * A ball `[m ± r]` stands for every real within `r` of `m`. Each operation returns a ball that holds the image of every
 * point of its operands' balls: the midpoint is the operation on the midpoints, rounded to the requested precision,
 * and the radius bounds the operands' radii propagated through it (by the derivative's bound for a function) plus the
 * midpoint's rounding error. The radius has 32 bits and every step of it is rounded upward, so the enclosure is
 * proven, not estimated. Where a ball meets a point outside a function's domain or a pole (a divisor holding 0, the
 * logarithm of a ball reaching 0), the result is indeterminate: a NaN midpoint and an infinite radius, which holds
 * every value.
 */
#ifndef ALGEBRAICAL_REAL_BALL_HPP
#define ALGEBRAICAL_REAL_BALL_HPP

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "../integer/integer.hpp"
#include "../rational/rational.hpp"
#include "functions.hpp"
#include "value.hpp"

namespace algebraical::real {
  //! \brief The precision of a ball's radius: 32 bits, every step rounded upward.
  inline constexpr std::size_t radius_precision {32};

  namespace detail {
    //! \brief `|x|`. \param[in] x The value. \return It.
    [[nodiscard]] constexpr bigfloat magnitude(const bigfloat& x)
    {
      if (x.is_negative()) {
        return -x;
      }
      return x;
    }

    //! \brief `x + y` rounded upward at the radius's precision. \param[in] x,y The terms. \return It.
    [[nodiscard]] constexpr bigfloat up_add(const bigfloat& x,
                                            const bigfloat& y)
    {
      return add(x, y, radius_precision, rounding_mode::toward_positive);
    }

    //! \brief `x · y` rounded upward at the radius's precision. \param[in] x,y The factors. \return It.
    [[nodiscard]] constexpr bigfloat up_mul(const bigfloat& x,
                                            const bigfloat& y)
    {
      return mul(x, y, radius_precision, rounding_mode::toward_positive);
    }

    //! \brief `1 / x` rounded upward at the radius's precision. \param[in] x The divisor, positive. \return It.
    [[nodiscard]] constexpr bigfloat up_inverse(const bigfloat& x)
    {
      return div(bigfloat {integer {1}}, x, radius_precision, rounding_mode::toward_positive);
    }

    /*!
     * \brief A bound of the error of a value rounded to nearest at `precision` bits: half a unit of its last place,
     *        `2^(leading − precision)`; 0 for 0, which the functions return only exactly.
     * \param[in] value The rounded value, finite. \param[in] precision Its precision.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat rounding_error(const bigfloat& value,
                                                    std::size_t     precision)
    {
      if (value.is_zero()) {
        return bigfloat {};
      }
      return bigfloat::from_parts(integer {1}, leading(value) - signed_bits(precision), radius_precision);
    }

    /*!
     * \brief Whether `x + y`, rounded to nearest as `sum`, was exact; read off the exponents, mantissas being odd:
     *        with a zero term, `sum` kept the other's exponent; with unequal exponents, the exact sum has its last
     *        bit at the lesser one, which `sum` keeps only when exact; with equal ones, the exact sum is even and
     *        fits when both mantissas do. Wider mantissas of equal exponents answer false, which costs the error
     *        term of an exact sum, not soundness.
     * \param[in] x,y The terms, finite. \param[in] sum Their sum rounded to nearest. \param[in] precision Its
     *        precision.
     * \return Whether `sum` is exactly `x + y`.
     */
    [[nodiscard]] constexpr bool exact_sum(const bigfloat& x,
                                           const bigfloat& y,
                                           const bigfloat& sum,
                                           std::size_t     precision)
    {
      if (sum.is_zero()) { // nearest never rounds a nonzero sum to 0
        return true;
      }
      if (x.is_zero()) {   // no reference chosen by `?:`: MSVC evaluates it wrongly during compilation
        return sum.exponent() == y.exponent();
      }
      if (y.is_zero()) {
        return sum.exponent() == x.exponent();
      }
      if (x.exponent() != y.exponent()) {
        return sum.exponent() == std::min(x.exponent(), y.exponent());
      }
      return std::max(x.mantissa().bit_length(), y.mantissa().bit_length()) <= precision;
    }

    /*!
     * \brief Whether `x · y`, rounded to nearest as `product`, was exact: the exact product of odd mantissas is odd,
     *        so that `product` keeps the sum of the exponents only when exact.
     * \param[in] x,y The factors, finite. \param[in] product Their product rounded to nearest.
     * \return Whether `product` is exactly `x · y`.
     */
    [[nodiscard]] constexpr bool exact_product(const bigfloat& x,
                                               const bigfloat& y,
                                               const bigfloat& product)
    {
      return product.is_zero() || product.exponent() == x.exponent() + y.exponent();
    }

    /*!
     * \brief Whether `|x − y| + b ≤ c`: decided at 64 bits (rounded outward, then inward) unless it is too close to
     *        call, then exactly in rationals.
     * \param[in] x,y The values, finite. \param[in] b A term, finite. \param[in] c The bound, finite.
     * \return Whether.
     */
    [[nodiscard]] constexpr bool distance_within(const bigfloat& x,
                                                 const bigfloat& y,
                                                 const bigfloat& b,
                                                 const bigfloat& c)
    {
      constexpr std::size_t decided {64};
      const bigfloat        high    {add(magnitude(sub(x, y, decided, rounding_mode::away_from_zero)), b, decided,
                                         rounding_mode::toward_positive)};
      if (!(c < high)) {
        return true;
      }
      const bigfloat low {add(magnitude(sub(x, y, decided, rounding_mode::toward_zero)), b, decided,
                              rounding_mode::toward_negative)};
      if (c < low) {
        return false;
      }
      const rational difference {x.to_rational() - y.to_rational()};
      rational       distance   {difference};
      if (difference.sign() < 0) {
        distance = -difference;
      }
      return distance + b.to_rational() <= c.to_rational();
    }
  } // namespace detail

  /*!
   * \brief A midpoint-radius ball `[m ± r]`: every real within `r` of `m`.
   *
   * The midpoint is a `bigfloat` of the ball's precision; the radius a `bigfloat` of 32 bits, an upper bound. A ball
   * is exact when its radius is 0, finite when both are finite, and indeterminate (holding every value) when an
   * operation could not enclose its result: then its midpoint is NaN and its radius +∞.
   */
  class ball
  {
  public:

    //! \brief Exactly 0.
    constexpr ball() = default;

    //! \brief A value, exactly. \param[in] midpoint The value.
    constexpr explicit ball(bigfloat midpoint)
      : midpoint_ {std::move(midpoint)}
    {
      if (!midpoint_.is_finite()) {
        *this = indeterminate(midpoint_.precision());
      }
    }

    /*!
     * \brief `[midpoint ± radius]`, the radius rounded upward to 32 bits.
     * \param[in] midpoint The midpoint. \param[in] radius The radius, nonnegative.
     * \throws std::invalid_argument when the radius is negative or NaN.
     */
    constexpr ball(bigfloat        midpoint,
                   const bigfloat& radius)
      : midpoint_ {std::move(midpoint)}
        , radius_ {round(radius, radius_precision, rounding_mode::toward_positive)}
    {
      if (radius.is_nan() || (radius.is_negative() && !radius.is_zero())) {
        throw std::invalid_argument {"ball: the radius must be nonnegative"};
      }
      radius_ = detail::magnitude(radius_);
      if (!midpoint_.is_finite() || radius_.is_infinite()) {
        *this = indeterminate(midpoint_.precision());
      }
    }

    /*!
     * \brief An integer, to `precision` bits: exact when it fits, otherwise its rounding and the error.
     * \param[in] value The integer. \param[in] precision The precision.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    constexpr ball(const integer& value,
                   std::size_t    precision)
      : ball {enclosing(bigfloat {value, precision, rounding_mode::toward_negative},
                        bigfloat {value, precision, rounding_mode::toward_positive})}
    {}

    /*!
     * \brief A rational, to `precision` bits: exact when it is a binary fraction that fits, otherwise its rounding
     *        and the error.
     * \param[in] value The rational. \param[in] precision The precision.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    constexpr ball(const rational& value,
                   std::size_t     precision)
      : ball {enclosing(bigfloat {value, precision, rounding_mode::toward_negative},
                        bigfloat {value, precision, rounding_mode::toward_positive})}
    {}

    //! \brief The indeterminate ball, which holds every value. \param[in] precision Its midpoint's precision.
    //! \return It.
    [[nodiscard]] static constexpr ball indeterminate(std::size_t precision = default_precision)
    {
      ball out {};
      out.midpoint_ = bigfloat::nan(precision);
      out.radius_   = bigfloat::infinity(false, radius_precision);
      return out;
    }

    //! \brief π. \param[in] precision The precision. \param[in] stop Polled by the series at each term; null for
    //! none. \return A ball of it. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] static constexpr ball pi(std::size_t precision = default_precision,
                                           stop_flag   stop      = nullptr)
    {
      const bigfloat value {real::pi(precision, rounding_mode::nearest_even, stop)};
      return ball {value, detail::rounding_error(value, precision)};
    }

    //! \brief ln 2. \param[in] precision The precision. \param[in] stop Polled by the series at each term; null for
    //! none. \return A ball of it. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] static constexpr ball log_two(std::size_t precision = default_precision,
                                                stop_flag   stop      = nullptr)
    {
      const bigfloat value {real::log_two(precision, rounding_mode::nearest_even, stop)};
      return ball {value, detail::rounding_error(value, precision)};
    }

    //! \brief The midpoint. \return It.
    [[nodiscard]] constexpr const bigfloat& midpoint() const noexcept
    {
      return midpoint_;
    }

    //! \brief The radius, an upper bound of the distance from the midpoint. \return It.
    [[nodiscard]] constexpr const bigfloat& radius() const noexcept
    {
      return radius_;
    }

    //! \brief The midpoint's precision. \return It.
    [[nodiscard]] constexpr std::size_t precision() const noexcept
    {
      return midpoint_.precision();
    }

    //! \brief Whether the radius is 0. \return Whether.
    [[nodiscard]] constexpr bool is_exact() const noexcept
    {
      return radius_.is_zero();
    }

    //! \brief Whether the ball encloses its values: its midpoint is finite (and then so is its radius; an indeterminate
    //! ball has a NaN midpoint). \return Whether.
    [[nodiscard]] constexpr bool is_finite() const noexcept
    {
      return midpoint_.is_finite();
    }

    //! \brief A lower bound of the ball, rounded downward. \param[in] precision The precision. \return It.
    [[nodiscard]] constexpr bigfloat lower(std::size_t precision) const
    {
      return sub(midpoint_, radius_, precision, rounding_mode::toward_negative);
    }

    //! \brief An upper bound of the ball, rounded upward. \param[in] precision The precision. \return It.
    [[nodiscard]] constexpr bigfloat upper(std::size_t precision) const
    {
      return add(midpoint_, radius_, precision, rounding_mode::toward_positive);
    }

    //! \brief Whether the ball holds a value. \param[in] x The value. \return Whether, exactly.
    [[nodiscard]] constexpr bool contains(const bigfloat& x) const
    {
      if (x.is_nan()) {
        return false;
      }
      if (!is_finite()) {
        return true;
      }
      return x.is_finite() && detail::distance_within(x, midpoint_, bigfloat {}, radius_);
    }

    //! \brief Whether the ball holds another. \param[in] other The other ball. \return Whether, exactly.
    [[nodiscard]] constexpr bool contains(const ball& other) const
    {
      if (!is_finite()) {
        return true;
      }
      return other.is_finite() && detail::distance_within(other.midpoint_, midpoint_, other.radius_, radius_);
    }

    //! \brief Whether two balls share a value. \param[in] x,y The balls. \return Whether, exactly.
    [[nodiscard]] friend constexpr bool overlaps(const ball& x,
                                                 const ball& y)
    {
      if (!x.is_finite() || !y.is_finite()) {
        return true;
      }
      return detail::distance_within(x.midpoint_, y.midpoint_, -y.radius_, x.radius_);
    }

    /*!
     * \brief The ball in decimal: the midpoint, then `+/-` and the radius to three digits.
     * \param[in] digits The midpoint's significant digits; 0 for enough to read it back.
     * \return The text; `nan +/- inf` when indeterminate.
     */
    [[nodiscard]] constexpr std::string to_string(std::size_t digits = 0) const
    {
      return midpoint_.to_string(digits) + " +/- " + radius_.to_string(3, rounding_mode::toward_positive);
    }

    //! \brief The ball with its sign changed, exactly. \param[in] x The ball. \return `−x`.
    [[nodiscard]] friend constexpr ball operator-(const ball& x)
    {
      ball out {x};
      out.midpoint_ = -x.midpoint_;
      return out;
    }

    /*!
     * \brief The sum, enclosing every `a + b`.
     * \param[in] x,y The terms. \param[in] precision The midpoint's precision.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr ball add(const ball&  x,
                                            const ball&  y,
                                            std::size_t  precision)
    {
      if (!x.is_finite() || !y.is_finite()) {
        return indeterminate(precision);
      }
      const bigfloat sum {add(x.midpoint_, y.midpoint_, precision)};
      ball           out {nearest(sum, precision, detail::exact_sum(x.midpoint_, y.midpoint_, sum, precision))};
      out.radius_ = detail::up_add(out.radius_, detail::up_add(x.radius_, y.radius_));
      return out;
    }

    /*!
     * \brief The difference, enclosing every `a − b`.
     * \param[in] x,y The terms. \param[in] precision The midpoint's precision.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr ball sub(const ball&  x,
                                            const ball&  y,
                                            std::size_t  precision)
    {
      return add(x, -y, precision);
    }

    /*!
     * \brief The product, enclosing every `a · b`: `|a b − m n| ≤ |m| s + |n| r + r s`.
     * \param[in] x,y The factors. \param[in] precision The midpoint's precision.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr ball mul(const ball&  x,
                                            const ball&  y,
                                            std::size_t  precision)
    {
      if (!x.is_finite() || !y.is_finite()) {
        return indeterminate(precision);
      }
      const bigfloat product    {mul(x.midpoint_, y.midpoint_, precision)};
      ball           out        {nearest(product, precision, detail::exact_product(x.midpoint_, y.midpoint_, product))};
      const bigfloat propagated {detail::up_add(
                                   detail::up_add(detail::up_mul(detail::magnitude(x.midpoint_), y.radius_),
                                                  detail::up_mul(detail::magnitude(y.midpoint_), x.radius_)),
                                   detail::up_mul(x.radius_, y.radius_))};
      out.radius_ = detail::up_add(out.radius_, propagated);
      return out;
    }

    /*!
     * \brief The quotient, enclosing every `a / b`: `|a/b − m/n| ≤ (|m| s + |n| r) / (|n| (|n| − s))`;
     *        indeterminate when the divisor's ball holds 0.
     * \param[in] x,y The dividend and the divisor. \param[in] precision The midpoint's precision.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr ball div(const ball&  x,
                                            const ball&  y,
                                            std::size_t  precision)
    {
      const bigfloat divisor {detail::magnitude(y.midpoint_)};
      if (!x.is_finite() || !y.is_finite() || !(y.radius_ < divisor)) {
        return indeterminate(precision);
      }
      ball           out         {enclosing(div(x.midpoint_, y.midpoint_, precision, rounding_mode::toward_negative),
                                            div(x.midpoint_, y.midpoint_, precision, rounding_mode::toward_positive))};
      const bigfloat numerator   {detail::up_add(detail::up_mul(detail::magnitude(x.midpoint_), y.radius_),
                                                 detail::up_mul(divisor, x.radius_))};
      const bigfloat denominator {mul(divisor, sub(divisor, y.radius_, radius_precision, rounding_mode::toward_negative),
                                      radius_precision, rounding_mode::toward_negative)};
      out.radius_ = detail::up_add(out.radius_, div(numerator, denominator, radius_precision,
                                                    rounding_mode::toward_positive));
      return out;
    }

    /*!
     * \brief The square root, enclosing every `√a`: `|√a − √m| ≤ r / (√(m − r) + √m)`; `[0, √(m + r)]` when the ball
     *        reaches 0 or below; indeterminate when it lies below 0.
     * \param[in] x The ball. \param[in] precision The midpoint's precision.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr ball sqrt(const ball&  x,
                                             std::size_t  precision)
    {
      if (!x.is_finite() || x.upper(radius_precision).is_negative()) {
        return indeterminate(precision);
      }
      if (x.is_exact()) {
        return enclosing(sqrt(x.midpoint_, precision, rounding_mode::toward_negative),
                         sqrt(x.midpoint_, precision, rounding_mode::toward_positive));
      }
      const bigfloat low {sub(x.midpoint_, x.radius_, radius_precision, rounding_mode::toward_negative)};
      if (!(bigfloat {} < low)) { // [m ± m] with 2m ≥ √(m + r): it holds [0, √(m + r)]
        const bigfloat half {round(mul(sqrt(x.upper(radius_precision), radius_precision,
                                            rounding_mode::toward_positive),
                                       bigfloat::from_parts(integer {1}, -1), radius_precision),
                                   precision, rounding_mode::toward_positive)};
        return ball {half, half};
      }
      ball           out         {enclosing(sqrt(x.midpoint_, precision, rounding_mode::toward_negative),
                                            sqrt(x.midpoint_, precision, rounding_mode::toward_positive))};
      const bigfloat denominator {add(sqrt(low, radius_precision, rounding_mode::toward_negative),
                                      sqrt(x.midpoint_, radius_precision, rounding_mode::toward_negative),
                                      radius_precision, rounding_mode::toward_negative)};
      out.radius_ = detail::up_add(out.radius_, div(x.radius_, denominator, radius_precision,
                                                    rounding_mode::toward_positive));
      return out;
    }

    //! \brief The sum at the larger precision. \param[in] x,y The terms. \return It.
    [[nodiscard]] friend constexpr ball operator+(const ball& x,
                                                  const ball& y)
    {
      return add(x, y, std::max(x.precision(), y.precision()));
    }

    //! \brief The difference at the larger precision. \param[in] x,y The terms. \return It.
    [[nodiscard]] friend constexpr ball operator-(const ball& x,
                                                  const ball& y)
    {
      return sub(x, y, std::max(x.precision(), y.precision()));
    }

    //! \brief The product at the larger precision. \param[in] x,y The factors. \return It.
    [[nodiscard]] friend constexpr ball operator*(const ball& x,
                                                  const ball& y)
    {
      return mul(x, y, std::max(x.precision(), y.precision()));
    }

    //! \brief The quotient at the larger precision. \param[in] x,y The dividend and the divisor. \return It.
    [[nodiscard]] friend constexpr ball operator/(const ball& x,
                                                  const ball& y)
    {
      return div(x, y, std::max(x.precision(), y.precision()));
    }

    /*!
     * \brief The ball of a function's value at the midpoint: the value, its rounding error, and the radius
     *        propagated by a bound of the derivative over the ball (unused when the ball is exact).
     * \param[in] x The argument's ball. \param[in] value The function at the midpoint, to nearest. \param[in]
     *            precision Its precision. \param[in] derivative A bound of `|f'|` over the ball.
     * \return It; indeterminate when the value is not finite.
     */
    [[nodiscard]] static constexpr ball propagated(const ball&     x,
                                                   const bigfloat& value,
                                                   std::size_t     precision,
                                                   const bigfloat& derivative)
    {
      if (!value.is_finite()) {
        return indeterminate(precision);
      }
      bigfloat radius {detail::rounding_error(value, precision)};
      if (!x.is_exact()) {
        radius = detail::up_add(radius, detail::up_mul(x.radius_, derivative));
      }
      return ball {value, radius};
    }

  private:

    /*!
     * \brief The ball of a value rounded to nearest: it, and half a unit of its last place unless it was exact.
     * \param[in] value The value. \param[in] precision Its precision. \param[in] exact Whether it was exact.
     * \return It.
     */
    [[nodiscard]] static constexpr ball nearest(const bigfloat& value,
                                                std::size_t     precision,
                                                bool            exact)
    {
      ball out {};
      out.midpoint_ = value;
      if (!exact) {
        out.radius_ = detail::rounding_error(value, precision);
      }
      return out;
    }

    /*!
     * \brief The ball of a value from its two directed roundings: the lower one, and their distance as the radius
     *        (0 when the value was exact).
     * \param[in] low,high The roundings downward and upward. \return It.
     */
    [[nodiscard]] static constexpr ball enclosing(const bigfloat& low,
                                                  const bigfloat& high)
    {
      ball out {};
      out.midpoint_ = low;
      out.radius_   = sub(high, low, radius_precision, rounding_mode::toward_positive);
      return out;
    }

    bigfloat midpoint_;                                         //!< The midpoint.
    bigfloat radius_ {bigfloat::zero(false, radius_precision)}; //!< The radius, nonnegative, of 32 bits.
  };

  namespace detail {
    //! \brief A lower bound of `|a|` over a ball: 0 when it holds 0. \param[in] x The ball, finite. \return It.
    [[nodiscard]] constexpr bigfloat smallest_magnitude(const ball& x)
    {
      const bigfloat center {magnitude(x.midpoint())};
      if (!(x.radius() < center)) {
        return bigfloat {};
      }
      return sub(center, x.radius(), radius_precision, rounding_mode::toward_negative);
    }

    //! \brief An upper bound of `|a|` over a ball. \param[in] x The ball, finite. \return It.
    [[nodiscard]] constexpr bigfloat largest_magnitude(const ball& x)
    {
      return up_add(magnitude(x.midpoint()), x.radius());
    }

    //! \brief A lower bound of `1 − t²` for `0 ≤ t < 1`, as `(1 − t)(1 + t)`. \param[in] t The value. \return It.
    [[nodiscard]] constexpr bigfloat one_minus_square_below(const bigfloat& t)
    {
      const bigfloat one {integer {1}};
      return mul(sub(one, t, radius_precision, rounding_mode::toward_negative),
                 add(one, t, radius_precision, rounding_mode::toward_negative), radius_precision,
                 rounding_mode::toward_negative);
    }

    //! \brief The precision that decides where a ball's bound lies near 1: the midpoint's and the radius's, so a ball
    //! within 2^−32 of ±1 is not rounded onto it. \param[in] x The ball. \return It.
    [[nodiscard]] constexpr std::size_t bound_precision(const ball& x)
    {
      return x.midpoint().precision() + radius_precision;
    }

    //! \brief Whether a ball lies inside `(−1, 1)`, or is exact. \param[in] x The ball, finite. \param[out] bound An
    //! upper bound of `|a|` when inexact, of \ref bound_precision. \return Whether.
    [[nodiscard]] constexpr bool inside_unit(const ball& x,
                                             bigfloat&   bound)
    {
      bound = add(magnitude(x.midpoint()), x.radius(), bound_precision(x), rounding_mode::toward_positive);
      return x.is_exact() || bound < bigfloat {integer {1}};
    }
  } // namespace detail

  /*!
   * \brief The exponential of a ball, `|e^a − e^m| ≤ r · e^(m + r)`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball exp(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {exp(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    return ball::propagated(x, value, precision,
                            exp(x.upper(radius_precision), radius_precision, rounding_mode::toward_positive, stop));
  }

  /*!
   * \brief The natural logarithm of a ball, `|ln a − ln m| ≤ r / (m − r)`; indeterminate unless the ball lies above
   *        0.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball log(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr)
  {
    if (!x.is_finite() || !(bigfloat {} < x.lower(radius_precision))) {
      return ball::indeterminate(precision);
    }
    return ball::propagated(x, log(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(x.lower(radius_precision)));
  }

  /*!
   * \brief The sine of a ball, `|sin a − sin m| ≤ r`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the midpoint's leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball sin(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    return ball::propagated(x, sin(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {integer {1}});
  }

  /*!
   * \brief The cosine of a ball, `|cos a − cos m| ≤ r`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the midpoint's leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball cos(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    return ball::propagated(x, cos(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {integer {1}});
  }

  /*!
   * \brief The tangent of a ball, as the quotient of the sine's and the cosine's balls (8 bits wider): indeterminate
   *        when the cosine's ball holds 0.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the midpoint's leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball tan(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr)
  {
    return div(sin(x, precision + 8, stop), cos(x, precision + 8, stop), precision);
  }

  /*!
   * \brief The arctangent of a ball, `|atan a − atan m| ≤ r / (1 + μ²)`, `μ` the smallest `|a|`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball atan(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat least {detail::smallest_magnitude(x)};
    return ball::propagated(x, atan(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(add(bigfloat {integer {1}},
                                                   mul(least, least, radius_precision, rounding_mode::toward_negative),
                                                   radius_precision, rounding_mode::toward_negative)));
  }

  /*!
   * \brief The arcsine of a ball, `|asin a − asin m| ≤ r / √(1 − M²)`, `M` the largest `|a|`; indeterminate unless
   *        the ball lies inside `(−1, 1)` or is an exact value of `[−1, 1]`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball asin(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    bigfloat largest {};
    if (!x.is_finite() || !detail::inside_unit(x, largest)) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      return ball::propagated(x, asin(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {});
    }
    return ball::propagated(x, asin(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(sqrt(detail::one_minus_square_below(largest), radius_precision,
                                                    rounding_mode::toward_negative)));
  }

  /*!
   * \brief The arccosine of a ball, `|acos a − acos m| ≤ r / √(1 − M²)`, `M` the largest `|a|`; indeterminate unless
   *        the ball lies inside `(−1, 1)` or is an exact value of `[−1, 1]`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball acos(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    bigfloat largest {};
    if (!x.is_finite() || !detail::inside_unit(x, largest)) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      return ball::propagated(x, acos(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {});
    }
    return ball::propagated(x, acos(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(sqrt(detail::one_minus_square_below(largest), radius_precision,
                                                    rounding_mode::toward_negative)));
  }

  /*!
   * \brief The hyperbolic sine of a ball, `|sinh a − sinh m| ≤ r · cosh M`, `M` the largest `|a|`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when a bound's leading bit lies beyond 2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball sinh(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    return ball::propagated(x, sinh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            cosh(detail::largest_magnitude(x), radius_precision, rounding_mode::toward_positive, stop));
  }

  /*!
   * \brief The hyperbolic cosine of a ball, `|cosh a − cosh m| ≤ r · cosh M`, `M` the largest `|a|`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when a bound's leading bit lies beyond 2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball cosh(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    return ball::propagated(x, cosh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            cosh(detail::largest_magnitude(x), radius_precision, rounding_mode::toward_positive, stop));
  }

  /*!
   * \brief The hyperbolic tangent of a ball, `|tanh a − tanh m| ≤ r / cosh² μ`, `μ` the smallest `|a|`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball tanh(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {tanh(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    // 1 / cosh² μ, or 1 (a bound of sech² everywhere) where cosh μ would leave the range.
    const bigfloat least  {detail::smallest_magnitude(x)};
    bigfloat       cosine {bigfloat {integer {1}}};
    if (least.is_zero() || detail::leading(least) < 59) {
      cosine = cosh(least, radius_precision, rounding_mode::toward_negative, stop);
    }
    return ball::propagated(x, value, precision,
                            detail::up_inverse(mul(cosine, cosine, radius_precision, rounding_mode::toward_negative)));
  }

  /*!
   * \brief The inverse hyperbolic sine of a ball, `|asinh a − asinh m| ≤ r / √(1 + μ²)`, `μ` the smallest `|a|`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball asinh(const ball& x,
                                     std::size_t precision,
                                     stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat least {detail::smallest_magnitude(x)};
    const bigfloat root  {sqrt(add(bigfloat {integer {1}},
                                   mul(least, least, radius_precision, rounding_mode::toward_negative),
                                   radius_precision, rounding_mode::toward_negative),
                               radius_precision, rounding_mode::toward_negative)};
    return ball::propagated(x, asinh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, detail::up_inverse(root));
  }

  /*!
   * \brief The inverse hyperbolic cosine of a ball, `|acosh a − acosh m| ≤ r / √((m − r)² − 1)`; indeterminate
   *        unless the ball lies above 1 or is an exact value of `[1, ∞)`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball acosh(const ball& x,
                                     std::size_t precision,
                                     stop_flag   stop = nullptr)
  {
    const bigfloat one {integer {1}};
    if (!x.is_finite() || x.midpoint() < one) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      return ball::propagated(x, acosh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {});
    }
    const bigfloat low {x.lower(detail::bound_precision(x))};
    if (!(one < low)) {
      return ball::indeterminate(precision);
    }
    const bigfloat square {mul(sub(low, one, radius_precision, rounding_mode::toward_negative),
                               add(low, one, radius_precision, rounding_mode::toward_negative), radius_precision,
                               rounding_mode::toward_negative)};
    return ball::propagated(x, acosh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(sqrt(square, radius_precision, rounding_mode::toward_negative)));
  }

  /*!
   * \brief The inverse hyperbolic tangent of a ball, `|atanh a − atanh m| ≤ r / (1 − M²)`, `M` the largest `|a|`;
   *        indeterminate unless the ball lies inside `(−1, 1)` or is an exact value of `(−1, 1)`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball atanh(const ball& x,
                                     std::size_t precision,
                                     stop_flag   stop = nullptr)
  {
    bigfloat largest {};
    if (!x.is_finite() || !detail::inside_unit(x, largest)) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      return ball::propagated(x, atanh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision, bigfloat {});
    }
    return ball::propagated(x, atanh(x.midpoint(), precision, rounding_mode::nearest_even, stop), precision,
                            detail::up_inverse(detail::one_minus_square_below(largest)));
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_BALL_HPP
