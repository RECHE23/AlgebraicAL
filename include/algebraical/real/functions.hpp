/*!
 * \file algebraical/real/functions.hpp
 * \brief The elementary functions of `bigfloat`, correctly rounded: the constants π and ln 2, `exp` and `log`.
 *
 * Each result is the exact value rounded once, in any of the modes. Each function computes a bracket, a lower and an
 * upper bound of the exact value, at a working precision: every operation of the bracket is rounded toward the bound
 * it serves (down for the lower, up for the upper), a truncated series is completed by a bound of its tail, and the
 * functions are applied where they are monotonic, so the bracket is proven. When both bounds round to the same value,
 * that is the exact value's rounding (rounding is monotonic); otherwise the working precision grows by half and the
 * bracket is computed again (Ziv's strategy). The loop ends because the values are transcendental: `exp(x)` for a
 * nonzero `x` and `log(x)` for an `x` other than 1 are not rational (Lindemann), so they are not a rounding boundary,
 * and the exact cases (`exp(0)`, `log(1)`) are answered before it.
 */
#ifndef ALGEBRAICAL_REAL_FUNCTIONS_HPP
#define ALGEBRAICAL_REAL_FUNCTIONS_HPP

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <stdexcept>
#include <utility>

#include "../integer/integer.hpp"
#include "value.hpp"

namespace algebraical::real {
  namespace detail {
    //! \brief A proven bracket of a value: `lower ≤ value ≤ upper`.
    struct bracket
    {
      bigfloat lower; //!< A lower bound.
      bigfloat upper; //!< An upper bound.
    };

    //! \brief The position of a finite nonzero value's leading bit. \param[in] x The value. \return It.
    [[nodiscard]] constexpr std::int64_t leading(const bigfloat& x)
    {
      return x.exponent() + signed_bits(x.mantissa().bit_length()) - 1;
    }

    //! \brief `x · 2^k`, exactly. \param[in] x The value. \param[in] k The power. \return It.
    //! \throws std::range_error when the result's leading bit lies beyond ±2^61.
    [[nodiscard]] constexpr bigfloat times_power_of_two(const bigfloat& x,
                                                        std::int64_t    k)
    {
      return bigfloat::from_parts(x.mantissa(), x.exponent() + k, x.precision());
    }

    //! \brief An integer as a value, exactly. \param[in] n The integer. \return It.
    [[nodiscard]] constexpr bigfloat exactly(const integer& n)
    {
      return bigfloat {n, std::max<std::size_t>(1, n.bit_length())};
    }

    //! \brief The rounding toward a bound. \param[in] upper Whether the upper bound. \return The mode.
    [[nodiscard]] constexpr rounding_mode toward(bool upper) noexcept
    {
      return upper ? rounding_mode::toward_positive : rounding_mode::toward_negative;
    }

    // Fixed point: a value v as the integer ⌊v · 2^scale⌋ (a lower bound) or ⌈v · 2^scale⌉ (an upper one), each step
    // rounded the same way, so that a bound of positive operands stays a bound.

    //! \brief The guard bits of a fixed-point series at a working precision: 16, and twice the bits of its count of
    //! terms, which is below the working precision. \param[in] working The working precision. \return They.
    [[nodiscard]] constexpr std::int64_t guard_bits(std::size_t working) noexcept
    {
      return 16 + (2 * signed_bits(static_cast<std::size_t>(std::bit_width(working))));
    }

    //! \brief `x ≥ 0` in fixed point, rounded toward the bound. \param[in] x The value. \param[in] scale The point.
    //! \param[in] upper Which bound. \return It.
    [[nodiscard]] constexpr integer to_fixed(const bigfloat& x,
                                             std::int64_t    scale,
                                             bool            upper)
    {
      const integer      m     {x.mantissa()};
      const std::int64_t shift {x.exponent() + scale};
      if (shift >= 0) {
        return m << static_cast<std::size_t>(shift);
      }
      // The mantissa is odd: a shift to the right drops a nonzero part, so the upper bound is one unit more.
      integer kept {m >> static_cast<std::size_t>(-shift)};
      if (upper) {
        ++kept;
      }
      return kept;
    }

    //! \brief `a · b / 2^scale`, rounded toward the bound. \param[in] a,b The factors. \param[in] scale The point.
    //! \param[in] upper Which bound. \return It.
    [[nodiscard]] constexpr integer fixed_mul(const integer& a,
                                              const integer& b,
                                              std::size_t    scale,
                                              bool           upper)
    {
      const integer product {a * b};
      integer       out     {product >> scale};
      if (upper && (out << scale) != product) {
        ++out;
      }
      return out;
    }

    //! \brief `a / n`, rounded toward the bound. \param[in] a The dividend. \param[in] n The divisor.
    //! \param[in] upper Which bound. \return It.
    [[nodiscard]] constexpr integer fixed_div(const integer& a,
                                              const integer& n,
                                              bool           upper)
    {
      if (upper) {
        return (a + n - integer {1}) / n;
      }
      return a / n;
    }

    //! \brief A fixed-point value as a value, exactly. \param[in] value The integer. \param[in] scale The point.
    //! \return `value / 2^scale`.
    [[nodiscard]] constexpr bigfloat from_fixed(const integer& value,
                                                std::int64_t   scale)
    {
      return bigfloat::from_parts(value, -scale, std::max<std::size_t>(1, value.bit_length()));
    }

    /*!
     * \brief A bound of `atanh(z) = z + z^3/3 + z^5/5 + …` for `0 ≤ z ≤ 1/3`, in fixed point past `z`'s leading bit by
     *        the working precision. The lower bound sums the terms while they are not zero; the upper one stops at a
     *        power of 1 unit and adds twice it, past the tail (the powers' ratio is `z² ≤ 1/9`).
     * \param[in] z The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat atanh_bound(const bigfloat& z,
                                                 std::size_t     working,
                                                 bool            upper)
    {
      if (z.is_zero()) {
        return z;
      }
      const std::int64_t scale  {signed_bits(working) + guard_bits(working) - leading(z)};
      const auto         point  {static_cast<std::size_t>(scale)};
      const integer      square {fixed_mul(to_fixed(z, scale, upper), to_fixed(z, scale, upper), point, upper)};
      integer            power  {to_fixed(z, scale, upper)};
      integer            sum    {};
      integer            odd    {1};
      while (power > integer {1}) {
        sum   += fixed_div(power, odd, upper);
        power  = fixed_mul(power, square, point, upper);
        odd   += integer {2};
      }
      if (upper) {
        sum += power * integer {2};
      }
      return from_fixed(sum, scale);
    }

    //! \brief A bracket of `atanh(z)` for `|z| ≤ 1/3`, from one of `z`. \param[in] z The argument's bracket.
    //! \param[in] working The working precision. \return It.
    [[nodiscard]] constexpr bracket atanh_bracket(const bracket& z,
                                                  std::size_t    working)
    {
      // atanh is odd and increasing: a bound of a negative argument is the opposite bound of its opposite.
      bracket out {.lower = atanh_bound(z.lower, working, false), .upper = atanh_bound(z.upper, working, true)};
      if (z.lower.is_negative()) {
        out.lower = -atanh_bound(-z.lower, working, true);
      }
      if (z.upper.is_negative()) {
        out.upper = -atanh_bound(-z.upper, working, false);
      }
      return out;
    }

    /*!
     * \brief A bound of `atanh(1/q) · 2^scale = Σ 2^scale / ((2k + 1) · q^(2k + 1))` for an integer `q ≥ 2`: each
     *        power `⌊2^scale / q^(2k + 1)⌋` exact (a floor of a floor is the floor of the quotient), each term's floor
     *        losing less than a unit, and the tail, once the powers vanish, below two units.
     * \param[in] q The integer. \param[in] scale The point. \param[in] upper Which bound. \return It.
     */
    [[nodiscard]] constexpr integer atanh_inverse(std::uint64_t q,
                                                  std::size_t   scale,
                                                  bool          upper)
    {
      const integer divisor {q};
      const integer square  {divisor * divisor};
      integer       power   {(integer {1} << scale) / divisor};
      integer       sum     {};
      integer       odd     {1};
      integer       terms   {};
      while (!power.is_zero()) {
        sum   += power / odd;
        power /= square;
        odd   += integer {2};
        ++terms;
      }
      if (upper) {
        sum += (terms * integer {2}) + integer {2};
      }
      return sum;
    }

    //! \brief A bracket of ln 2 = 18 · atanh(1/26) − 2 · atanh(1/4801) + 8 · atanh(1/8749), in fixed point.
    //! \param[in] working The working precision. \return It.
    [[nodiscard]] constexpr bracket log_two_bracket(std::size_t working)
    {
      const std::size_t scale {working + static_cast<std::size_t>(guard_bits(working))};
      bracket           out   {};
      for (const bool upper : {false, true}) {
        const integer value {(integer {18} *atanh_inverse(26, scale, upper)) -
                             (integer {2} *atanh_inverse(4801, scale, !upper)) +
                             (integer {8} *atanh_inverse(8749, scale, upper))};
        if (upper) {
          out.upper = from_fixed(value, signed_bits(scale));
        }
        else {
          out.lower = from_fixed(value, signed_bits(scale));
        }
      }
      return out;
    }

    //! \brief The binary splitting of Chudnovsky's series over the terms `[a, b)`.
    struct chudnovsky_split
    {
      integer p; //!< The product of the terms' numerators' ratios.
      integer q; //!< The product of their denominators' ratios.
      integer t; //!< The partial sum, scaled.
    };

    //! \brief The terms `[a, b)` of Chudnovsky's series. \param[in] a,b The range, `a < b`. \return Their split.
    [[nodiscard]] constexpr chudnovsky_split chudnovsky(std::uint64_t a,
                                                        std::uint64_t b)
    {
      constexpr std::uint64_t linear   {545140134};
      constexpr std::uint64_t constant {13591409};
      chudnovsky_split        out      {.p = integer {1}, .q = integer {1}, .t = integer {}};
      if (b - a == 1) {
        if (a != 0) {
          const integer k {a};
          out.p = integer {(6 * a) - 5} *integer {(2 * a) - 1} *integer {(6 * a) - 1};
          out.q = k * k * k * integer {std::uint64_t {10939058860032000}}; // 640320^3 / 24
        }
        out.t = out.p * integer {constant + (linear * a)};
        if ((a % 2) != 0) {
          out.t = -out.t;
        }
      }
      else {
        const std::uint64_t    middle {a + ((b - a) / 2)};
        const chudnovsky_split left   {chudnovsky(a, middle)};
        const chudnovsky_split right  {chudnovsky(middle, b)};
        out.p = left.p * right.p;
        out.q = left.q * right.q;
        out.t = (right.q * left.t) + (left.p * right.t);
      }
      return out;
    }

    //! \brief A bound of `426880 · √10005 · q / t`, Chudnovsky's value of a partial sum `t / q`.
    //! \param[in] q,t The partial sum. \param[in] working The working precision. \param[in] upper Which bound.
    //! \return It.
    [[nodiscard]] constexpr bigfloat chudnovsky_value(const integer& q,
                                                      const integer& t,
                                                      std::size_t    working,
                                                      bool           upper)
    {
      const rounding_mode direction {toward(upper)};
      const bigfloat      root      {mul(bigfloat {integer {426880}}, sqrt(bigfloat {integer {10005}}, working, direction),
                                         working, direction)};
      return div(mul(root, exactly(q), working, direction), exactly(t), working, direction);
    }

    /*!
     * \brief A bracket of π by Chudnovsky's series, `π = 426880 · √10005 · Q / T`: the series alternates, so the sum
     *        lies between two consecutive partial sums.
     * \param[in] working The working precision. \return It.
     */
    [[nodiscard]] constexpr bracket pi_bracket(std::size_t working)
    {
      constexpr std::size_t  bits_per_term {47}; // log2(640320^3 / 1728), each term 14.18 digits
      const auto             terms         {static_cast<std::uint64_t>((working / bits_per_term) + 2)};
      const chudnovsky_split shorter       {chudnovsky(0, terms)};
      const chudnovsky_split last          {chudnovsky(terms, terms + 1)};
      const integer          longer_q      {shorter.q * last.q};
      const integer          longer_t      {(last.q * shorter.t) + (shorter.p * last.t)};
      // Each partial sum's quotient, bounded both ways; π lies between the two partial sums' values.
      bracket out                          {.lower = chudnovsky_value(shorter.q, shorter.t, working, false),
                                            .upper = chudnovsky_value(shorter.q, shorter.t, working, true)};
      const bigfloat second_lower          {chudnovsky_value(longer_q, longer_t, working, false)};
      const bigfloat second_upper          {chudnovsky_value(longer_q, longer_t, working, true)};
      if (second_lower < out.lower) {
        out.lower = second_lower;
      }
      if (out.upper < second_upper) {
        out.upper = second_upper;
      }
      return out;
    }

    /*!
     * \brief A bound of `exp(r)` for `|r| < 1`, in fixed point: `r / 2^s` by Taylor's series (positive terms; the
     *        upper bound stops at a term of 1 unit and adds it, past the tail, the terms' ratio being below 1/2), then
     *        squared `s` times; `exp(−r)` is `1 / exp(r)`, the bound reversed.
     * \param[in] r The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat exp_bound(const bigfloat& r,
                                               std::size_t     working,
                                               bool            upper)
    {
      if (r.is_zero()) {
        return bigfloat {integer {1}};
      }
      if (r.is_negative()) {
        return div(bigfloat {integer {1}}, exp_bound(-r, working, !upper), working, toward(upper));
      }
      // Halvings: r / 2^s below 2^−(√working / 2), so that the series and the squarings share the work; each
      // squaring doubles the error, which the point's 2s extra bits absorb.
      const std::int64_t target   {small(isqrt(integer {working})) / 2};
      std::int64_t       halvings {std::max<std::int64_t>(0, target + leading(r) + 1)};
      const std::int64_t scale    {signed_bits(working) + (2 * halvings) + guard_bits(working)};
      const auto         point    {static_cast<std::size_t>(scale)};
      const integer      argument {to_fixed(r, scale - halvings, upper)};
      const integer      unit     {integer {1} << point};
      integer            sum      {unit};
      integer            term     {unit};
      integer            index    {1};
      while (term > integer {1}) {
        term  = fixed_div(fixed_mul(term, argument, point, upper), index, upper);
        sum  += term;
        ++index;
      }
      if (upper) {
        sum += term;
      }
      for (; halvings > 0; --halvings) {
        sum = fixed_mul(sum, sum, point, upper);
      }
      return from_fixed(sum, scale);
    }

    //! \brief A bracket of `n · ln 2`, increasing in ln 2 when `n ≥ 0`, decreasing otherwise.
    //! \param[in] n The integer, exactly. \param[in] ln2 A bracket of ln 2. \param[in] working The precision.
    //! \return It.
    [[nodiscard]] constexpr bracket log_two_multiple(const bigfloat& n,
                                                     const bracket&  ln2,
                                                     std::size_t     working)
    {
      if (n.is_negative()) {
        return bracket {.lower = mul(n, ln2.upper, working, rounding_mode::toward_negative),
                        .upper = mul(n, ln2.lower, working, rounding_mode::toward_positive)};
      }
      return bracket {.lower = mul(n, ln2.lower, working, rounding_mode::toward_negative),
                      .upper = mul(n, ln2.upper, working, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `e^x = 2^k · e^r`, `r = x − k · ln 2`: r's bracket from ln 2's (`k · ln 2` increasing in
     *        ln 2 when `k ≥ 0`, decreasing otherwise), then `e^r`'s bounds at r's, the exponential being increasing.
     * \param[in] x The argument. \param[in] multiple `k`, exactly. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] constexpr bracket exp_bracket(const bigfloat& x,
                                                const bigfloat& multiple,
                                                std::size_t     working)
    {
      const std::size_t  wide  {working + multiple.precision() + 8};
      const bracket      times {log_two_multiple(multiple, log_two_bracket(wide), wide)};
      const bigfloat     low   {sub(x, times.upper, wide, rounding_mode::toward_negative)};
      const bigfloat     high  {sub(x, times.lower, wide, rounding_mode::toward_positive)};
      const std::int64_t shift {small(multiple.to_integer())};
      return bracket {.lower = times_power_of_two(exp_bound(low, working + 8, false), shift),
                      .upper = times_power_of_two(exp_bound(high, working + 8, true), shift)};
    }

    /*!
     * \brief A bracket of `ln x = e · ln 2 + 2 · atanh((y − 1) / (y + 1))`, `x = 2^e · y`: the quotient bounded both
     *        ways, atanh increasing, and `e · ln 2` bounded as `exp_bracket` bounds `k · ln 2`.
     * \param[in] below `y − 1`, exactly. \param[in] above `y + 1`, exactly. \param[in] count `e`, exactly.
     * \param[in] working The working precision.
     * \return It.
     */
    [[nodiscard]] constexpr bracket log_bracket(const bigfloat& below,
                                                const bigfloat& above,
                                                const bigfloat& count,
                                                std::size_t     working)
    {
      const std::size_t wide {working + 8};
      const bracket     z    {.lower = div(below, above, wide, rounding_mode::toward_negative),
                              .upper = div(below, above, wide, rounding_mode::toward_positive)};
      const bracket     half {atanh_bracket(z, wide)};
      bracket           out  {.lower = times_power_of_two(half.lower, 1), .upper = times_power_of_two(half.upper, 1)};
      if (!count.is_zero()) {
        const std::size_t wider {wide + 64};
        const bracket     times {log_two_multiple(count, log_two_bracket(wider), wider)};
        out.lower = add(out.lower, times.lower, wide, rounding_mode::toward_negative);
        out.upper = add(out.upper, times.upper, wide, rounding_mode::toward_positive);
      }
      return out;
    }

    //! \brief The functions that `ziv` rounds.
    enum class elementary : std::uint8_t
    {
      pi,      //!< π.
      log_two, //!< ln 2.
      exp,     //!< `e^x`, from `x` and `k`.
      log      //!< `ln x`, from `y − 1`, `y + 1` and `e`.
    };

    //! \brief A function and its reduced arguments, for `ziv`.
    struct elementary_call
    {
      elementary function {elementary::pi}; //!< The function.
      bigfloat   first;                     //!< `exp`: `x`; `log`: `y − 1`.
      bigfloat   second;                    //!< `exp`: `k`; `log`: `y + 1`.
      bigfloat   third;                     //!< `log`: `e`.
    };

    //! \brief The call's bracket at a working precision. \param[in] call The call. \param[in] working The precision.
    //! \return It.
    [[nodiscard]] constexpr bracket evaluate(const elementary_call& call,
                                             std::size_t            working)
    {
      if (call.function == elementary::pi) {
        return pi_bracket(working);
      }
      if (call.function == elementary::log_two) {
        return log_two_bracket(working);
      }
      if (call.function == elementary::exp) {
        return exp_bracket(call.first, call.second, working);
      }
      return log_bracket(call.first, call.second, call.third, working);
    }

    /*!
     * \brief The correctly rounded value of a call, from brackets at growing working precisions (Ziv's strategy):
     *        the working precision starts 16 bits past the result's and grows by half until both bounds round alike.
     * \param[in] call The call. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return The value rounded.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] constexpr bigfloat ziv(const elementary_call& call,
                                         std::size_t            precision,
                                         rounding_mode          mode)
    {
      constexpr std::size_t   guard   {16};
      std::size_t             working {checked_precision(precision) + guard};
      std::optional<bigfloat> found;
      while (!found.has_value()) {
        const bracket  bounds {evaluate(call, working)};
        const bigfloat lower  {round(bounds.lower, precision, mode)};
        if (lower == round(bounds.upper, precision, mode)) {
          found = lower;
        }
        working += working / 2;
      }
      return std::move(found).value();
    }
  } // namespace detail

  /*!
   * \brief π, correctly rounded.
   * \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   */
  [[nodiscard]] constexpr bigfloat pi(std::size_t   precision = default_precision,
                                      rounding_mode mode      = rounding_mode::nearest_even)
  {
    const detail::elementary_call call {.function = detail::elementary::pi, .first = {}, .second = {}, .third = {}};
    return detail::ziv(call, precision, mode);
  }

  /*!
   * \brief ln 2, correctly rounded.
   * \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   */
  [[nodiscard]] constexpr bigfloat log_two(std::size_t   precision = default_precision,
                                           rounding_mode mode      = rounding_mode::nearest_even)
  {
    const detail::elementary_call call {.function = detail::elementary::log_two, .first = {}, .second = {}, .third = {}};
    return detail::ziv(call, precision, mode);
  }

  /*!
   * \brief The exponential, correctly rounded: NaN for NaN, +∞ for +∞, +0 for −∞, exactly 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `e^x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond ±2^61.
   */
  [[nodiscard]] constexpr bigfloat exp(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode = rounding_mode::nearest_even)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite() && x.is_negative()) {
      return bigfloat::zero(false, precision);
    }
    if (x.is_infinite()) {
      return bigfloat::infinity(false, precision);
    }
    if (x.is_zero()) {
      return bigfloat {integer {1}, precision};
    }
    const std::int64_t lead {detail::leading(x)};
    if (lead < -detail::signed_bits(precision) - 3) {
      // e^x = 1 + x + x²/2 + …, the terms past x too small to move 1 + x across a rounding boundary.
      return add(bigfloat {integer {1}}, x, precision, mode);
    }
    if (lead >= 62) { // |x| ≥ 2^62: e^x past 2^(2^61), or below its inverse
      throw std::range_error {"exp: the result's exponent is beyond 2^61"};
    }
    // x = k · ln 2 + r, k the nearest integer to x / ln 2, so |r| ≲ ln 2 / 2.
    const integer k {div(x, detail::log_two_bracket(64).lower, 64).to_integer()};
    return detail::ziv(detail::elementary_call {.function = detail::elementary::exp,
                                                .first    = x,
                                                .second   = detail::exactly(k), .third = {}},
                       precision, mode);
  }

  /*!
   * \brief The natural logarithm, correctly rounded: NaN for NaN and below zero, −∞ for ±0, +∞ for +∞, +0 for 1.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `ln x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   */
  [[nodiscard]] constexpr bigfloat log(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode = rounding_mode::nearest_even)
  {
    if (x.is_nan() || (x.is_negative() && !x.is_zero())) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat::infinity(true, precision);
    }
    if (x.is_infinite()) {
      return bigfloat::infinity(false, precision);
    }
    if (x == bigfloat {integer {1}}) {
      return bigfloat::zero(false, precision);
    }
    // x = 2^e · y, y in [3/4, 3/2), so that (y − 1) / (y + 1) lies in [−1/7, 1/5].
    std::int64_t e {detail::leading(x)};
    bigfloat     y {detail::times_power_of_two(x, -e)};
    if (!(y < bigfloat::from_parts(integer {3}, -1))) {
      ++e;
      y = detail::times_power_of_two(y, -1);
    }
    const std::size_t exact {y.mantissa().bit_length() + 2};
    return detail::ziv(detail::elementary_call {.function = detail::elementary::log,
                                                .first    = sub(y, bigfloat {integer {1}}, exact),
                                                .second   = add(y, bigfloat {integer {1}}, exact),
                                                .third    = detail::exactly(integer {e})},
                       precision, mode);
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_FUNCTIONS_HPP
