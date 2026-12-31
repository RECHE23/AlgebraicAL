/*!
 * \file algebraical/real/functions.hpp
 * \brief The elementary functions of `bigfloat`, correctly rounded: the constants π and ln 2, `exp`, `log`, `sin`,
 *        `cos`, `tan`, `atan`, `asin`, `acos`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh` and `atanh`.
 *
 * Each result is the exact value rounded once, in any of the modes. Each function computes a bracket, a lower and an
 * upper bound of the exact value, at a working precision: every operation of the bracket is rounded toward the bound
 * it serves (down for the lower, up for the upper), a truncated series is completed by a bound of its tail, and the
 * functions are applied where they are monotonic, so the bracket is proven. When both bounds round to the same value,
 * that is the exact value's rounding (rounding is monotonic); otherwise the working precision grows by half and the
 * bracket is computed again (Ziv's strategy). The loop ends because the values are transcendental: `exp(x)` for a
 * nonzero `x` and `log(x)` for an `x` other than 1 are not rational (Lindemann), so they are not a rounding boundary,
 * and the exact cases (`exp(0)`, `log(1)`) are answered before it. The same theorem covers the others, each built from
 * `exp` and `log` of an algebraic value: `sin`, `cos`, `tan`, `sinh`, `cosh` and `tanh` of a nonzero dyadic `x`, and
 * `asin`, `acos`, `atan`, `asinh`, `acosh` and `atanh` of an `x` other than their exact points (0 for `asin`, `atan`,
 * `asinh` and `atanh`; 1 for `acos` and `acosh`), are transcendental, and those exact points are answered first too. A tiny argument, where the value
 * is `x` plus or minus far less than a unit, is settled without the loop (see `tiny_on_grid`).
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

#include "../core/size.hpp"
#include "../core/stop.hpp"
#include "../integer/integer.hpp"
#include "value.hpp"

namespace algebraical::real {
  //! \brief The largest leading-bit position of a trigonometric function's argument: reducing it modulo π/2 takes π
  //! to about as many bits; past it, `std::range_error`.
  inline constexpr std::int64_t trigonometric_limit {static_cast<std::int64_t>(std::uint64_t {1} << 24U)};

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
        return m << algebraical::detail::checked_size(shift);
      }
      // The mantissa is odd: a shift to the right drops a nonzero part, so the upper bound is one unit more.
      integer kept {m >> algebraical::detail::checked_size(-shift)};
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
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat atanh_bound(const bigfloat& z,
                                                 std::size_t     working,
                                                 bool            upper,
                                                 stop_flag       stop = nullptr)
    {
      if (z.is_zero()) {
        return z;
      }
      const std::int64_t scale  {signed_bits(working) + guard_bits(working) - leading(z)};
      const auto         point  {algebraical::detail::checked_size(scale)};
      const integer      square {fixed_mul(to_fixed(z, scale, upper), to_fixed(z, scale, upper), point, upper)};
      integer            power  {to_fixed(z, scale, upper)};
      integer            sum    {};
      integer            odd    {1};
      while (power > integer {1}) {
        algebraical::detail::throw_if_stopped(stop);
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
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket atanh_bracket(const bracket& z,
                                                  std::size_t    working,
                                                  stop_flag      stop = nullptr)
    {
      // atanh is odd and increasing: a bound of a negative argument is the opposite bound of its opposite.
      bracket out {.lower = atanh_bound(z.lower, working, false, stop), .upper = atanh_bound(z.upper, working, true, stop)};
      if (z.lower.is_negative()) {
        out.lower = -atanh_bound(-z.lower, working, true, stop);
      }
      if (z.upper.is_negative()) {
        out.upper = -atanh_bound(-z.upper, working, false, stop);
      }
      return out;
    }

    //! \brief Two integer bounds of a value in fixed point.
    struct fixed_bounds
    {
      integer lower; //!< The lower bound.
      integer upper; //!< The upper bound.
    };

    /*!
     * \brief Bounds of `atanh(1/q) · 2^scale = Σ 2^scale / ((2k + 1) · q^(2k + 1))` for an integer `q ≥ 2`: each
     *        power `⌊2^scale / q^(2k + 1)⌋` exact (a floor of a floor is the floor of the quotient), each term's floor
     *        losing less than a unit, and the tail, once the powers vanish, below two units; one sum for both.
     * \param[in] q The integer. \param[in] scale The point. \return Them.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr fixed_bounds atanh_inverse(std::uint64_t q,
                                                       std::size_t   scale,
                                                       stop_flag     stop = nullptr)
    {
      const integer divisor {q};
      const integer square  {divisor * divisor};
      integer       power   {(integer {1} << scale) / divisor};
      integer       sum     {};
      integer       odd     {1};
      integer       terms   {};
      while (!power.is_zero()) {
        algebraical::detail::throw_if_stopped(stop);
        sum   += power / odd;
        power /= square;
        odd   += integer {2};
        ++terms;
      }
      integer slack {(terms * integer {2}) + integer {2}};
      slack                      += sum;
      return fixed_bounds {.lower = std::move(sum), .upper = std::move(slack)};
    }

    //! \brief A bracket of ln 2 = 18 · atanh(1/26) − 2 · atanh(1/4801) + 8 · atanh(1/8749), in fixed point.
    //! \param[in] working The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket log_two_bracket(std::size_t working,
                                                    stop_flag   stop = nullptr)
    {
      const std::size_t  scale {working + static_cast<std::size_t>(guard_bits(working))};
      const fixed_bounds a     {atanh_inverse(26, scale, stop)};
      const fixed_bounds b     {atanh_inverse(4801, scale, stop)};
      const fixed_bounds c     {atanh_inverse(8749, scale, stop)};
      return bracket {.lower = from_fixed((integer {18} *a.lower) - (integer {2} *b.upper) + (integer {8} *c.lower),
                                          signed_bits(scale)),
                      .upper = from_fixed((integer {18} *a.upper) - (integer {2} *b.lower) + (integer {8} *c.upper),
                                          signed_bits(scale))};
    }

    //! \brief The binary splitting of Chudnovsky's series over the terms `[a, b)`.
    struct chudnovsky_split
    {
      integer p; //!< The product of the terms' numerators' ratios.
      integer q; //!< The product of their denominators' ratios.
      integer t; //!< The partial sum, scaled.
    };

    //! \brief The terms `[a, b)` of Chudnovsky's series. \param[in] a,b The range, `a < b`. \return Their split.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr chudnovsky_split chudnovsky(std::uint64_t a,
                                                        std::uint64_t b,
                                                        stop_flag     stop = nullptr)
    {
      algebraical::detail::throw_if_stopped(stop);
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
        const chudnovsky_split left   {chudnovsky(a, middle, stop)};
        const chudnovsky_split right  {chudnovsky(middle, b, stop)};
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
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket pi_bracket(std::size_t working,
                                               stop_flag   stop = nullptr)
    {
      constexpr std::size_t  bits_per_term {47}; // log2(640320^3 / 1728), each term 14.18 digits
      const auto             terms         {static_cast<std::uint64_t>((working / bits_per_term) + 2)};
      const chudnovsky_split shorter       {chudnovsky(0, terms, stop)};
      const chudnovsky_split last          {chudnovsky(terms, terms + 1, stop)};
      algebraical::detail::throw_if_stopped(stop);
      const integer longer_q               {shorter.q * last.q};
      const integer longer_t               {(last.q * shorter.t) + (shorter.p * last.t)};
      // π lies between the two partial sums' values. The last term has the sign (−1)^terms; when it adds to T, the
      // longer sum is the larger T and the smaller value: q_s · t_l − q_l · t_s = q_s · p_s · t_last, p and q positive.
      // Each value is a square root, a product and a quotient of `working` bits: polled between them.
      // No `?:` between the two sums: MSVC evaluates it wrongly during compilation.
      algebraical::detail::throw_if_stopped(stop);
      if (last.t.is_negative()) {
        const bigfloat lower {chudnovsky_value(shorter.q, shorter.t, working, false)};
        algebraical::detail::throw_if_stopped(stop);
        return bracket {.lower = lower, .upper = chudnovsky_value(longer_q, longer_t, working, true)};
      }
      const bigfloat lower {chudnovsky_value(longer_q, longer_t, working, false)};
      algebraical::detail::throw_if_stopped(stop);
      return bracket {.lower = lower, .upper = chudnovsky_value(shorter.q, shorter.t, working, true)};
    }

    /*!
     * \brief A bound of `exp(r)` for `|r| < 1`, in fixed point: `r / 2^s` by Taylor's series (positive terms; the
     *        upper bound stops at a term of 1 unit and adds it, past the tail, the terms' ratio being below 1/2), then
     *        squared `s` times; `exp(−r)` is `1 / exp(r)`, the bound reversed.
     * \param[in] r The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat exp_bound(const bigfloat& r,
                                               std::size_t     working,
                                               bool            upper,
                                               stop_flag       stop = nullptr)
    {
      if (r.is_zero()) {
        return bigfloat {integer {1}};
      }
      if (r.is_negative()) {
        return div(bigfloat {integer {1}}, exp_bound(-r, working, !upper, stop), working, toward(upper));
      }
      // Halvings: r / 2^s below 2^−(√working / 2), so that the series and the squarings share the work; each
      // squaring doubles the error, which the point's 2s extra bits absorb.
      const std::int64_t target   {small(isqrt(integer {working})) / 2};
      std::int64_t       halvings {std::max<std::int64_t>(0, target + leading(r) + 1)};
      const std::int64_t scale    {signed_bits(working) + (2 * halvings) + guard_bits(working)};
      const auto         point    {algebraical::detail::checked_size(scale)};
      const integer      argument {to_fixed(r, scale - halvings, upper)};
      const integer      unit     {integer {1} << point};
      integer            sum      {unit};
      integer            term     {unit};
      integer            index    {1};
      while (term > integer {1}) {
        algebraical::detail::throw_if_stopped(stop);
        term  = fixed_div(fixed_mul(term, argument, point, upper), index, upper);
        sum  += term;
        ++index;
      }
      if (upper) {
        sum += term;
      }
      for (; halvings > 0; --halvings) {
        algebraical::detail::throw_if_stopped(stop);
        sum = fixed_mul(sum, sum, point, upper);
      }
      return from_fixed(sum, scale);
    }

    //! \brief A bracket of `n · c` for a positive constant `c` (ln 2, π/2): increasing in `c` when `n ≥ 0`,
    //! decreasing otherwise. \param[in] n The integer, exactly. \param[in] c A bracket of the constant.
    //! \param[in] working The precision. \return It.
    [[nodiscard]] constexpr bracket multiple_of(const bigfloat& n,
                                                const bracket&  c,
                                                std::size_t     working)
    {
      if (n.is_negative()) {
        return bracket {.lower = mul(n, c.upper, working, rounding_mode::toward_negative),
                        .upper = mul(n, c.lower, working, rounding_mode::toward_positive)};
      }
      return bracket {.lower = mul(n, c.lower, working, rounding_mode::toward_negative),
                      .upper = mul(n, c.upper, working, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `e^x = 2^k · e^r`, `r = x − k · ln 2`: r's bracket from ln 2's (`k · ln 2` increasing in
     *        ln 2 when `k ≥ 0`, decreasing otherwise), then `e^r`'s bounds at r's, the exponential being increasing.
     * \param[in] x The argument. \param[in] multiple `k`, exactly. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket exp_bracket(const bigfloat& x,
                                                const bigfloat& multiple,
                                                std::size_t     working,
                                                stop_flag       stop = nullptr)
    {
      const std::size_t  wide  {working + multiple.precision() + 8};
      const bracket      times {multiple_of(multiple, log_two_bracket(wide, stop), wide)};
      const bigfloat     low   {sub(x, times.upper, wide, rounding_mode::toward_negative)};
      const bigfloat     high  {sub(x, times.lower, wide, rounding_mode::toward_positive)};
      const std::int64_t shift {small(multiple.to_integer())};
      return bracket {.lower = times_power_of_two(exp_bound(low, working + 8, false, stop), shift),
                      .upper = times_power_of_two(exp_bound(high, working + 8, true, stop), shift)};
    }

    /*!
     * \brief A bracket of `ln x = e · ln 2 + 2^(s + 1) · atanh(z)`, `x = 2^e · y`, `z = (w − 1) / (w + 1)` for
     *        `w = y^(1/2^s)`, from a bracket of `y` (exact bounds of `y − 1` and `y + 1`), `z` increasing in `y`.
     *        Unless `y` is near 1, `s` square roots (rounded toward each bound, the root being increasing) shrink `z`
     *        by `2^s`, so that the series needs fewer terms, and `z = 1 − 2 / (w + 1)`, increasing in `w`, is bounded
     *        from `w`'s bounds, at a precision past the cancellation of `w − 1`. Near 1 (`s = 0`), `z` is the quotient
     *        of the exact `y − 1` and `y + 1`. atanh is increasing, and `e · ln 2` is bounded as `exp_bracket` bounds
     *        `k · ln 2`.
     * \param[in] below   `y − 1`'s bounds, exactly, of one sign.
     * \param[in] above   `y + 1`'s bounds, exactly.
     * \param[in] count   `e`, exactly.
     * \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket log_bracket(const bracket&  below,
                                                const bracket&  above,
                                                const bigfloat& count,
                                                std::size_t     working,
                                                stop_flag       stop = nullptr)
    {
      const std::size_t  wide     {working + 8};
      const std::int64_t target   {small(isqrt(integer {working})) / 4};
      const std::int64_t halvings {std::max<std::int64_t>(0, target + leading(below.lower))};
      bracket            z        {.lower = div(below.lower, above.lower, wide, rounding_mode::toward_negative),
                                   .upper = div(below.upper, above.upper, wide, rounding_mode::toward_positive)};
      if (halvings > 0) {
        const bigfloat    one        {integer {1}};
        const bigfloat    two        {integer {2}};
        const std::size_t inner      {wide + algebraical::detail::checked_size(halvings + target) + 16};
        bigfloat          root_lower {sub(above.lower, one, above.lower.mantissa().bit_length() + 2)};
        bigfloat          root_upper {sub(above.upper, one, above.upper.mantissa().bit_length() + 2)};
        for (std::int64_t step {0}; step < halvings; ++step) {
          algebraical::detail::throw_if_stopped(stop);
          root_lower = sqrt(root_lower, inner, rounding_mode::toward_negative);
          root_upper = sqrt(root_upper, inner, rounding_mode::toward_positive);
        }
        z.lower = sub(one, div(two, add(root_lower, one, inner, rounding_mode::toward_negative), inner,
                               rounding_mode::toward_positive), inner, rounding_mode::toward_negative);
        z.upper = sub(one, div(two, add(root_upper, one, inner, rounding_mode::toward_positive), inner,
                               rounding_mode::toward_negative), inner, rounding_mode::toward_positive);
      }
      const bracket half {atanh_bracket(z, wide, stop)};
      bracket       out  {.lower = times_power_of_two(half.lower, halvings + 1),
                          .upper = times_power_of_two(half.upper, halvings + 1)};
      if (!count.is_zero()) {
        const std::size_t wider {wide + 64};
        const bracket     times {multiple_of(count, log_two_bracket(wider, stop), wider)};
        out.lower = add(out.lower, times.lower, wide, rounding_mode::toward_negative);
        out.upper = add(out.upper, times.upper, wide, rounding_mode::toward_positive);
      }
      return out;
    }

    //! \brief The opposite of a bracket. \param[in] b The bracket. \return `[−upper, −lower]`.
    [[nodiscard]] constexpr bracket negated(const bracket& b)
    {
      return bracket {.lower = -b.upper, .upper = -b.lower};
    }

    //! \brief A bracket of π/2. \param[in] working The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket half_pi_bracket(std::size_t working,
                                                    stop_flag   stop = nullptr)
    {
      const bracket pi {pi_bracket(working, stop)};
      return bracket {.lower = times_power_of_two(pi.lower, -1), .upper = times_power_of_two(pi.upper, -1)};
    }

    /*!
     * \brief A bracket of an alternating series `t₀ − t₁ + t₂ − …` in fixed point, its terms decreasing: each term's
     *        bounds from the previous ones' times `square / ((n)(n + 1))` (or, for `atan`, `square · n / (n + 2)` on
     *        the powers), and the tail, below the first term left out, added on both sides.
     * \param[in] lower,upper The first term's bounds. \param[in] square_lower,square_upper The ratio's numerator.
     * \param[in] first The first `n`. \param[in] factorial Whether the ratio divides by `n (n + 1)` (sin, cos) or
     *            the powers by `n` (atan). \param[in] point The point.
     * \return The sum's bracket, in fixed point.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr std::pair<integer, integer> alternating(integer        lower,
                                                                    integer        upper,
                                                                    const integer& square_lower,
                                                                    const integer& square_upper,
                                                                    std::uint64_t  first,
                                                                    bool           factorial,
                                                                    std::size_t    point,
                                                                    stop_flag      stop = nullptr)
    {
      integer       sum_lower  {};
      integer       sum_upper  {};
      bool          negative   {false};
      std::uint64_t n          {first};
      integer       term_lower {lower};
      integer       term_upper {upper};
      while (term_upper > integer {1}) {
        algebraical::detail::throw_if_stopped(stop);
        if (negative) {
          sum_lower -= term_upper;
          sum_upper -= term_lower;
        }
        else {
          sum_lower += term_lower;
          sum_upper += term_upper;
        }
        negative = !negative;
        if (factorial) {
          const integer divisor {integer {n} *integer {n + 1}};
          lower      = fixed_div(fixed_mul(lower, square_lower, point, false), divisor, false);
          upper      = fixed_div(fixed_mul(upper, square_upper, point, true), divisor, true);
          term_lower = lower;
          term_upper = upper;
        }
        else { // the powers t^(2k + 1), each term a power over its odd exponent
          lower      = fixed_mul(lower, square_lower, point, false);
          upper      = fixed_mul(upper, square_upper, point, true);
          term_lower = fixed_div(lower, integer {n}, false);
          term_upper = fixed_div(upper, integer {n}, true);
        }
        n += 2;
      }
      return {sum_lower - term_upper, sum_upper + term_upper};
    }

    //! \brief `√(v / 2^point)` in fixed point at the point, `v ≥ 0` at twice it, rounded toward the bound.
    //! \param[in] v The radicand. \param[in] upper Which bound. \return It.
    [[nodiscard]] constexpr integer fixed_sqrt(const integer& v,
                                               bool           upper)
    {
      const root_remainder root {isqrt_rem(v)};
      integer              out  {root.root};
      if (upper && !root.remainder.is_zero()) {
        ++out;
      }
      return out;
    }

    /*!
     * \brief Brackets of `sin(a)` and `cos(a)` for `0 ≤ a < 1`, in fixed point: `t = 1 − cos(a / 2^k)` by its
     *        alternating series `θ²/2 − θ⁴/24 + …`, doubled `k` times by `t ↦ 2t (2 − t)` (increasing on `[0, 1]`, and
     *        exact in relative terms near 0, where `1 − cos` would cancel), then `cos a = 1 − t` and
     *        `sin a = √(t (2 − t))`, both monotonic in `t`.
     * \param[in] a The argument. \param[in] working The working precision.
     * \return `{sin, cos}`.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr std::pair<bracket, bracket> sine_cosine_at(const bigfloat& a,
                                                                       std::size_t     working,
                                                                       stop_flag       stop = nullptr)
    {
      const bigfloat one {integer {1}};
      if (a.is_zero()) {
        return {bracket {.lower = a, .upper = a}, bracket {.lower = one, .upper = one}};
      }
      const std::int64_t target       {small(isqrt(integer {working})) / 2};
      const std::int64_t halvings     {std::max<std::int64_t>(0, target + leading(a) + 1)};
      const std::int64_t scale        {signed_bits(working) + guard_bits(working) + (2 * halvings) + 2 - (2 * leading(a))};
      const auto         point        {algebraical::detail::checked_size(scale)};
      const integer      lower        {to_fixed(a, scale - halvings, false)};
      const integer      upper        {to_fixed(a, scale - halvings, true)};
      const integer      square_lower {fixed_mul(lower, lower, point, false)};
      const integer      square_upper {fixed_mul(upper, upper, point, true)};
      auto [t_lower, t_upper] {alternating(fixed_div(square_lower, integer {2}, false),
                                           fixed_div(square_upper, integer {2}, true), square_lower, square_upper, 3,
                                           true, point, stop)};
      for (std::int64_t step {0}; step < halvings; ++step) { // 2t(2 − t) = 4t − 2t², the square rounded away
        algebraical::detail::throw_if_stopped(stop);
        t_lower = (t_lower * integer {4}) - (fixed_mul(t_lower, t_lower, point, true) * integer {2});
        t_upper = (t_upper * integer {4}) - (fixed_mul(t_upper, t_upper, point, false) * integer {2});
      }
      const integer unit   {integer {1} << point};
      const integer two    {unit * integer {2}};
      const bracket cosine {.lower   = from_fixed(unit - t_upper, scale), .upper = from_fixed(unit - t_lower, scale)};
      const bracket sine   {.lower   = from_fixed(fixed_sqrt(t_lower * (two - t_lower), false), scale),
                            .upper = from_fixed(fixed_sqrt(t_upper * (two - t_upper), true), scale)};
      return {sine, cosine};
    }

    /*!
     * \brief Brackets of `sin(r)` and `cos(r)` over a bracket of `|r| < 1`: sin is increasing there and odd; cos
     *        decreases with `|r|`, and is at most 1 when `r`'s bracket holds 0.
     * \param[in] r The argument's bracket. \param[in] working The working precision.
     * \return `{sin, cos}`.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr std::pair<bracket, bracket> sine_cosine_over(const bracket& r,
                                                                         std::size_t    working,
                                                                         stop_flag      stop = nullptr)
    {
      const bool negative_lower  {r.lower.is_negative()};
      const bool negative_upper  {r.upper.is_negative()};
      bigfloat   magnitude_lower {r.lower};
      bigfloat   magnitude_upper {r.upper};
      if (negative_lower) {
        magnitude_lower = -r.lower;
      }
      if (negative_upper) {
        magnitude_upper = -r.upper;
      }
      const auto [sine_l, cosine_l] {sine_cosine_at(magnitude_lower, working, stop)};
      const auto [sine_u, cosine_u] {sine_cosine_at(magnitude_upper, working, stop)};
      bracket    sine {.lower = sine_l.lower, .upper = sine_u.upper};
      if (negative_lower) {
        sine.lower = -sine_l.upper;
      }
      if (negative_upper) {
        sine.upper = -sine_u.lower;
      }
      // cos at the end nearer 0 bounds it above, at the farther below.
      bracket cosine {.lower = cosine_u.lower, .upper = cosine_l.upper};
      if (negative_upper) {
        cosine = bracket {.lower = cosine_l.lower, .upper = cosine_u.upper};
      }
      else if (negative_lower) {
        cosine.upper = bigfloat {integer {1}};
        if (cosine_l.lower < cosine.lower) {
          cosine.lower = cosine_l.lower;
        }
      }
      return {sine, cosine};
    }

    /*!
     * \brief Brackets of `sin(x)` and `cos(x)`, from `x = k · π/2 + r` (r's bracket from π/2's, as `exp_bracket`
     *        has it from ln 2's) and the quadrant `k mod 4`: `(sin, cos)(x)` is `(sin r, cos r)`, `(cos r, −sin r)`,
     *        `(−sin r, −cos r)` or `(−cos r, sin r)`.
     * \param[in] x The argument. \param[in] multiple `k`, exactly. \param[in] quadrant `k mod 4`, exactly.
     * \param[in] working The working precision.
     * \return `{sin, cos}`.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr std::pair<bracket, bracket> sine_cosine(const bigfloat& x,
                                                                    const bigfloat& multiple,
                                                                    const bigfloat& quadrant,
                                                                    std::size_t     working,
                                                                    stop_flag       stop = nullptr)
    {
      const std::size_t wide    {working + multiple.precision() + 8};
      const bracket     times   {multiple_of(multiple, half_pi_bracket(wide, stop), wide)};
      const bracket     r       {.lower = sub(x, times.upper, wide, rounding_mode::toward_negative),
                                 .upper = sub(x, times.lower, wide, rounding_mode::toward_positive)};
      const auto [sine, cosine] {sine_cosine_over(r, working + 8, stop)};
      const std::int64_t q      {small(quadrant.to_integer())};
      if (q == 1) {
        return {cosine, negated(sine)};
      }
      if (q == 2) {
        return {negated(sine), negated(cosine)};
      }
      if (q == 3) {
        return {negated(cosine), sine};
      }
      return {sine, cosine};
    }

    /*!
     * \brief A bracket of `n / d`: unbounded when `d`'s bracket holds 0 (Ziv's loop then retries), otherwise each
     *        bound the quotient of the right ends, a negative divisor reduced to a positive one.
     * \param[in] n,d The brackets. \param[in] working The working precision. \return It.
     */
    [[nodiscard]] constexpr bracket quotient(const bracket& n,
                                             const bracket& d,
                                             std::size_t    working)
    {
      if (!d.lower.is_negative() && !d.lower.is_zero()) { // then d.upper ≥ d.lower > 0
        // d > 0: a nonnegative bound is largest over the smaller divisor, a negative one over the larger.
        bigfloat lower_divisor {d.lower};
        if (!n.lower.is_negative()) {
          lower_divisor = d.upper;
        }
        bigfloat upper_divisor {d.upper};
        if (!n.upper.is_negative()) {
          upper_divisor = d.lower;
        }
        return bracket {.lower = div(n.lower, lower_divisor, working, rounding_mode::toward_negative),
                        .upper = div(n.upper, upper_divisor, working, rounding_mode::toward_positive)};
      }
      if (d.upper.is_negative()) {
        return quotient(negated(n), negated(d), working);
      }
      return bracket {.lower = bigfloat::infinity(true), .upper = bigfloat::infinity(false)};
    }

    /*!
     * \brief A bound of `atan(u)` for `0 ≤ u ≤ 1`, in fixed point: `u` halved `s` times by `t ↦ t / (1 + √(1 + t²))`
     *        (increasing in `t`; its numerator rounded toward the bound and its denominator away), the alternating
     *        series `t − t³/3 + …` of the result, then `2^s` times it.
     * \param[in] u The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat atan_bound(const bigfloat& u,
                                                std::size_t     working,
                                                bool            upper,
                                                stop_flag       stop = nullptr)
    {
      if (u.is_zero()) {
        return u;
      }
      if (leading(u) < -signed_bits(working) - 8) {
        // u − u³/3 < atan u < u, u²/3 < 2^(−2 working − 16): u itself, or u less a unit of its working last place.
        if (upper) {
          return u;
        }
        return sub(u, times_power_of_two(u, -signed_bits(working) - 8), working, rounding_mode::toward_negative);
      }
      const std::int64_t target   {small(isqrt(integer {working})) / 4};
      const std::int64_t halvings {std::max<std::int64_t>(0, target + leading(u) + 1)};
      const std::int64_t scale    {signed_bits(working) + guard_bits(working) + halvings + 2 - leading(u)};
      const auto         point    {algebraical::detail::checked_size(scale)};
      const integer      unit     {integer {1} << point};
      integer            t        {to_fixed(u, scale, upper)};
      for (std::int64_t step {0}; step < halvings; ++step) {
        algebraical::detail::throw_if_stopped(stop);
        const integer denominator {unit + fixed_sqrt((unit << point) + (t * t), !upper)};
        t = fixed_div(t << point, denominator, upper);
      }
      const auto [low, high] {alternating(t, t, fixed_mul(t, t, point, false), fixed_mul(t, t, point, true), 3, false,
                                          point, stop)};
      if (upper) {
        return times_power_of_two(from_fixed(high, scale), halvings);
      }
      return times_power_of_two(from_fixed(low, scale), halvings);
    }

    //! \brief A bracket's bound. \param[in] b The bracket. \param[in] upper Which bound. \return It.
    [[nodiscard]] constexpr bigfloat bound(const bracket& b,
                                           bool           upper)
    {
      if (upper) {
        return b.upper;
      }
      return b.lower;
    }

    /*!
     * \brief A bound of `atan(v)` for `v ≥ 0`: `atan_bound` up to 1, `π/2 − atan(1/v)` past it (atan(1/v) decreasing
     *        in `v`), π/2 at +∞.
     * \param[in] v The argument. \param[in] half A bracket of π/2 at `working + 8` bits, needed past 1.
     * \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat atan_endpoint(const bigfloat& v,
                                                   const bracket&  half,
                                                   std::size_t     working,
                                                   bool            upper,
                                                   stop_flag       stop = nullptr)
    {
      const bigfloat one {integer {1}};
      if (!(one < v)) {
        return atan_bound(v, working, upper, stop);
      }
      if (v.is_infinite()) {
        return bound(half, upper);
      }
      const std::size_t wide    {working + 8};
      const bigfloat    inverse {div(one, v, wide, toward(!upper))};
      return sub(bound(half, upper), atan_bound(inverse, wide, !upper, stop), wide, toward(upper));
    }

    //! \brief A bracket of `atan(u)` from one of `u` that does not straddle 0: atan is odd and increasing; π/2 is
    //! bracketed once, when a bound passes 1. \param[in] u The argument's bracket. \param[in] working The working
    //! precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket atan_over(const bracket& u,
                                              std::size_t    working,
                                              stop_flag      stop = nullptr)
    {
      if (u.lower.is_negative()) {
        return negated(atan_over(negated(u), working, stop));
      }
      bracket half {};
      if (bigfloat {integer {1}} < u.upper) {
        half = half_pi_bracket(working + 8, stop);
      }
      return bracket {.lower = atan_endpoint(u.lower, half, working, false, stop),
                      .upper = atan_endpoint(u.upper, half, working, true, stop)};
    }

    /*!
     * \brief `1 − x²` for `0 ≤ x ≤ 1`, as `(1 − x)(1 + x)`, free of cancellation, bounded each way; exactly +0 at 1
     *        (where `1 − x` rounded downward would be −0).
     * \param[in] x The argument. \param[in] wide The precision.
     * \return It.
     */
    [[nodiscard]] constexpr bracket one_minus_square(const bigfloat& x,
                                                     std::size_t     wide)
    {
      const bigfloat one {integer {1}};
      if (x == one) {
        return bracket {.lower = bigfloat {}, .upper = bigfloat {}};
      }
      return bracket {.lower = mul(sub(one, x, wide, rounding_mode::toward_negative),
                                   add(one, x, wide, rounding_mode::toward_negative), wide,
                                   rounding_mode::toward_negative),
                      .upper = mul(sub(one, x, wide, rounding_mode::toward_positive),
                                   add(one, x, wide, rounding_mode::toward_positive), wide,
                                   rounding_mode::toward_positive)};
    }

    //! \brief A bracket of `asin(x) = atan(x / √(1 − x²))` for `0 < |x| ≤ 1` (odd; the quotient decreasing in
    //! `1 − x²`, +∞ at 1). \param[in] x The argument. \param[in] working The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket asin_bracket(const bigfloat& x,
                                                 std::size_t     working,
                                                 stop_flag       stop = nullptr)
    {
      if (x.is_negative()) {
        return negated(asin_bracket(-x, working, stop));
      }
      const std::size_t wide {working + 8};
      const bracket     c    {one_minus_square(x, wide)};
      const bracket     u    {.lower = div(x, sqrt(c.upper, wide, rounding_mode::toward_positive), wide,
                                           rounding_mode::toward_negative),
                              .upper = div(x, sqrt(c.lower, wide, rounding_mode::toward_negative), wide,
                                           rounding_mode::toward_positive)};
      return atan_over(u, working, stop);
    }

    /*!
     * \brief A bracket of `acos(x)` for `|x| ≤ 1`, `x ≠ 1`: π/2 at 0, `atan(√(1 − x²) / x)` above (increasing in
     *        `1 − x²`, free of cancellation near 1), `π − acos(|x|)` below.
     * \param[in] x The argument. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket acos_bracket(const bigfloat& x,
                                                 std::size_t     working,
                                                 stop_flag       stop = nullptr)
    {
      const std::size_t wide {working + 8};
      if (x.is_zero()) {
        return half_pi_bracket(wide, stop);
      }
      bigfloat magnitude {x};
      if (x.is_negative()) {
        magnitude = -x;
      }
      const bracket  c         {one_minus_square(magnitude, wide)};
      const bracket  w         {.lower = div(sqrt(c.lower, wide, rounding_mode::toward_negative), magnitude, wide,
                                             rounding_mode::toward_negative),
                                .upper = div(sqrt(c.upper, wide, rounding_mode::toward_positive), magnitude, wide,
                                             rounding_mode::toward_positive)};
      if (!x.is_negative()) {
        return atan_over(w, working, stop);
      }
      const bracket angle {atan_over(w, working, stop)};
      const bracket half  {half_pi_bracket(wide, stop)};
      return bracket {.lower = sub(times_power_of_two(half.lower, 1), angle.upper, wide, rounding_mode::toward_negative),
                      .upper = sub(times_power_of_two(half.upper, 1), angle.lower, wide, rounding_mode::toward_positive)};
    }

    //! \brief The functions that `ziv` rounds.
    enum class elementary : std::uint8_t
    {
      pi,      //!< π.
      log_two, //!< ln 2.
      exp,     //!< `e^x`, from `x` and `k`.
      log,     //!< `ln x`, from `y − 1`, `y + 1` and `e`.
      sin,     //!< `sin x`, from `x`, `k` and `k mod 4`.
      cos,     //!< `cos x`, likewise.
      tan,     //!< `tan x`, likewise.
      atan,    //!< `atan x`, from `x`.
      asin,    //!< `asin x`, from `x`.
      acos,    //!< `acos x`, from `x`.
      sinh,    //!< `sinh x`, from `x` and `k`, the nearest integer to `|x| / ln 2`.
      cosh,    //!< `cosh x`, from `|x|` and `k`.
      tanh,    //!< `tanh x`, from `2x` and `k`, the nearest integer to `2|x| / ln 2`.
      asinh,   //!< `asinh x`, from `x`.
      acosh,   //!< `acosh x`, from `x`.
      atanh    //!< `atanh x`, from `x`.
    };

    //! \brief A function and its reduced arguments, for `ziv`.
    struct elementary_call
    {
      elementary function {elementary::pi}; //!< The function.
      bigfloat   first;                     //!< The argument (`log`: `y − 1`; `cosh`: `|x|`; `tanh`: `2x`).
      bigfloat   second;                    //!< `exp`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`: `k`; `log`: `y + 1`.
      bigfloat   third;                     //!< `log`: `e`; `sin`, `cos`, `tan`: `k mod 4`.
    };

    /*!
     * \brief A bracket of `sinh x = (E − 1/E) / 2`, `cosh x = (E + 1/E) / 2` (`x ≥ 0`) or `tanh(x / 2) = 1 − 2 / (E +
     *        1)`, `E = e^x`, each increasing in `E` (`cosh` for `E ≥ 1`, which `E`'s lower bound is: `x` lies far
     *        above `2^−working`), its bounds from `E`'s. The working precision grows by the bits that `E − 1/E` and
     *        `E − 1` cancel for a small `x`.
     * \param[in] function `sinh`, `cosh` or `tanh`. \param[in] x The argument (odd functions: a negative one gives
     *            the opposite bracket). \param[in] multiple `k`, exactly. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket hyperbolic_bracket(elementary      function,
                                                       const bigfloat& x,
                                                       const bigfloat& multiple,
                                                       std::size_t     working,
                                                       stop_flag       stop = nullptr)
    {
      if (x.is_negative()) {
        return negated(hyperbolic_bracket(function, -x, multiple, working, stop));
      }
      const std::size_t wide {working + algebraical::detail::checked_size(std::max<std::int64_t>(0, -leading(x))) + 8};
      const bracket     e    {exp_bracket(x, multiple, wide, stop)};
      const bigfloat    one  {integer {1}};
      if (function == elementary::tanh) {
        const bigfloat two {integer {2}};
        return bracket {.lower = sub(one, div(two, add(e.lower, one, wide, rounding_mode::toward_negative), wide,
                                              rounding_mode::toward_positive), wide, rounding_mode::toward_negative),
                        .upper = sub(one, div(two, add(e.upper, one, wide, rounding_mode::toward_positive), wide,
                                              rounding_mode::toward_negative), wide, rounding_mode::toward_positive)};
      }
      bracket out {};
      if (function == elementary::cosh) {
        out = bracket {.lower = add(e.lower, div(one, e.lower, wide, rounding_mode::toward_negative), wide,
                                    rounding_mode::toward_negative),
                       .upper = add(e.upper, div(one, e.upper, wide, rounding_mode::toward_positive), wide,
                                    rounding_mode::toward_positive)};
      }
      else {
        out = bracket {.lower = sub(e.lower, div(one, e.lower, wide, rounding_mode::toward_positive), wide,
                                    rounding_mode::toward_negative),
                       .upper = sub(e.upper, div(one, e.upper, wide, rounding_mode::toward_negative), wide,
                                    rounding_mode::toward_positive)};
      }
      return bracket {.lower = times_power_of_two(out.lower, -1), .upper = times_power_of_two(out.upper, -1)};
    }

    /*!
     * \brief The `log` call of `x > 0`, `x ≠ 1`: `x = 2^e · y`, `y` in `[3/4, 3/2)`, so that `(y − 1) / (y + 1)` lies in
     *        `[−1/7, 1/5]`; `y − 1` and `y + 1` exact.
     * \param[in] x The argument. \return The call.
     */
    [[nodiscard]] constexpr elementary_call log_call(const bigfloat& x)
    {
      std::int64_t e {leading(x)};
      bigfloat     y {times_power_of_two(x, -e)};
      if (!(y < bigfloat::from_parts(integer {3}, -1))) {
        ++e;
        y = times_power_of_two(y, -1);
      }
      const std::size_t exact {y.mantissa().bit_length() + 2};
      return elementary_call {.function = elementary::log,
                              .first    = sub(y, bigfloat {integer {1}}, exact),
                              .second   = add(y, bigfloat {integer {1}}, exact),
                              .third    = exactly(integer {e})};
    }

    //! \brief A bracket of `ln y` from one of `y > 1`, ln being increasing: in one pass when both bounds share their
    //! power of two, from each bound otherwise. \param[in] y The bracket. \param[in] working The working precision.
    //! \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket log_over(const bracket& y,
                                             std::size_t    working,
                                             stop_flag      stop = nullptr)
    {
      const elementary_call low  {log_call(y.lower)};
      const elementary_call high {log_call(y.upper)};
      if (low.third == high.third) {
        return log_bracket(bracket {.lower = low.first, .upper = high.first},
                           bracket {.lower = low.second, .upper = high.second}, low.third, working, stop);
      }
      const bracket from_low  {log_bracket(bracket {.lower = low.first, .upper = low.first},
                                           bracket {.lower = low.second, .upper = low.second}, low.third, working, stop)};
      const bracket from_high {log_bracket(bracket {.lower = high.first, .upper = high.first},
                                           bracket {.lower = high.second, .upper = high.second}, high.third, working, stop)};

      return bracket {.lower = from_low.lower, .upper = from_high.upper};
    }

    /*!
     * \brief A bracket of `asinh x = ln y`, `y = x + √(x² + 1)`, `acosh x = ln y`, `y = x + √(x² − 1)`, or
     *        `atanh x = ln(y) / 2`, `y = (1 + x) / (1 − x)`, from `y`'s bounds. `y − 1` is formed free of
     *        cancellation and increasing in `x`: `x + x² / (1 + √(1 + x²))`, `d + √(d (d + 2))` for `d = x − 1`, and
     *        `2x / (1 − x)`; `1 + (y − 1)` is rounded past the bits that a small `y − 1` would lose. Past
     *        `2^(working / 2)`, `y` lies within a unit of `2x`'s last place of `2x` (above for asinh, below for acosh),
     *        and `x²` is not formed.
     * \param[in] function `asinh`, `acosh` or `atanh`. \param[in] x The argument (asinh and atanh being odd, a
     *            negative one gives the opposite bracket). \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket inverse_hyperbolic_bracket(elementary      function,
                                                               const bigfloat& x,
                                                               std::size_t     working,
                                                               stop_flag       stop = nullptr)
    {
      if (x.is_negative()) {
        return negated(inverse_hyperbolic_bracket(function, -x, working, stop));
      }
      const std::size_t wide {working + 8};
      const bigfloat    one  {integer {1}};
      if (function != elementary::atanh && leading(x) > signed_bits(wide) / 2) {
        const bigfloat twice {times_power_of_two(x, 1)};
        const bigfloat unit  {bigfloat::from_parts(integer {1}, leading(twice) - signed_bits(wide))};
        if (function == elementary::asinh) {
          return log_over(bracket {.lower = twice, .upper = add(twice, unit, wide, rounding_mode::toward_positive)},
                          wide, stop);
        }
        return log_over(bracket {.lower = sub(twice, unit, wide, rounding_mode::toward_negative), .upper = twice}, wide, stop);
      }
      bracket below {};
      if (function == elementary::asinh) {
        const bigfloat square {mul(x, x, 2 * x.mantissa().bit_length())};
        below = bracket {.lower = add(x, div(square, add(one, sqrt(add(one, square, wide,
                                                                       rounding_mode::toward_positive), wide,
                                                                   rounding_mode::toward_positive), wide,
                                                         rounding_mode::toward_positive), wide,
                                             rounding_mode::toward_negative), wide, rounding_mode::toward_negative),
                         .upper = add(x, div(square, add(one, sqrt(add(one, square, wide,
                                                                       rounding_mode::toward_negative), wide,
                                                                   rounding_mode::toward_negative), wide,
                                                         rounding_mode::toward_negative), wide,
                                             rounding_mode::toward_positive), wide, rounding_mode::toward_positive)};
      }
      else if (function == elementary::acosh) {
        const bigfloat    two {integer {2}};
        const bracket     d   {.lower = sub(x, one, wide, rounding_mode::toward_negative),
                               .upper = sub(x, one, wide, rounding_mode::toward_positive)};
        below                         = bracket {.lower = add(d.lower, sqrt(mul(d.lower, add(d.lower, two, wide, rounding_mode::toward_negative),
                                                                                wide, rounding_mode::toward_negative), wide,
                                                                            rounding_mode::toward_negative), wide, rounding_mode::toward_negative),
                                                 .upper = add(d.upper, sqrt(mul(d.upper, add(d.upper, two, wide, rounding_mode::toward_positive),
                                                                                wide, rounding_mode::toward_positive), wide,
                                                                            rounding_mode::toward_positive), wide, rounding_mode::toward_positive)};
      }
      else {
        const bigfloat twice {times_power_of_two(x, 1)};
        below = bracket {.lower = div(twice, sub(one, x, wide, rounding_mode::toward_positive), wide,
                                      rounding_mode::toward_negative),
                         .upper = div(twice, sub(one, x, wide, rounding_mode::toward_negative), wide,
                                      rounding_mode::toward_positive)};
      }
      const std::size_t fine {wide + algebraical::detail::checked_size(std::max<std::int64_t>(0, -leading(below.lower)))};
      const bracket     y    {.lower = add(one, below.lower, fine, rounding_mode::toward_negative),
                              .upper = add(one, below.upper, fine, rounding_mode::toward_positive)};
      if (function != elementary::atanh) {
        return log_over(y, fine, stop);
      }
      const bracket out {log_over(y, fine, stop)};
      return bracket {.lower = times_power_of_two(out.lower, -1), .upper = times_power_of_two(out.upper, -1)};
    }

    //! \brief The call's bracket at a working precision. \param[in] call The call. \param[in] working The precision.
    //! \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket evaluate(const elementary_call& call,
                                             std::size_t            working,
                                             stop_flag              stop = nullptr)
    {
      if (call.function == elementary::pi) {
        return pi_bracket(working, stop);
      }
      if (call.function == elementary::log_two) {
        return log_two_bracket(working, stop);
      }
      if (call.function == elementary::exp) {
        return exp_bracket(call.first, call.second, working, stop);
      }
      if (call.function == elementary::log) {
        return log_bracket(bracket {.lower = call.first, .upper = call.first},
                           bracket {.lower = call.second, .upper = call.second}, call.third, working, stop);
      }
      if (call.function == elementary::atan) {
        return atan_over(bracket {.lower = call.first, .upper = call.first}, working, stop);
      }
      if (call.function == elementary::asin) {
        return asin_bracket(call.first, working, stop);
      }
      if (call.function == elementary::acos) {
        return acos_bracket(call.first, working, stop);
      }
      if (call.function == elementary::sinh || call.function == elementary::cosh ||
          call.function == elementary::tanh) {
        return hyperbolic_bracket(call.function, call.first, call.second, working, stop);
      }
      if (call.function == elementary::asinh || call.function == elementary::acosh ||
          call.function == elementary::atanh) {
        return inverse_hyperbolic_bracket(call.function, call.first, working, stop);
      }
      const auto [sine, cosine] {sine_cosine(call.first, call.second, call.third, working, stop)};
      if (call.function == elementary::sin) {
        return sine;
      }
      if (call.function == elementary::cos) {
        return cosine;
      }
      return quotient(sine, cosine, working + 8);
    }

    //! \brief Whether `f(x) = x ± δ`, `0 < δ < |x|³`, is settled by `x` alone: `x` on the result's grid and so small
    //! that `|x|³` lies below an eighth of its last place. \param[in] x The argument, finite and nonzero.
    //! \param[in] precision The result's precision. \return Whether.
    [[nodiscard]] constexpr bool tiny_on_grid(const bigfloat& x,
                                              std::size_t     precision)
    {
      return leading(x) < -(signed_bits(std::max(precision, x.mantissa().bit_length())) / 2) - 4;
    }

    /*!
     * \brief `x` moved away from zero, or toward it, by a value far below its last place, rounded: the rounding of
     *        `x ± δ` for any `0 < δ` below a quarter of `x`'s last place, no boundary lying between them.
     * \param[in] x The value, on the grid. \param[in] away Whether away from zero. \param[in] precision The
     *            precision. \param[in] mode The rounding.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat nudged(const bigfloat& x,
                                            bool            away,
                                            std::size_t     precision,
                                            rounding_mode   mode)
    {
      const std::size_t held {std::max(precision, x.mantissa().bit_length())};
      const bigfloat    tiny {bigfloat::from_parts(integer {1}, leading(x) - (2 * signed_bits(held)) - 16)};
      if (away != x.is_negative()) {
        return add(x, tiny, precision, mode);
      }
      return sub(x, tiny, precision, mode);
    }

    /*!
     * \brief The trigonometric call of `x`: `k`, the nearest integer to `x / (π/2)`, and `k mod 4`.
     * \param[in] function `sin`, `cos` or `tan`. \param[in] x The argument, finite.
     * \return The call.
     * \throws std::range_error when `x`'s leading bit lies past \ref trigonometric_limit.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr elementary_call trigonometric_call(elementary      function,
                                                               const bigfloat& x,
                                                               stop_flag       stop = nullptr)
    {
      const std::int64_t lead {leading(x)};
      if (lead > trigonometric_limit) {
        throw std::range_error {"trigonometric function: the argument exceeds 2^(2^24)"};
      }
      const auto    precision {static_cast<std::size_t>(std::max<std::int64_t>(lead, 0)) + 64};
      const integer k         {div(x, half_pi_bracket(precision, stop).lower, precision).to_integer()};
      const integer quadrant  {div_rem(k, integer {4}, rounding::floor).remainder};
      return elementary_call {.function = function, .first = x, .second = exactly(k), .third = exactly(quadrant)};
    }

    /*!
     * \brief The hyperbolic call of `x`: the argument with `k`, the nearest integer to its magnitude over ln 2.
     * \param[in] function `sinh`, `cosh` or `tanh`. \param[in] argument `x`, `|x|` or `2x`.
     * \return The call.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr elementary_call hyperbolic_call(elementary      function,
                                                            const bigfloat& argument,
                                                            stop_flag       stop = nullptr)
    {
      bigfloat magnitude {argument};
      if (argument.is_negative()) {
        magnitude = -argument;
      }
      const integer k {div(magnitude, log_two_bracket(64, stop).lower, 64).to_integer()};
      return elementary_call {.function = function, .first = argument, .second = exactly(k), .third = {}};
    }

    /*!
     * \brief The correctly rounded value of a call, from brackets at growing working precisions (Ziv's strategy):
     *        the working precision starts 16 bits past the result's and grows by half until both bounds round alike.
     * \param[in] call The call. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return The value rounded.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat ziv(const elementary_call& call,
                                         std::size_t            precision,
                                         rounding_mode          mode,
                                         stop_flag              stop = nullptr)
    {
      constexpr std::size_t   guard   {16};
      std::size_t             working {checked_precision(precision) + guard};
      std::optional<bigfloat> found;
      while (!found.has_value()) {
        algebraical::detail::throw_if_stopped(stop);
        const bracket  bounds {evaluate(call, working, stop)};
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
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat pi(std::size_t   precision     = default_precision,
                                      rounding_mode mode          = rounding_mode::nearest_even,
                                      stop_flag     stop          = nullptr)
  {
    const detail::elementary_call call {.function = detail::elementary::pi, .first = {}, .second = {}, .third = {}};
    return detail::ziv(call, precision, mode, stop);
  }

  /*!
   * \brief ln 2, correctly rounded.
   * \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat log_two(std::size_t   precision     = default_precision,
                                           rounding_mode mode          = rounding_mode::nearest_even,
                                           stop_flag     stop          = nullptr)
  {
    const detail::elementary_call call {.function = detail::elementary::log_two, .first = {}, .second = {}, .third = {}};
    return detail::ziv(call, precision, mode, stop);
  }

  /*!
   * \brief The exponential, correctly rounded: NaN for NaN, +∞ for +∞, +0 for −∞, exactly 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `e^x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond ±2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat exp(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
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
    const integer k {div(x, detail::log_two_bracket(64, stop).lower, 64).to_integer()};
    return detail::ziv(detail::elementary_call {.function = detail::elementary::exp,
                                                .first    = x,
                                                .second   = detail::exactly(k), .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The natural logarithm, correctly rounded: NaN for NaN and below zero, −∞ for ±0, +∞ for +∞, +0 for 1.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `ln x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat log(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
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
    return detail::ziv(detail::log_call(x), precision, mode, stop);
  }

  /*!
   * \brief The sine, correctly rounded: NaN for NaN and ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `sin x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when `x`'s leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat sin(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_infinite()) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (detail::tiny_on_grid(x, precision)) { // sin x = x − x³/6 + …
      return detail::nudged(x, false, precision, mode);
    }
    return detail::ziv(detail::trigonometric_call(detail::elementary::sin, x, stop), precision, mode, stop);
  }

  /*!
   * \brief The cosine, correctly rounded: NaN for NaN and ±∞, exactly 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `cos x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when `x`'s leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat cos(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_infinite()) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat {integer {1}, precision};
    }
    if (detail::leading(x) < -(detail::signed_bits(precision) / 2) - 3) {
      // cos x = 1 − x²/2 + …, the terms past 1 too small to cross a boundary below it.
      const bigfloat tiny {bigfloat::from_parts(integer {1}, (-2 * detail::signed_bits(precision)) - 16)};
      return sub(bigfloat {integer {1}}, tiny, precision, mode);
    }
    return detail::ziv(detail::trigonometric_call(detail::elementary::cos, x, stop), precision, mode, stop);
  }

  /*!
   * \brief The tangent, correctly rounded: NaN for NaN and ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `tan x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when `x`'s leading bit lies past \ref trigonometric_limit.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat tan(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_infinite()) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (detail::tiny_on_grid(x, precision)) { // tan x = x + x³/3 + …
      return detail::nudged(x, true, precision, mode);
    }
    return detail::ziv(detail::trigonometric_call(detail::elementary::tan, x, stop), precision, mode, stop);
  }

  /*!
   * \brief The arctangent, correctly rounded: NaN for NaN, ±π/2 for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `atan x`, in `[−π/2, π/2]`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat atan(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (x.is_finite() && detail::tiny_on_grid(x, precision)) { // atan x = x − x³/3 + …
      return detail::nudged(x, false, precision, mode);
    }
    // The call as a temporary: GCC refuses, during compilation, a const one initialised by copying x.
    return detail::ziv(detail::elementary_call {.function = detail::elementary::atan, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The arcsine, correctly rounded: NaN for NaN and outside `[−1, 1]`, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `asin x`, in `[−π/2, π/2]`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat asin(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    const bigfloat one {integer {1}};
    if (x.is_nan() || one < x || x < -one) {
      return bigfloat::nan(precision);
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (detail::tiny_on_grid(x, precision)) { // asin x = x + x³/6 + …
      return detail::nudged(x, true, precision, mode);
    }
    return detail::ziv(detail::elementary_call {.function = detail::elementary::asin, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The arccosine, correctly rounded: NaN for NaN and outside `[−1, 1]`, +0 for 1.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `acos x`, in `[0, π]`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat acos(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    const bigfloat one {integer {1}};
    if (x.is_nan() || one < x || x < -one) {
      return bigfloat::nan(precision);
    }
    if (x == one) {
      return bigfloat::zero(false, precision);
    }
    return detail::ziv(detail::elementary_call {.function = detail::elementary::acos, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The hyperbolic sine, correctly rounded: NaN for NaN, ±∞ for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `sinh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond 2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat sinh(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_infinite() || x.is_zero()) {
      return round(x, precision, mode);
    }
    if (detail::tiny_on_grid(x, precision)) { // sinh x = x + x³/6 + …
      return detail::nudged(x, true, precision, mode);
    }
    if (detail::leading(x) >= 62) {
      throw std::range_error {"sinh: the result's exponent is beyond 2^61"};
    }
    return detail::ziv(detail::hyperbolic_call(detail::elementary::sinh, x, stop), precision, mode, stop);
  }

  /*!
   * \brief The hyperbolic cosine, correctly rounded: NaN for NaN, +∞ for ±∞, exactly 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `cosh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond 2^61.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat cosh(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite()) {
      return bigfloat::infinity(false, precision);
    }
    if (x.is_zero()) {
      return bigfloat {integer {1}, precision};
    }
    if (detail::leading(x) < -(detail::signed_bits(precision) / 2) - 3) {
      // cosh x = 1 + x²/2 + …, the terms past 1 too small to cross a boundary above it.
      const bigfloat tiny {bigfloat::from_parts(integer {1}, (-2 * detail::signed_bits(precision)) - 16)};
      return add(bigfloat {integer {1}}, tiny, precision, mode);
    }
    if (detail::leading(x) >= 62) {
      throw std::range_error {"cosh: the result's exponent is beyond 2^61"};
    }
    bigfloat magnitude {x};
    if (x.is_negative()) {
      magnitude = -x;
    }
    return detail::ziv(detail::hyperbolic_call(detail::elementary::cosh, magnitude, stop), precision, mode, stop);
  }

  /*!
   * \brief The hyperbolic tangent, correctly rounded: NaN for NaN, ±1 for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `tanh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat tanh(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_zero()) {
      return round(x, precision, mode);
    }
    if (x.is_infinite()) {
      return bigfloat {integer {x.is_negative() ? -1 : 1}, precision};
    }
    if (detail::tiny_on_grid(x, precision)) { // tanh x = x − x³/3 + …
      return detail::nudged(x, false, precision, mode);
    }
    const bigfloat one   {integer {1}};
    const bigfloat limit {integer {static_cast<std::uint64_t>(precision) + 4}};
    if (!(-limit < x && x < limit)) {
      // 1 − |tanh x| = 2 / (e^(2|x|) + 1) < 2^(−2p − 8): far below a quarter of a unit of 1's last place.
      bigfloat sign {one};
      if (x.is_negative()) {
        sign = -one;
      }
      return detail::nudged(sign, false, precision, mode);
    }
    return detail::ziv(detail::hyperbolic_call(detail::elementary::tanh, detail::times_power_of_two(x, 1), stop), precision,
                       mode, stop);
  }

  /*!
   * \brief The inverse hyperbolic sine, correctly rounded: NaN for NaN, ±∞ for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `asinh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision. \throws std::range_error for
   *         `|x| ≥ 2^(2^61)`, the range's last binade, where the bracket doubles its argument.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat asinh(const bigfloat& x,
                                         std::size_t     precision,
                                         rounding_mode   mode       = rounding_mode::nearest_even,
                                         stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || x.is_infinite() || x.is_zero()) {
      return round(x, precision, mode);
    }
    if (detail::tiny_on_grid(x, precision)) { // asinh x = x − x³/6 + …
      return detail::nudged(x, false, precision, mode);
    }
    return detail::ziv(detail::elementary_call {.function = detail::elementary::asinh, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The inverse hyperbolic cosine, correctly rounded: NaN for NaN and below 1, +∞ for +∞, +0 for 1.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `acosh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision. \throws std::range_error for
   *         `x ≥ 2^(2^61)`, the range's last binade, where the bracket doubles its argument.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat acosh(const bigfloat& x,
                                         std::size_t     precision,
                                         rounding_mode   mode       = rounding_mode::nearest_even,
                                         stop_flag       stop       = nullptr)
  {
    const bigfloat one {integer {1}};
    if (x.is_nan() || x < one) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite()) {
      return bigfloat::infinity(false, precision);
    }
    if (x == one) {
      return bigfloat::zero(false, precision);
    }
    return detail::ziv(detail::elementary_call {.function = detail::elementary::acosh, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }

  /*!
   * \brief The inverse hyperbolic tangent, correctly rounded: NaN for NaN and outside `[−1, 1]`, ±∞ for ±1, ±0 for
   *        ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `atanh x`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat atanh(const bigfloat& x,
                                         std::size_t     precision,
                                         rounding_mode   mode       = rounding_mode::nearest_even,
                                         stop_flag       stop       = nullptr)
  {
    const bigfloat one {integer {1}};
    if (x.is_nan() || one < x || x < -one) {
      return bigfloat::nan(precision);
    }
    if (x == one || x == -one) {
      return bigfloat::infinity(x.is_negative(), precision);
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (detail::tiny_on_grid(x, precision)) { // atanh x = x + x³/3 + …
      return detail::nudged(x, true, precision, mode);
    }
    return detail::ziv(detail::elementary_call {.function = detail::elementary::atanh, .first = x, .second = {}, .third = {}},
                       precision, mode, stop);
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_FUNCTIONS_HPP
