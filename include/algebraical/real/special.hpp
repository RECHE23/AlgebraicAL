/*!
 * \file algebraical/real/special.hpp
 * \brief The special functions of `bigfloat` and of balls: the gamma function and the error functions `erf` and
 *        `erfc`, correctly rounded.
 *
 * As for the elementary functions (`functions.hpp`), each result comes from a proven bracket of the exact value at a
 * working precision that grows by half until both bounds round alike (Ziv's strategy).
 *
 * `erf(x) = 2x/√π · e^(−x²) · M(x²)`, `M(y) = Σ (2y)^n / (1 · 3 ⋯ (2n + 1))` (Kummer's function `M(1, 3/2, y)`), a
 * series of positive terms with no cancellation; past `x² ≥ p + 3` (and `|x| ≥ 1`), `erfc(|x|) < e^(−x²)` lies below
 * a quarter of the last place of 1, so `erf(x)` is ±1 nudged toward 0. `erfc(x)` is `1 + erf(|x|)` for `x < 0`,
 * `1 − erf(x)` at a precision past its cancellation (about `1.45 x²` bits) for moderate `x`, and for large `x` the
 * asymptotic series `e^(−x²) / (x√π) · Σ (−1)^n (2n − 1)!! / (2x²)^n`, whose remainder is bounded by the first term
 * left out.
 *
 * `Γ(x)` for `x > 0` is `Γ(x + m) / (x (x + 1) ⋯ (x + m − 1))`, with `z = x + m` large enough that Stirling's series
 * `ln Γ(z) = (z − 1/2) ln z − z + ln(2π)/2 + Σ B_2k / (2k (2k − 1) z^(2k − 1))` reaches the working precision; for
 * real `z > 0` its remainder is bounded by the first term left out. The Bernoulli numbers come from the tangent
 * numbers, integers computed by Brent and Harvey's recurrence: `B_2k = (−1)^(k − 1) 2k T_k / (4^k (4^k − 1))`. A
 * negative `x` takes the same shift while `|x|` is small, and the reflection `Γ(x) = π / (sin(πx) Γ(1 − x))` beyond.
 *
 * Ziv's loop ends when the value is not a rounding boundary. Exact cases are answered first: `erf(0)`, `erfc(0)`, and
 * `Γ(n)` at a positive integer while `(n − 1)!` could be a boundary of the precision (its odd part has at most
 * `p + 1` bits); past that bound `(n − 1)!` is not one. Elsewhere, as MPFR does, the loop relies on `Γ`, `erf` and
 * `erfc` not taking a dyadic value, or a midpoint of two, at a dyadic argument that is not an exact case.
 */
#ifndef ALGEBRAICAL_REAL_SPECIAL_HPP
#define ALGEBRAICAL_REAL_SPECIAL_HPP

#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../integer/integer.hpp"
#include "ball.hpp"
#include "functions.hpp"
#include "value.hpp"

namespace algebraical::real {
  //! \brief The leading-bit position of `|x|` from which `gamma(x)` leaves the exponent range: from `|x| ≥ 2^58`,
  //! `|ln Γ(x)|` exceeds `2^61 · ln 2`, and `gamma` throws `std::range_error`.
  inline constexpr std::int64_t gamma_limit {58};

  namespace detail {
    /*!
     * \brief A bound of `M(y) = Σ (2y)^n / (1 · 3 ⋯ (2n + 1))` for `y > 0`, in fixed point; its terms are positive.
     *        The upper bound stops at a term of 1 unit and adds it, past the tail: while the next ratio `2y / (2n + 3)`
     *        exceeds 1/2 the terms stay above half of 1 (`ln t_n` is concave in `n`, so its least value there is at an
     *        end, `t_0 = 1` or the last, above 1/2), far above 1 unit; so a term of 1 unit comes where each next ratio
     *        is at most 1/2, and the tail is below it.
     * \param[in] y The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat kummer_bound(const bigfloat& y,
                                                  std::size_t     working,
                                                  bool            upper)
    {
      const std::int64_t scale {signed_bits(working) + guard_bits(working) + 4};
      const auto         point {static_cast<std::size_t>(scale)};
      const integer      twice {to_fixed(times_power_of_two(y, 1), scale, upper)};
      integer            sum   {integer {1} << point};
      integer            term  {sum};
      integer            odd   {1};
      while (integer {1} < term) {
        odd  += integer {2};
        term  = fixed_div(fixed_mul(term, twice, point, upper), odd, upper);
        sum  += term;
      }
      if (upper) {
        sum += term;
      }
      return from_fixed(sum, scale);
    }

    /*!
     * \brief A bracket of `e^v` over a bracket of `v`, the exponential being increasing: `v = k · ln 2 + r`, `k` the
     *        nearest integer to the lower bound over ln 2 (from 64 bits of it), r's bounds from ln 2's as `exp_bracket`
     *        has them, then `e^r` at each.
     * \param[in] v The bracket, finite. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] constexpr bracket exp_over(const bracket& v,
                                             std::size_t    working)
    {
      constexpr std::uint64_t log_two_bits {0xB17217F7D1CF79ABU}; // ⌊2^64 ln 2⌋
      const integer           k            {div(v.lower, bigfloat::from_parts(integer {log_two_bits}, -64), 64)
                                            .to_integer()};
      const bigfloat          multiple     {exactly(k)};
      const std::size_t       wide         {working + multiple.precision() + 8};
      const bracket           times        {multiple_of(multiple, log_two_bracket(wide), wide)};
      const bigfloat          low          {sub(v.lower, times.upper, wide, rounding_mode::toward_negative)};
      const bigfloat          high         {sub(v.upper, times.lower, wide, rounding_mode::toward_positive)};
      const std::int64_t      shift        {small(k)};
      return bracket {.lower = times_power_of_two(exp_bound(low, working + 8, false), shift),
                      .upper = times_power_of_two(exp_bound(high, working + 8, true), shift)};
    }

    //! \brief A bracket of `e^x`. \param[in] x The argument, finite. \param[in] working The working precision.
    //! \return It. \throws std::range_error when a bound's leading bit lies beyond ±2^61.
    [[nodiscard]] constexpr bracket exp_at(const bigfloat& x,
                                           std::size_t     working)
    {
      return exp_over(bracket {.lower = x, .upper = x}, working);
    }

    //! \brief A bracket of √π. \param[in] working The working precision. \return It.
    [[nodiscard]] constexpr bracket sqrt_pi_bracket(std::size_t working)
    {
      const bracket pi {pi_bracket(working)};
      return bracket {.lower = sqrt(pi.lower, working, rounding_mode::toward_negative),
                      .upper = sqrt(pi.upper, working, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `erf(x) = 2x/√π · P` for `x > 0`, `P = e^(−x²) · M(x²)` (in `[1 − x², 1]`, Kummer's
     *        transformation giving `M(1/2, 3/2, −x²)`, which settles a tiny `x` without squaring it); each factor
     *        positive.
     * \param[in] x The argument, finite and positive. \param[in] working The working precision.
     * \return It.
     */
    [[nodiscard]] constexpr bracket erf_positive(const bigfloat& x,
                                                 std::size_t     working)
    {
      const std::size_t wide    {working + 8};
      const bigfloat    one     {integer {1}};
      bracket           product {.lower = sub(one, bigfloat::from_parts(integer {1}, -2 * signed_bits(wide)), wide,
                                              rounding_mode::toward_negative),
                                 .upper = one};
      if (leading(x) >= -signed_bits(wide)) {
        const bigfloat y     {mul(x, x, 2 * x.mantissa().bit_length())};
        const bracket  decay {exp_at(-y, wide)};
        product.lower = mul(decay.lower, kummer_bound(y, wide, false), wide, rounding_mode::toward_negative);
        product.upper = mul(decay.upper, kummer_bound(y, wide, true), wide, rounding_mode::toward_positive);
      }
      const bracket  root  {sqrt_pi_bracket(wide)};
      const bigfloat twice {times_power_of_two(x, 1)};
      return bracket {.lower = mul(div(twice, root.upper, wide, rounding_mode::toward_negative), product.lower, wide,
                                   rounding_mode::toward_negative),
                      .upper = mul(div(twice, root.lower, wide, rounding_mode::toward_positive), product.upper, wide,
                                   rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `erfc(x)` for `x > 0`: `1 − erf(x)` at a precision past the cancellation, about `1.45 x²`
     *        bits (`2x²` taken), or, once `x²` passes the series' point by 16, the asymptotic series
     *        `e^(−x²) / (x√π) · A`, `A = Σ (−1)^n (2n − 1)!! / (2x²)^n`, summed in fixed point while its terms exceed
     *        1 unit: they shrink by half or more up to `n = x²/2`, where they lie below `2^(−1.23 x²)`, so that their
     *        rounding errors stay below 2 units and they reach 1 unit there; the remainder is below the last term.
     * \param[in] x The argument, finite, positive and below 2^31. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when the result's leading bit lies beyond −2^61.
     */
    [[nodiscard]] constexpr bracket erfc_positive(const bigfloat& x,
                                                  std::size_t     working)
    {
      const std::size_t  wide  {working + 8};
      const bigfloat     one   {integer {1}};
      const std::int64_t scale {signed_bits(working) + guard_bits(working) + 8};
      const bigfloat     y     {mul(x, x, 2 * x.mantissa().bit_length())};
      if (y < exactly(integer {scale + 16})) {
        const auto    extra {static_cast<std::size_t>(small(times_power_of_two(y, 1).to_integer(
                                                              rounding_mode::toward_positive))) + 16};
        const bracket whole {erf_positive(x, working + extra)};
        return bracket {.lower = sub(one, whole.upper, wide, rounding_mode::toward_negative),
                        .upper = sub(one, whole.lower, wide, rounding_mode::toward_positive)};
      }
      const auto     point   {static_cast<std::size_t>(scale)};
      const bigfloat twice   {times_power_of_two(y, 1)};
      const integer  ratio_l {to_fixed(div(one, twice, wide, rounding_mode::toward_negative), scale, false)};
      const integer  ratio_h {to_fixed(div(one, twice, wide, rounding_mode::toward_positive), scale, true)};
      integer        term_l  {integer {1} << point};
      integer        term_h  {term_l};
      integer        sum_l   {term_l};
      integer        sum_h   {term_l};
      integer        odd     {1};
      bool           minus   {true};
      while (integer {1} < term_h) {
        term_l = fixed_mul(term_l * odd, ratio_l, point, false);
        term_h = fixed_mul(term_h * odd, ratio_h, point, true);
        if (minus) {
          sum_l -= term_h;
          sum_h -= term_l;
        }
        else {
          sum_l += term_l;
          sum_h += term_h;
        }
        odd   += integer {2};
        minus  = !minus;
      }
      // The remainder, below the next term, below the last one: 1 unit.
      sum_l -= integer {1};
      sum_h += integer {1};
      const bracket decay {exp_at(-y, wide)};
      const bracket root  {sqrt_pi_bracket(wide)};
      return bracket {.lower = div(mul(decay.lower, from_fixed(sum_l, scale), wide, rounding_mode::toward_negative),
                                   mul(x, root.upper, wide, rounding_mode::toward_positive), wide,
                                   rounding_mode::toward_negative),
                      .upper = div(mul(decay.upper, from_fixed(sum_h, scale), wide, rounding_mode::toward_positive),
                                   mul(x, root.lower, wide, rounding_mode::toward_negative), wide,
                                   rounding_mode::toward_positive)};
    }

    /*!
     * \brief The tangent numbers `T_1 … T_n` (1, 2, 16, 272, …: `tan x = Σ T_k x^(2k − 1) / (2k − 1)!`), by Brent and
     *        Harvey's recurrence, in integers.
     * \param[in] n Their count, at least 1. \return `T_0 = 0`, then them.
     */
    [[nodiscard]] constexpr std::vector<integer> tangent_numbers(std::size_t n)
    {
      std::vector<integer> t(n + 1);
      t.at(1) = integer {1};
      for (std::size_t k {2}; k <= n; ++k) {
        t.at(k) = t.at(k - 1) * integer {static_cast<std::uint64_t>(k - 1)};
      }
      for (std::size_t k {2}; k <= n; ++k) {
        for (std::size_t j {k}; j <= n; ++j) {
          t.at(j) = (t.at(j - 1) * integer {static_cast<std::uint64_t>(j - k)}) +
                    (t.at(j) * integer {static_cast<std::uint64_t>(j - k + 2)});
        }
      }
      return t;
    }

    //! \brief The divisor `(2k − 1) 4^k (4^k − 1)` of `T_k` in Stirling's coefficient `c_k`. \param[in] k The index.
    //! \return It.
    [[nodiscard]] constexpr integer stirling_divisor(std::size_t k)
    {
      const integer four {integer {1} << (2 * k)};
      return integer {static_cast<std::uint64_t>((2 * k) - 1)} *four * (four - integer {1});
    }

    /*!
     * \brief Bounds of Stirling's series `Σ_{k ≤ N} c_k z^(1 − 2k)` for `z ≥ 2 (N + 1)`, `c_k = B_2k / (2k (2k − 1)) =
     *        (−1)^(k − 1) T_k / ((2k − 1) 4^k (4^k − 1))`, widened by the term `N + 1`, which bounds the remainder. In
     *        fixed point, each term's magnitude from the previous one's by the exact ratio `|c_k / c_(k − 1)| / z²`,
     *        below 1 (the terms decrease there), so that rounding errors shrink instead of growing with `|c_k|`; each
     *        rounded toward the bound it moves.
     * \param[in] z The argument. \param[in] tangent `T_0 … T_(N + 1)`. \param[in] working The working precision.
     * \return Them.
     */
    [[nodiscard]] constexpr bracket stirling_series(const bigfloat&             z,
                                                    const std::vector<integer>& tangent,
                                                    std::size_t                 working)
    {
      const std::int64_t scale    {signed_bits(working) + guard_bits(working)};
      const auto         point    {static_cast<std::size_t>(scale)};
      const bigfloat     one      {integer {1}};
      const integer      square_l {to_fixed(div(one, mul(z, z, point, rounding_mode::toward_positive), point,
                                                rounding_mode::toward_negative), scale, false)};
      const integer      square_h {to_fixed(div(one, mul(z, z, point, rounding_mode::toward_negative), point,
                                                rounding_mode::toward_positive), scale, true)};
      // c_1 / z = 1 / (12 z).
      integer           term_l {to_fixed(div(one, mul(z, exactly(integer {12}), point, rounding_mode::toward_positive),
                                             point, rounding_mode::toward_negative), scale, false)};
      integer           term_h {to_fixed(div(one, mul(z, exactly(integer {12}), point, rounding_mode::toward_negative),
                                             point, rounding_mode::toward_positive), scale, true)};
      integer           sum_l  {term_l};
      integer           sum_h  {term_h};
      const std::size_t last   {tangent.size() - 1};
      for (std::size_t k {2}; k <= last; ++k) {
        const integer above {tangent.at(k) * stirling_divisor(k - 1)};
        const integer below {tangent.at(k - 1) * stirling_divisor(k)};
        term_l = fixed_div(fixed_mul(term_l * above, square_l, point, false), below, false);
        term_h = fixed_div(fixed_mul(term_h * above, square_h, point, true), below, true);
        if (k == last) { // the remainder, of either sign
          sum_l -= term_h;
          sum_h += term_h;
        }
        else if (k % 2 == 1) {
          sum_l += term_l;
          sum_h += term_h;
        }
        else {
          sum_l -= term_h;
          sum_h -= term_l;
        }
      }
      return bracket {.lower = from_fixed(sum_l, scale), .upper = from_fixed(sum_h, scale)};
    }

    /*!
     * \brief A bound of `ln(Γ(z) / √(2π)) = (z − 1/2) ln z − z + S(z)` for `z ≥ 2`, `S` Stirling's series.
     * \param[in] z The argument. \param[in] log_z A bound of `ln z` on the same side. \param[in] series A bound of
     *            `S(z)` on the same side. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     */
    [[nodiscard]] constexpr bigfloat stirling_bound(const bigfloat& z,
                                                    const bigfloat& log_z,
                                                    const bigfloat& series,
                                                    std::size_t     working,
                                                    bool            upper)
    {
      const rounding_mode side {toward(upper)};
      const bigfloat      half {bigfloat::from_parts(integer {1}, -1)};
      const bigfloat      main {mul(sub(z, half, working, side), log_z, working, side)};
      return add(sub(main, z, working, side), series, working, side);
    }

    /*!
     * \brief The number of terms `N` of Stirling's series at a working precision: with `z ≥ 2 (N + 1)`, the term
     *        `k = N + 1` lies below `2^(−working − 16)`, for `|c_k| z^(1 − 2k) ≤ 4z (k / πz)^(2k) ≤ 8k (2π)^(−2k)`
     *        and `5.3k ≥ working + 19 + log2 k`.
     * \param[in] working The working precision. \return It.
     */
    [[nodiscard]] constexpr std::size_t stirling_terms(std::size_t working) noexcept
    {
      return ((working + 29 + static_cast<std::size_t>(std::bit_width(working))) / 5) - 1;
    }

    //! \brief The least `z = x + m` for Stirling's series at a working precision, `2 (N + 1)`.
    //! \param[in] working The working precision. \return It.
    [[nodiscard]] constexpr std::uint64_t stirling_least(std::size_t working) noexcept
    {
      return 2 * (static_cast<std::uint64_t>(stirling_terms(working)) + 1);
    }

    /*!
     * \brief A bracket of `Γ(a) = Γ(a + m) / (a (a + 1) ⋯ (a + m − 1))` over a bracket of `a` (positive, or a negative
     *        point that is not an integer), `m` the least shift that brings `a + m` to `2 (N + 1)`. `ln Γ` is
     *        increasing past 2 and bounded by Stirling's series at each end, at a precision past the bits of
     *        `z ln z`, as `Γ(z) = √(2π) · exp((z − 1/2) ln z − z + S(z))` (a square root of 2π, not its logarithm); each factor of the product keeps its sign under directed rounding, and its magnitude is bounded
     *        both ways.
     * \param[in] a The argument's bracket. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] constexpr bracket gamma_shifted(const bracket& a,
                                                  std::size_t    working)
    {
      const std::size_t   terms {stirling_terms(working)};
      const std::uint64_t least {stirling_least(working)};
      std::uint64_t       shift {0};
      if (a.lower < exactly(integer {least})) {
        shift = least - static_cast<std::uint64_t>(small(a.lower.to_integer(rounding_mode::toward_negative)));
      }
      const auto        lead               {static_cast<std::size_t>(std::max<std::int64_t>(leading(a.upper), 0))};
      const std::size_t bits               {std::max<std::size_t>(lead, static_cast<std::size_t>(std::bit_width(least))) + 2};
      const std::size_t wide               {working + bits + static_cast<std::size_t>(std::bit_width(bits)) +
                                            static_cast<std::size_t>(std::bit_width(shift)) + 16};
      const bigfloat    offset             {exactly(integer {shift})};
      const bigfloat    z_l                {add(a.lower, offset, wide, rounding_mode::toward_negative)};
      const bigfloat    z_h                {add(a.upper, offset, wide, rounding_mode::toward_positive)};
      const bracket     log_z              {log_over(bracket {.lower = z_l, .upper = z_h}, wide)};
      const bracket     pi                 {pi_bracket(wide)};
      const bracket     root               {.lower = sqrt(times_power_of_two(pi.lower, 1), wide, rounding_mode::toward_negative),
                                            .upper = sqrt(times_power_of_two(pi.upper, 1), wide, rounding_mode::toward_positive)};
      const std::vector<integer> tangent   {tangent_numbers(terms + 1)};
      const bracket              series_l  {stirling_series(z_l, tangent, wide)};
      const bracket              series_h  {stirling_series(z_h, tangent, wide)};
      const bracket              log_gamma {
        .lower = stirling_bound(z_l, log_z.lower, series_l.lower, wide, false),
        .upper = stirling_bound(z_h, log_z.upper, series_h.upper, wide, true)};
      const bracket scaled    {exp_over(log_gamma, wide)};
      const bracket out       {.lower = mul(scaled.lower, root.lower, wide, rounding_mode::toward_negative),
                               .upper = mul(scaled.upper, root.upper, wide, rounding_mode::toward_positive)};
      bigfloat      product_l {integer {1}};
      bigfloat      product_h {integer {1}};
      bool          negative  {false};
      for (std::uint64_t i {0}; i < shift; ++i) {
        const bigfloat step {exactly(integer {i})};
        const bigfloat low  {add(a.lower, step, wide, rounding_mode::toward_negative)};
        const bigfloat high {add(a.upper, step, wide, rounding_mode::toward_positive)};
        if (high.is_negative()) {
          product_l = mul(product_l, -high, wide, rounding_mode::toward_negative);
          product_h = mul(product_h, -low, wide, rounding_mode::toward_positive);
          negative  = !negative;
        }
        else {
          product_l = mul(product_l, low, wide, rounding_mode::toward_negative);
          product_h = mul(product_h, high, wide, rounding_mode::toward_positive);
        }
      }
      bracket       divided {.lower = div(out.lower, product_h, wide, rounding_mode::toward_negative),
                             .upper = div(out.upper, product_l, wide, rounding_mode::toward_positive)};
      if (negative) {
        return negated(divided);
      }
      return divided;
    }

    /*!
     * \brief A bracket of `Γ(x)` for a finite `x` that is not a pole: the shift for `x > −2 (N + 1)`, the reflection
     *        `Γ(x) = π / (sin(πx) Γ(1 − x))` below, with `sin(πx) = (−1)^n · 2 sin(πr/2) cos(πr/2)`, `r = x − n`
     *        exact and `n` the nearest integer (`|πr/2| ≤ π/4`, where the cosine is positive).
     * \param[in] x The argument. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] constexpr bracket gamma_bracket(const bigfloat& x,
                                                  std::size_t     working)
    {
      const std::uint64_t least {stirling_least(working)};
      if (!x.is_negative() || exactly(-integer {least}) < x) {
        return gamma_shifted(bracket {.lower = x, .upper = x}, working);
      }
      const std::size_t wide  {working + 16};
      const bigfloat    one   {integer {1}};
      const integer     n     {x.to_integer()};
      const bigfloat    r     {sub(x, exactly(n), x.mantissa().bit_length() + 2)};
      const bracket     angle {multiple_of(times_power_of_two(r, -1), pi_bracket(wide), wide)};
      const auto [sine, cosine] {sine_cosine_over(angle, wide)};
      bracket           sin_l {.lower = sine.lower, .upper = sine.upper};
      if (r.is_negative()) {
        sin_l = negated(sine);
      }
      // |sin(πr)| = 2 |sin(πr/2)| cos(πr/2).
      const bigfloat magnitude_l {times_power_of_two(mul(sin_l.lower, cosine.lower, wide, rounding_mode::toward_negative), 1)};
      const bigfloat magnitude_h {times_power_of_two(mul(sin_l.upper, cosine.upper, wide, rounding_mode::toward_positive), 1)};
      const bracket  reflected   {gamma_shifted(bracket {.lower = sub(one, x, wide, rounding_mode::toward_negative),
                                                         .upper = sub(one, x, wide, rounding_mode::toward_positive)},
                                                working)};
      const bracket  pi          {pi_bracket(wide)};
      bracket        out         {.lower = div(pi.lower, mul(magnitude_h, reflected.upper, wide,
                                                             rounding_mode::toward_positive), wide,
                                               rounding_mode::toward_negative),
                                  .upper = div(pi.upper, mul(magnitude_l, reflected.lower, wide,
                                                             rounding_mode::toward_negative), wide,
                                               rounding_mode::toward_positive)};
      // The sign of sin(πx): (−1)^n times r's.
      const bool odd {!div_rem(n, integer {2}, rounding::floor).remainder.is_zero()};
      if (odd != r.is_negative()) {
        return negated(out);
      }
      return out;
    }

    //! \brief The functions that `special_ziv` rounds.
    enum class special : std::uint8_t
    {
      gamma, //!< `Γ(x)`.
      erf,   //!< `erf(x)`.
      erfc   //!< `erfc(x)`.
    };

    //! \brief The call's bracket at a working precision. \param[in] function The function. \param[in] x The argument.
    //! \param[in] working The working precision. \return It.
    [[nodiscard]] constexpr bracket evaluate_special(special         function,
                                                     const bigfloat& x,
                                                     std::size_t     working)
    {
      if (function == special::gamma) {
        return gamma_bracket(x, working);
      }
      if (function == special::erf) {
        if (x.is_negative()) {
          return negated(erf_positive(-x, working));
        }
        return erf_positive(x, working);
      }
      if (x.is_negative()) {
        const bracket  whole {erf_positive(-x, working)};
        const bigfloat one   {integer {1}};
        return bracket {.lower = add(one, whole.lower, working + 8, rounding_mode::toward_negative),
                        .upper = add(one, whole.upper, working + 8, rounding_mode::toward_positive)};
      }
      return erfc_positive(x, working);
    }

    /*!
     * \brief The correctly rounded value of a special function, from brackets at growing working precisions (Ziv's
     *        strategy), as `ziv` has it for the elementary functions.
     * \param[in] function The function. \param[in] x The argument. \param[in] precision The result's precision.
     * \param[in] mode The rounding.
     * \return The value rounded.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] constexpr bigfloat special_ziv(special         function,
                                                 const bigfloat& x,
                                                 std::size_t     precision,
                                                 rounding_mode   mode)
    {
      constexpr std::size_t   guard   {16};
      std::size_t             working {checked_precision(precision) + guard};
      std::optional<bigfloat> found;
      while (!found.has_value()) {
        const bracket  bounds {evaluate_special(function, x, working)};
        const bigfloat lower  {round(bounds.lower, precision, mode)};
        if (lower == round(bounds.upper, precision, mode)) {
          found = lower;
        }
        working += working / 2;
      }
      return std::move(found).value();
    }

    //! \brief Whether `|x| ≥ 1` and `x² ≥ p + 3`, past which `erfc(|x|) < e^(−x²)` lies below a quarter of the last
    //! place of 1. \param[in] x The argument, finite and nonzero. \param[in] precision The result's precision.
    //! \return Whether.
    [[nodiscard]] constexpr bool error_saturated(const bigfloat& x,
                                                 std::size_t     precision)
    {
      if (leading(x) < 0) {
        return false;
      }
      return leading(x) >= 32 ||
             !(mul(x, x, 2 * x.mantissa().bit_length()) < exactly(integer {static_cast<std::uint64_t>(precision) + 3}));
    }
  } // namespace detail

  /*!
   * \brief The error function `erf(x) = 2/√π ∫₀ˣ e^(−t²) dt`, correctly rounded: NaN for NaN, ±1 for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `erf(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   */
  [[nodiscard]] constexpr bigfloat erf(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode = rounding_mode::nearest_even)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite()) {
      return bigfloat {integer {x.is_negative() ? -1 : 1}, precision};
    }
    if (x.is_zero()) {
      return bigfloat::zero(x.is_negative(), precision);
    }
    if (detail::error_saturated(x, detail::checked_precision(precision))) {
      return detail::nudged(bigfloat {integer {x.is_negative() ? -1 : 1}}, false, precision, mode);
    }
    return detail::special_ziv(detail::special::erf, x, precision, mode);
  }

  /*!
   * \brief The complementary error function `erfc(x) = 1 − erf(x)`, correctly rounded, without the cancellation of
   *        the difference: NaN for NaN, +0 for +∞, 2 for −∞, 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `erfc(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond −2^61 (from `x ≥ 2^31`, or a little below).
   */
  [[nodiscard]] constexpr bigfloat erfc(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode = rounding_mode::nearest_even)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite() && !x.is_negative()) {
      return bigfloat::zero(false, precision);
    }
    const bigfloat two {integer {2}};
    if (x.is_infinite()) {
      return bigfloat {integer {2}, precision};
    }
    if (x.is_zero()) {
      return bigfloat {integer {1}, precision};
    }
    if (x.is_negative() && detail::error_saturated(x, detail::checked_precision(precision))) {
      return detail::nudged(two, false, precision, mode);
    }
    if (!x.is_negative() && detail::leading(x) >= 31) { // x² ≥ 2^62: e^(−x²) below 2^(−2^61)
      throw std::range_error {"erfc: the result's exponent is beyond -2^61"};
    }
    return detail::special_ziv(detail::special::erfc, x, precision, mode);
  }

  /*!
   * \brief The gamma function, correctly rounded: NaN for NaN, −∞ and the negative integers (its poles), +∞ for +∞,
   *        ±∞ for ±0; `(n − 1)!` rounded for a positive integer `n`.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `Γ(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond ±2^61: from `|x| ≥ 2^58` (\ref gamma_limit),
   *         or a little below.
   */
  [[nodiscard]] constexpr bigfloat gamma(const bigfloat& x,
                                         std::size_t     precision,
                                         rounding_mode   mode = rounding_mode::nearest_even)
  {
    if (x.is_nan() || (x.is_infinite() && x.is_negative())) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite() || x.is_zero()) {
      return bigfloat::infinity(x.is_negative(), precision);
    }
    const std::size_t checked {detail::checked_precision(precision)};
    const bool        whole   {x.exponent() >= 0};
    if (whole && x.is_negative()) {
      return bigfloat::nan(precision);
    }
    if (detail::leading(x) >= gamma_limit) {
      throw std::range_error {"gamma: the result's exponent is beyond 2^61"};
    }
    if (whole) {
      // (n − 1)!, m = n − 1, has an odd part of more than m (log2 m − log2 e − 1) > m (bit_width(m) − 4) bits: a
      // rounding boundary of the precision has at most p + 1.
      const auto m     {static_cast<std::uint64_t>(detail::small(x.to_integer())) - 1};
      const auto width {static_cast<std::uint64_t>(std::bit_width(m))};
      if (width <= 4 || m * (width - 4) <= checked) {
        return round(detail::exactly(factorial(m)), precision, mode);
      }
    }
    return detail::special_ziv(detail::special::gamma, x, precision, mode);
  }

  /*!
   * \brief The error function of a ball, `|erf a − erf m| ≤ r · 2/√π · e^(−μ²)`, `μ` the smallest `|a|` (5/4 taken
   *        for 2/√π).
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   */
  [[nodiscard]] constexpr ball erf(const ball& x,
                                   std::size_t precision);

  namespace detail {
    //! \brief A bound of `|erf'|` over a ball: `5/4 · e^(−μ²)`, and below `2^(−2^30)` from `μ ≥ 2^20`.
    //! \param[in] x The ball, finite. \return It.
    [[nodiscard]] constexpr bigfloat error_derivative(const ball& x)
    {
      const bigfloat least {smallest_magnitude(x)};
      bigfloat       ratio {bigfloat::from_parts(integer {5}, -2)};
      if (least.is_zero()) {
        return ratio;
      }
      if (leading(least) >= 20) {
        constexpr std::int64_t far {1073741824}; // 2^30
        return bigfloat::from_parts(integer {1}, -far);
      }
      const bigfloat square {mul(least, least, radius_precision, rounding_mode::toward_negative)};
      return up_mul(ratio, exp(-square, radius_precision, rounding_mode::toward_positive));
    }

    //! \brief The least `x` past which Γ increases, `x₀ ≈ 1.46163`, lies in `(187/128, 47/32)`; `Γ(x₀) > 113/128`.
    //! \param[in] numerator,power The bound `numerator / 2^power`. \return It.
    [[nodiscard]] constexpr bigfloat dyadic_bound(std::int64_t numerator,
                                                  std::int64_t power)
    {
      return bigfloat::from_parts(integer {numerator}, -power);
    }
  } // namespace detail

  [[nodiscard]] constexpr ball erf(const ball& x,
                                   std::size_t precision)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {erf(x.midpoint(), precision)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    return ball::propagated(x, value, precision, detail::error_derivative(x));
  }

  /*!
   * \brief The complementary error function of a ball, `|erfc a − erfc m| ≤ r · 2/√π · e^(−μ²)`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the midpoint's `erfc` leaves the exponent range.
   */
  [[nodiscard]] constexpr ball erfc(const ball& x,
                                    std::size_t precision)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {erfc(x.midpoint(), precision)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    return ball::propagated(x, value, precision, detail::error_derivative(x));
  }

  /*!
   * \brief The gamma function of a ball. Above 0, Γ is decreasing then increasing (its minimum, above 113/128, lies
   *        between 187/128 and 47/32): the ball holds Γ at its ends rounded outward, and that minimum when it holds
   *        the turning point. Below 0, the reflection `π / (sin(πa) Γ(1 − a))` in balls, indeterminate when the
   *        ball meets a pole (a negative integer); a ball that holds 0 is indeterminate.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when a bound leaves the exponent range.
   */
  [[nodiscard]] constexpr ball gamma(const ball& x,
                                     std::size_t precision)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      const bigfloat value {gamma(x.midpoint(), precision)};
      return ball::propagated(x, value, precision, bigfloat {});
    }
    const std::size_t inner {precision + 16};
    const bigfloat    low   {x.lower(inner)};
    if (!(bigfloat {} < low)) {
      if (!(x.upper(inner) < bigfloat {})) { // the pole 0
        return ball::indeterminate(precision);
      }
      const ball one {bigfloat {integer {1}}};
      return div(ball::pi(inner), mul(sin(mul(ball::pi(inner), x, inner), inner), gamma(sub(one, x, inner), inner),
                                      inner), precision);
    }
    const bigfloat high  {x.upper(inner)};
    const bigfloat value {gamma(x.midpoint(), precision)};
    bigfloat       least {gamma(low, inner, rounding_mode::toward_negative)};
    bigfloat       most  {gamma(high, inner, rounding_mode::toward_positive)};
    if (!(detail::dyadic_bound(187, 7) < high)) { // decreasing
      least = gamma(high, inner, rounding_mode::toward_negative);
      most  = gamma(low, inner, rounding_mode::toward_positive);
    }
    else if (low < detail::dyadic_bound(47, 5)) { // the turning point inside, or near
      const bigfloat other {gamma(low, inner, rounding_mode::toward_positive)};
      least = detail::dyadic_bound(113, 7);
      if (most < other) {
        most = other;
      }
    }
    bigfloat       radius {sub(most, value, radius_precision, rounding_mode::toward_positive)};
    const bigfloat below  {sub(value, least, radius_precision, rounding_mode::toward_positive)};
    if (radius < below) {
      radius = below;
    }
    return ball {value, radius};
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_SPECIAL_HPP
