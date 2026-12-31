/*!
 * \file algebraical/real/special.hpp
 * \brief The special functions of `bigfloat` and of balls: the gamma function, the logarithm of its magnitude, the
 *        digamma function and the error functions `erf` and `erfc`, correctly rounded.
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
 * `ln |Γ(x)|` is the same sum without the exponential, so it never leaves the range;
 * `ψ(x) = ψ(z) − Σ_{i < m} 1 / (x + i)`, `ψ(z) = ln z − 1/(2z) − Σ B_2k / (2k z^(2k))` from the same tangent numbers,
 * and the reflection `ψ(x) = ψ(1 − x) − π cot(πx)`.
 *
 * Ziv's loop ends when the value is not a rounding boundary. Exact cases are answered first: `erf(0)`, `erfc(0)`, and
 * `Γ(n)` at a positive integer while `(n − 1)!` could be a boundary of the precision (its odd part has at most
 * `p + 1` bits); past that bound `(n − 1)!` is not one; `ln Γ(1) = ln Γ(2) = 0`. Elsewhere, as MPFR does, the loop
 * relies on these functions not taking a dyadic value, or a midpoint of two, at a dyadic argument that is not an
 * exact case.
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

#include "../core/size.hpp"
#include "../integer/integer.hpp"
#include "ball.hpp"
#include "functions.hpp"
#include "value.hpp"

namespace algebraical::real {
  //! \brief The leading-bit position of `|x|` from which `gamma(x)` leaves the exponent range: from `|x| ≥ 2^56`,
  //! `log2 |Γ(x)| ≥ x (log2 x − log2 e) − 1 > 2^56 · 54` exceeds `2^61`, and `gamma` throws `std::range_error`. Below
  //! it, `|ln Γ(x)| < 2^56 · 40 < 2^62`, so the exponential's multiple of ln 2 fits in 64 bits.
  inline constexpr std::int64_t gamma_limit {56};

  namespace detail {
    /*!
     * \brief A bound of `M(y) = Σ (2y)^n / (1 · 3 ⋯ (2n + 1))` for `y > 0`, in fixed point; its terms are positive.
     *        The upper bound stops at a term of 1 unit and adds it, past the tail: while the next ratio `2y / (2n + 3)`
     *        exceeds 1/2 the terms stay above half of 1 (`ln t_n` is concave in `n`, so its least value there is at an
     *        end, `t_0 = 1` or the last, above 1/2), far above 1 unit; so a term of 1 unit comes where each next ratio
     *        is at most 1/2, and the tail is below it.
     * \param[in] y The argument. \param[in] working The working precision. \param[in] upper Which bound.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat kummer_bound(const bigfloat& y,
                                                  std::size_t     working,
                                                  bool            upper,
                                                  stop_flag       stop = nullptr)
    {
      const std::int64_t scale {signed_bits(working) + guard_bits(working) + 4};
      const auto         point {static_cast<std::size_t>(scale)};
      const integer      twice {to_fixed(times_power_of_two(y, 1), scale, upper)};
      integer            sum   {integer {1} << point};
      integer            term  {sum};
      integer            odd   {1};
      while (integer {1} < term) {
        algebraical::detail::throw_if_stopped(stop);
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
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket exp_over(const bracket& v,
                                             std::size_t    working,
                                             stop_flag      stop = nullptr)
    {
      constexpr std::uint64_t log_two_bits {0xB17217F7D1CF79ABU}; // ⌊2^64 ln 2⌋
      const integer           k            {div(v.lower, bigfloat::from_parts(integer {log_two_bits}, -64), 64)
                                            .to_integer()};
      const bigfloat          multiple     {exactly(k)};
      const std::size_t       wide         {working + multiple.precision() + 8};
      const bracket           times        {multiple_of(multiple, log_two_bracket(wide, stop), wide)};
      const bigfloat          low          {sub(v.lower, times.upper, wide, rounding_mode::toward_negative)};
      const bigfloat          high         {sub(v.upper, times.lower, wide, rounding_mode::toward_positive)};
      const std::int64_t      shift        {small(k)};
      return bracket {.lower = times_power_of_two(exp_bound(low, working + 8, false, stop), shift),
                      .upper = times_power_of_two(exp_bound(high, working + 8, true, stop), shift)};
    }

    //! \brief A bracket of `e^x`. \param[in] x The argument, finite. \param[in] working The working precision.
    //! \return It. \throws std::range_error when a bound's leading bit lies beyond ±2^61.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket exp_at(const bigfloat& x,
                                           std::size_t     working,
                                           stop_flag       stop = nullptr)
    {
      return exp_over(bracket {.lower = x, .upper = x}, working, stop);
    }

    //! \brief A bracket of √π. \param[in] working The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket sqrt_pi_bracket(std::size_t working,
                                                    stop_flag   stop = nullptr)
    {
      const bracket pi {pi_bracket(working, stop)};
      return bracket {.lower = sqrt(pi.lower, working, rounding_mode::toward_negative),
                      .upper = sqrt(pi.upper, working, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `erf(x) = 2x/√π · P` for `x > 0`, `P = e^(−x²) · M(x²)` (in `[1 − x², 1]`, Kummer's
     *        transformation giving `M(1/2, 3/2, −x²)`, which settles a tiny `x` without squaring it); each factor
     *        positive.
     * \param[in] x The argument, finite and positive. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket erf_positive(const bigfloat& x,
                                                 std::size_t     working,
                                                 stop_flag       stop = nullptr)
    {
      const std::size_t wide    {working + 8};
      const bigfloat    one     {integer {1}};
      bracket           product {.lower = sub(one, bigfloat::from_parts(integer {1}, -2 * signed_bits(wide)), wide,
                                              rounding_mode::toward_negative),
                                 .upper = one};
      if (leading(x) >= -signed_bits(wide)) {
        const bigfloat y     {mul(x, x, 2 * x.mantissa().bit_length())};
        const bracket  decay {exp_at(-y, wide, stop)};
        product.lower = mul(decay.lower, kummer_bound(y, wide, false, stop), wide, rounding_mode::toward_negative);
        product.upper = mul(decay.upper, kummer_bound(y, wide, true, stop), wide, rounding_mode::toward_positive);
      }
      const bracket  root  {sqrt_pi_bracket(wide, stop)};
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
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket erfc_positive(const bigfloat& x,
                                                  std::size_t     working,
                                                  stop_flag       stop = nullptr)
    {
      const std::size_t  wide  {working + 8};
      const bigfloat     one   {integer {1}};
      const std::int64_t scale {signed_bits(working) + guard_bits(working) + 8};
      const bigfloat     y     {mul(x, x, 2 * x.mantissa().bit_length())};
      if (y < exactly(integer {scale + 16})) {
        const auto    extra {static_cast<std::size_t>(small(times_power_of_two(y, 1).to_integer(
                                                              rounding_mode::toward_positive))) + 16};
        const bracket whole {erf_positive(x, working + extra, stop)};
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
        algebraical::detail::throw_if_stopped(stop);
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
      const bracket decay {exp_at(-y, wide, stop)};
      const bracket root  {sqrt_pi_bracket(wide, stop)};
      return bracket {.lower = div(mul(decay.lower, from_fixed(sum_l, scale), wide, rounding_mode::toward_negative),
                                   mul(x, root.upper, wide, rounding_mode::toward_positive), wide,
                                   rounding_mode::toward_negative),
                      .upper = div(mul(decay.upper, from_fixed(sum_h, scale), wide, rounding_mode::toward_positive),
                                   mul(x, root.lower, wide, rounding_mode::toward_negative), wide,
                                   rounding_mode::toward_positive)};
    }

    //! \brief Adds the limb `c` into `r` from limb `from` up, the carry rippling, a limb appended past the top.
    //! \param[in,out] r The magnitude, least significant limb first. \param[in] from The position. \param[in] c The limb.
    constexpr void add_limb(std::vector<limb>& r,
                            std::size_t        from,
                            limb               c)
    {
      for (std::size_t i {from}; c != 0 && i < r.size(); ++i) {
        r[i] += c;
        c     = static_cast<limb>(r[i] < c); // the carry out of this limb
      }
      if (c != 0) {
        r.push_back(c);
      }
    }

    /*!
     * \brief The tangent numbers `T_1 … T_n` (1, 2, 16, 272, …: `tan x = Σ T_k x^(2k − 1) / (2k − 1)!`), by Brent and
     *        Harvey's recurrence: `T_k = (k − 1)!`, then for each `k`, `T_j ← (j − k) T_(j − 1) + (j − k + 2) T_j` for
     *        `j ≥ k`. Each step on the limbs in place (a product by a limb, then a product added), without the
     *        temporaries of the integers, which cost five times as much.
     * \param[in] n Their count, at least 1. \return `T_0 = 0`, then them.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr std::vector<integer> tangent_numbers(std::size_t n,
                                                                 stop_flag   stop = nullptr)
    {
      std::vector<std::vector<limb>> t(n + 1);
      t.at(1) = std::vector<limb> {1};
      for (std::size_t k {2}; k <= n; ++k) {
        algebraical::detail::throw_if_stopped(stop);
        t.at(k) = t.at(k - 1);
        add_limb(t.at(k), t.at(k).size(), natural::mul_1(t.at(k), t.at(k), static_cast<limb>(k - 1)));
      }
      for (std::size_t k {2}; k <= n; ++k) {
        algebraical::detail::throw_if_stopped(stop);
        for (std::size_t j {k}; j <= n; ++j) {
          std::vector<limb>&       r {t.at(j)};
          const std::vector<limb>& a {t.at(j - 1)};
          add_limb(r, r.size(), natural::mul_1(r, r, static_cast<limb>(j - k + 2)));
          r.resize(std::max(r.size(), a.size())); // never grows: (j − k + 2) T_j has the limbs of T_(j − 1)
          add_limb(r, a.size(), natural::addmul_1(std::span<limb> {r}.first(a.size()), a, static_cast<limb>(j - k)));
        }
      }
      std::vector<integer> out(n + 1);
      for (std::size_t k {1}; k <= n; ++k) {
        out.at(k) = integer::from_limbs(t.at(k));
      }
      return out;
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

    //! \brief The divisor of `T_k` in a coefficient of Stirling's series: `(2k − 1) 4^k (4^k − 1)` for `ln Γ`
    //! (`B_2k / (2k (2k − 1))`), `4^k (4^k − 1)` for ψ (`B_2k / 2k`). \param[in] k The index. \param[in] digamma
    //! Which. \return It.
    [[nodiscard]] constexpr integer stirling_divisor(std::size_t k,
                                                     bool        digamma)
    {
      const integer four {integer {1} << (2 * k)};
      integer       base {four * (four - integer {1})};
      if (digamma) {
        return base;
      }
      return integer {static_cast<std::uint64_t>((2 * k) - 1)} *base;
    }

    /*!
     * \brief Bounds of Stirling's series for `z ≥ 2 (N + 1)`: `Σ_{k ≤ N} c_k z^(1 − 2k)` for `ln Γ`, `c_k =
     *        B_2k / (2k (2k − 1)) = (−1)^(k − 1) T_k / ((2k − 1) 4^k (4^k − 1))`, or `Σ_{k ≤ N} d_k z^(−2k)` for ψ,
     *        `d_k = B_2k / 2k = (−1)^(k − 1) T_k / (4^k (4^k − 1))`; widened by the term `N + 1`, which bounds the
     *        remainder for real `z`. In fixed point, each term's magnitude from the previous one's by the exact ratio of
     *        the coefficients over `z²`, below 1 (the terms decrease there), so that rounding errors shrink instead of
     *        growing with `|B_2k|`; each rounded toward the bound it moves.
     * \param[in] z The argument. \param[in] tangent `T_0 … T_(N + 1)`. \param[in] working The working precision.
     *            \param[in] digamma Which series.
     * \return Them.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket stirling_series(const bigfloat&             z,
                                                    const std::vector<integer>& tangent,
                                                    std::size_t                 working,
                                                    bool                        digamma,
                                                    stop_flag                   stop = nullptr)
    {
      const std::int64_t scale    {signed_bits(working) + guard_bits(working)};
      const auto         point    {static_cast<std::size_t>(scale)};
      const bigfloat     one      {integer {1}};
      const integer      square_l {to_fixed(div(one, mul(z, z, point, rounding_mode::toward_positive), point,
                                                rounding_mode::toward_negative), scale, false)};
      const integer      square_h {to_fixed(div(one, mul(z, z, point, rounding_mode::toward_negative), point,
                                                rounding_mode::toward_positive), scale, true)};
      // The first term, 1 / (12 z) or 1 / (12 z²).
      bigfloat divisor_l {mul(z, exactly(integer {12}), point, rounding_mode::toward_positive)};
      bigfloat divisor_h {mul(z, exactly(integer {12}), point, rounding_mode::toward_negative)};
      if (digamma) {
        divisor_l = mul(divisor_l, z, point, rounding_mode::toward_positive);
        divisor_h = mul(divisor_h, z, point, rounding_mode::toward_negative);
      }
      integer           term_l {to_fixed(div(one, divisor_l, point, rounding_mode::toward_negative), scale, false)};
      integer           term_h {to_fixed(div(one, divisor_h, point, rounding_mode::toward_positive), scale, true)};
      integer           sum_l  {term_l};
      integer           sum_h  {term_h};
      const std::size_t last   {tangent.size() - 1};
      for (std::size_t k {2}; k <= last; ++k) {
        algebraical::detail::throw_if_stopped(stop);
        const integer above {tangent.at(k) * stirling_divisor(k - 1, digamma)};
        const integer below {tangent.at(k - 1) * stirling_divisor(k, digamma)};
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

    //! \brief The setting of Stirling's series for a bracket of an argument `a`: the shift `m` that brings `a + m` to
    //! `2 (N + 1)`, the series' working precision, `z = a + m`'s bounds and the tangent numbers.
    struct stirling_setting
    {
      std::uint64_t        shift {0}; //!< `m`.
      std::size_t          wide  {0}; //!< The working precision of the series.
      bigfloat             z_l;       //!< A lower bound of `z`.
      bigfloat             z_h;       //!< An upper bound of `z`.
      std::vector<integer> tangent;   //!< `T_0 … T_(N + 1)`.
    };

    /*!
     * \brief The setting of Stirling's series for `a` (positive, or a negative point that is not an integer). Its
     *        working precision passes the bits of `z ln z` when the result needs `ln Γ(z)` to absolute accuracy (Γ,
     *        through an exponential) or when the shift's terms may cancel it.
     * \param[in] a The argument's bracket. \param[in] working The working precision. \param[in] absolute Whether
     *            absolute accuracy is needed without a shift.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr stirling_setting stirling_setup(const bracket& a,
                                                            std::size_t    working,
                                                            bool           absolute,
                                                            stop_flag      stop = nullptr)
    {
      const std::uint64_t least {stirling_least(working)};
      std::uint64_t       shift {0};
      if (a.lower < exactly(integer {least})) {
        shift = least - static_cast<std::uint64_t>(small(a.lower.to_integer(rounding_mode::toward_negative)));
      }
      std::size_t extra {static_cast<std::size_t>(std::bit_width(shift)) + 16};
      if (absolute || shift > 0) {
        const auto        lead {algebraical::detail::checked_size(std::max<std::int64_t>(leading(a.upper), 0))};
        const std::size_t bits {std::max<std::size_t>(lead, static_cast<std::size_t>(std::bit_width(least))) + 2};
        extra += bits + static_cast<std::size_t>(std::bit_width(bits));
      }
      const std::size_t wide   {working + extra};
      const bigfloat    offset {exactly(integer {shift})};
      return stirling_setting {.shift   = shift,
                               .wide    = wide,
                               .z_l     = add(a.lower, offset, wide, rounding_mode::toward_negative),
                               .z_h     = add(a.upper, offset, wide, rounding_mode::toward_positive),
                               .tangent = tangent_numbers(stirling_terms(working) + 1, stop)};
    }

    //! \brief A bracket of `ln(Γ(z) / √(2π))` from the setting, `ln Γ` increasing past 2: each bound at its end of
    //! `z`. \param[in] setting The setting. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket log_gamma_scaled(const stirling_setting& setting,
                                                     stop_flag               stop = nullptr)
    {
      const bracket log_z    {log_over(bracket {.lower = setting.z_l, .upper = setting.z_h}, setting.wide, stop)};
      const bracket series_l {stirling_series(setting.z_l, setting.tangent, setting.wide, false, stop)};
      bracket       series_h {series_l};
      if (!(setting.z_l == setting.z_h)) {
        series_h = stirling_series(setting.z_h, setting.tangent, setting.wide, false, stop);
      }
      return bracket {.lower = stirling_bound(setting.z_l, log_z.lower, series_l.lower, setting.wide, false),
                      .upper = stirling_bound(setting.z_h, log_z.upper, series_h.upper, setting.wide, true)};
    }

    //! \brief A bracket of a magnitude, and the sign of the value. \note Of a product or of a sine.
    struct signed_bracket
    {
      bracket magnitude;          //!< The magnitude's bracket.
      bool    negative {false};   //!< Whether the value is negative.
    };

    /*!
     * \brief The product `a (a + 1) ⋯ (a + m − 1)` over a bracket of `a` (positive, or a negative point that is not an
     *        integer): each factor keeps its sign under directed rounding, and its magnitude is bounded both ways.
     * \param[in] a The bracket. \param[in] shift `m`. \param[in] wide The working precision.
     * \return Its magnitude's bracket and its sign; 1 for `m = 0`.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr signed_bracket shift_product(const bracket& a,
                                                         std::uint64_t  shift,
                                                         std::size_t    wide,
                                                         stop_flag      stop = nullptr)
    {
      bigfloat product_l {integer {1}};
      bigfloat product_h {integer {1}};
      bool     negative  {false};
      for (std::uint64_t i {0}; i < shift; ++i) {
        algebraical::detail::throw_if_stopped(stop);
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
      return signed_bracket {.magnitude = bracket {.lower = product_l, .upper = product_h}, .negative = negative};
    }

    /*!
     * \brief The sum `Σ_{i < m} 1 / (a + i)` over a bracket of `a` (positive, or a negative point that is not an
     *        integer): each factor keeps its sign under directed rounding, and `1 / v` decreases on each side of 0.
     * \param[in] a The bracket. \param[in] shift `m`. \param[in] wide The working precision.
     * \return Its bracket.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket reciprocal_sum(const bracket& a,
                                                   std::uint64_t  shift,
                                                   std::size_t    wide,
                                                   stop_flag      stop = nullptr)
    {
      const bigfloat one  {integer {1}};
      bigfloat       low  {};
      bigfloat       high {};
      for (std::uint64_t i {0}; i < shift; ++i) {
        algebraical::detail::throw_if_stopped(stop);
        const bigfloat step {exactly(integer {i})};
        low  = add(low, div(one, add(a.upper, step, wide, rounding_mode::toward_positive), wide,
                            rounding_mode::toward_negative), wide, rounding_mode::toward_negative);
        high = add(high, div(one, add(a.lower, step, wide, rounding_mode::toward_negative), wide,
                             rounding_mode::toward_positive), wide, rounding_mode::toward_positive);
      }
      return bracket {.lower = low, .upper = high};
    }

    //! \brief A bracket of `ln v` over a bracket of positive values, ln being increasing: in one pass when both
    //! bounds share their power of two. \param[in] v The bracket. \param[in] wide The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket log_positive(const bracket& v,
                                                 std::size_t    wide,
                                                 stop_flag      stop = nullptr)
    {
      return log_over(v, wide, stop);
    }

    //! \brief A bracket of `√(2π)`. \param[in] wide The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket sqrt_two_pi_bracket(std::size_t wide,
                                                        stop_flag   stop = nullptr)
    {
      const bracket pi {pi_bracket(wide, stop)};
      return bracket {.lower = sqrt(times_power_of_two(pi.lower, 1), wide, rounding_mode::toward_negative),
                      .upper = sqrt(times_power_of_two(pi.upper, 1), wide, rounding_mode::toward_positive)};
    }

    //! \brief `x = n + r`, `n` the nearest integer and `r` exact, with brackets of `sin(πr/2)` and `cos(πr/2)`
    //! (`|πr/2| ≤ π/4`, where the cosine is positive), for the reflections.
    struct half_angle
    {
      bigfloat r;              //!< `x − n`.
      bool     odd {false};    //!< Whether `n` is odd.
      bracket  sine;           //!< `sin(πr/2)`.
      bracket  cosine;         //!< `cos(πr/2)`.
    };

    //! \brief The half angle of `x`. \param[in] x The argument, not an integer. \param[in] wide The working
    //! precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr half_angle half_angle_of(const bigfloat& x,
                                                     std::size_t     wide,
                                                     stop_flag       stop = nullptr)
    {
      const integer  n     {x.to_integer()};
      const bigfloat r     {sub(x, exactly(n), x.mantissa().bit_length() + 2)};
      const bracket  angle {multiple_of(times_power_of_two(r, -1), pi_bracket(wide, stop), wide)};
      const auto [sine, cosine] {sine_cosine_over(angle, wide, stop)};
      return half_angle {.r      = r,
                         .odd    = !div_rem(n, integer {2}, rounding::floor).remainder.is_zero(),
                         .sine   = sine,
                         .cosine = cosine};
    }

    //! \brief `|sin(πx)| = 2 |sin(πr/2)| cos(πr/2)`, and its sign, `(−1)^n` times r's. \param[in] h The half angle.
    //! \param[in] wide The working precision. \return Them.
    [[nodiscard]] constexpr signed_bracket sine_of(const half_angle& h,
                                                   std::size_t       wide)
    {
      bracket half {.lower = h.sine.lower, .upper = h.sine.upper};
      if (h.r.is_negative()) {
        half = negated(h.sine);
      }
      return signed_bracket {
        .magnitude = bracket {.lower = times_power_of_two(mul(half.lower, h.cosine.lower, wide,
                                                              rounding_mode::toward_negative), 1),
                              .upper = times_power_of_two(mul(half.upper, h.cosine.upper, wide,
                                                              rounding_mode::toward_positive), 1)},
        .negative  = h.odd != h.r.is_negative()};
    }

    /*!
     * \brief A bracket of `Γ(a) = √(2π) · exp(ln(Γ(z) / √(2π))) / (a (a + 1) ⋯ (a + m − 1))` over a bracket of `a`
     *        (positive, or a negative point that is not an integer).
     * \param[in] a The argument's bracket. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket gamma_shifted(const bracket& a,
                                                  std::size_t    working,
                                                  stop_flag      stop = nullptr)
    {
      const stirling_setting setting {stirling_setup(a, working, true, stop)};
      const bracket          scaled  {exp_over(log_gamma_scaled(setting, stop), setting.wide, stop)};
      const bracket          root    {sqrt_two_pi_bracket(setting.wide, stop)};
      const signed_bracket   product {shift_product(a, setting.shift, setting.wide, stop)};
      bracket                out     {.lower = div(mul(scaled.lower, root.lower, setting.wide,
                                                       rounding_mode::toward_negative), product.magnitude.upper,
                                                   setting.wide, rounding_mode::toward_negative),
                                      .upper = div(mul(scaled.upper, root.upper, setting.wide,
                                                       rounding_mode::toward_positive), product.magnitude.lower,
                                                   setting.wide, rounding_mode::toward_positive)};
      if (product.negative) {
        return negated(out);
      }
      return out;
    }

    //! \brief Whether `x` takes the shift (above `−2 (N + 1)`), not the reflection. \param[in] x The argument.
    //! \param[in] working The working precision. \return Whether.
    [[nodiscard]] constexpr bool shifted_range(const bigfloat& x,
                                               std::size_t     working)
    {
      return !x.is_negative() || exactly(-integer {stirling_least(working)}) < x;
    }

    //! \brief The bracket of `1 − x`. \param[in] x The value. \param[in] wide The working precision. \return It.
    [[nodiscard]] constexpr bracket complement(const bigfloat& x,
                                               std::size_t     wide)
    {
      const bigfloat one {integer {1}};
      return bracket {.lower = sub(one, x, wide, rounding_mode::toward_negative),
                      .upper = sub(one, x, wide, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `Γ(x)` for a finite `x` that is not a pole: the shift above `−2 (N + 1)`, the reflection
     *        `Γ(x) = π / (sin(πx) Γ(1 − x))` below.
     * \param[in] x The argument. \param[in] working The working precision.
     * \return It.
     * \throws std::range_error when a bound's leading bit lies beyond ±2^61.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket gamma_bracket(const bigfloat& x,
                                                  std::size_t     working,
                                                  stop_flag       stop = nullptr)
    {
      if (shifted_range(x, working)) {
        return gamma_shifted(bracket {.lower = x, .upper = x}, working, stop);
      }
      const std::size_t    wide      {working + 16};
      const signed_bracket sine      {sine_of(half_angle_of(x, wide, stop), wide)};
      const bracket        reflected {gamma_shifted(complement(x, wide), working, stop)};
      const bracket        pi        {pi_bracket(wide, stop)};
      bracket              out       {.lower = div(pi.lower, mul(sine.magnitude.upper, reflected.upper, wide,
                                                                 rounding_mode::toward_positive), wide,
                                                   rounding_mode::toward_negative),
                                      .upper = div(pi.upper, mul(sine.magnitude.lower, reflected.lower, wide,
                                                                 rounding_mode::toward_negative), wide,
                                                   rounding_mode::toward_positive)};
      if (sine.negative) {
        return negated(out);
      }
      return out;
    }

    /*!
     * \brief A bracket of `ln |Γ(a)| = ln(Γ(z) / √(2π)) + ln(√(2π) / |a (a + 1) ⋯ (a + m − 1)|)` over a bracket of `a`
     *        (positive, or a negative point that is not an integer), with one logarithm besides `ln z`; no exponential,
     *        so no range to leave.
     * \param[in] a The argument's bracket. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket log_gamma_shifted(const bracket& a,
                                                      std::size_t    working,
                                                      stop_flag      stop = nullptr)
    {
      const stirling_setting setting {stirling_setup(a, working, false, stop)};
      const std::size_t      wide    {setting.wide};
      const bracket          scaled  {log_gamma_scaled(setting, stop)};
      const bracket          root    {sqrt_two_pi_bracket(wide, stop)};
      const bracket          product {shift_product(a, setting.shift, wide, stop).magnitude};
      const bracket          ratio   {log_positive(bracket {.lower = div(root.lower, product.upper, wide,
                                                                         rounding_mode::toward_negative),
                                                            .upper = div(root.upper, product.lower, wide,
                                                                         rounding_mode::toward_positive)}, wide, stop)};
      return bracket {.lower = add(scaled.lower, ratio.lower, wide, rounding_mode::toward_negative),
                      .upper = add(scaled.upper, ratio.upper, wide, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `ln |Γ(x)|` for a finite `x` that is not a pole: the shift above `−2 (N + 1)`, the
     *        reflection `ln(π / |sin(πx)|) − ln Γ(1 − x)` below.
     * \param[in] x The argument. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket log_gamma_bracket(const bigfloat& x,
                                                      std::size_t     working,
                                                      stop_flag       stop = nullptr)
    {
      if (shifted_range(x, working)) {
        return log_gamma_shifted(bracket {.lower = x, .upper = x}, working, stop);
      }
      const std::size_t wide      {working + 16};
      const bracket     sine      {sine_of(half_angle_of(x, wide, stop), wide).magnitude};
      const bracket     ratio     {log_positive(quotient(pi_bracket(wide, stop), sine, wide), wide, stop)};
      const bracket     reflected {log_gamma_shifted(complement(x, wide), working, stop)};
      return bracket {.lower = sub(ratio.lower, reflected.upper, wide, rounding_mode::toward_negative),
                      .upper = sub(ratio.upper, reflected.lower, wide, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `ψ(a) = ψ(z) − Σ_{i < m} 1 / (a + i)` over a bracket of `a` (positive, or a negative point
     *        that is not an integer), `ψ(z) = ln z − 1 / (2z) − Σ B_2k / (2k z^(2k))` increasing, each bound at its
     *        end of `z`.
     * \param[in] a The argument's bracket. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket digamma_shifted(const bracket& a,
                                                    std::size_t    working,
                                                    stop_flag      stop = nullptr)
    {
      const stirling_setting setting  {stirling_setup(a, working, false, stop)};
      const std::size_t      wide     {setting.wide};
      const bigfloat         one      {integer {1}};
      const bracket          log_z    {log_over(bracket {.lower = setting.z_l, .upper = setting.z_h}, wide, stop)};
      const bracket          series_l {stirling_series(setting.z_l, setting.tangent, wide, true, stop)};
      bracket                series_h {series_l};
      if (!(setting.z_l == setting.z_h)) {
        series_h = stirling_series(setting.z_h, setting.tangent, wide, true, stop);
      }
      const bracket          sum      {reciprocal_sum(a, setting.shift, wide, stop)};
      const bigfloat         half_l   {div(one, times_power_of_two(setting.z_l, 1), wide, rounding_mode::toward_positive)};
      const bigfloat         half_h   {div(one, times_power_of_two(setting.z_h, 1), wide, rounding_mode::toward_negative)};
      const bigfloat         low      {sub(sub(log_z.lower, half_l, wide, rounding_mode::toward_negative), series_l.upper,
                                           wide, rounding_mode::toward_negative)};
      const bigfloat         high     {sub(sub(log_z.upper, half_h, wide, rounding_mode::toward_positive), series_h.lower,
                                           wide, rounding_mode::toward_positive)};
      return bracket {.lower = sub(low, sum.upper, wide, rounding_mode::toward_negative),
                      .upper = sub(high, sum.lower, wide, rounding_mode::toward_positive)};
    }

    /*!
     * \brief A bracket of `ψ(x)` for a finite `x` that is not a pole: the shift above `−2 (N + 1)`, the reflection
     *        `ψ(x) = ψ(1 − x) − π cot(πx)` below, `cot(πx) = cot(πr) = cos(πr) / sin(πr)` with `sin(πr) = 2sc` and
     *        `cos(πr) = 1 − 2s²` from `s = sin(πr/2)`, `c = cos(πr/2)`; `cot(πr)` has r's sign.
     * \param[in] x The argument. \param[in] working The working precision.
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bracket digamma_bracket(const bigfloat& x,
                                                    std::size_t     working,
                                                    stop_flag       stop = nullptr)
    {
      if (shifted_range(x, working)) {
        return digamma_shifted(bracket {.lower = x, .upper = x}, working, stop);
      }
      const std::size_t    wide     {working + 16};
      const bigfloat       one      {integer {1}};
      const half_angle     half     {half_angle_of(x, wide, stop)};
      const signed_bracket sine     {sine_of(half, wide)};
      bracket              s        {.lower = half.sine.lower, .upper = half.sine.upper};
      if (half.r.is_negative()) {
        s = negated(half.sine);
      }
      const bracket        cosine   {.lower = sub(one, times_power_of_two(mul(s.upper, s.upper, wide,
                                                                              rounding_mode::toward_positive), 1),
                                                  wide, rounding_mode::toward_negative),
                                     .upper = sub(one, times_power_of_two(mul(s.lower, s.lower, wide,
                                                                              rounding_mode::toward_negative), 1),
                                                  wide, rounding_mode::toward_positive)};
      const bracket        cotangent {quotient(cosine, sine.magnitude, wide)};
      const bracket        pi        {pi_bracket(wide, stop)};
      const bracket        product   {.lower = mul(pi.lower, cotangent.lower, wide, rounding_mode::toward_negative),
                                      .upper = mul(pi.upper, cotangent.upper, wide, rounding_mode::toward_positive)};
      const bracket        reflected {digamma_shifted(complement(x, wide), working, stop)};
      if (half.r.is_negative()) { // − π cot(πx) = + π |cot(πr)|
        return bracket {.lower = add(reflected.lower, product.lower, wide, rounding_mode::toward_negative),
                        .upper = add(reflected.upper, product.upper, wide, rounding_mode::toward_positive)};
      }
      return bracket {.lower = sub(reflected.lower, product.upper, wide, rounding_mode::toward_negative),
                      .upper = sub(reflected.upper, product.lower, wide, rounding_mode::toward_positive)};
    }

    //! \brief The functions that `special_ziv` rounds.
    enum class special : std::uint8_t
    {
      gamma,   //!< `Γ(x)`.
      lgamma,  //!< `ln |Γ(x)|`.
      digamma, //!< `ψ(x)`.
      erf,     //!< `erf(x)`.
      erfc     //!< `erfc(x)`.
    };

    //! \brief The call's bracket at a working precision. \param[in] function The function. \param[in] x The argument.
    //! \param[in] working The working precision. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bracket evaluate_special(special         function,
                                                     const bigfloat& x,
                                                     std::size_t     working,
                                                     stop_flag       stop = nullptr)
    {
      if (function == special::gamma) {
        return gamma_bracket(x, working, stop);
      }
      if (function == special::lgamma) {
        return log_gamma_bracket(x, working, stop);
      }
      if (function == special::digamma) {
        return digamma_bracket(x, working, stop);
      }
      if (function == special::erf) {
        if (x.is_negative()) {
          return negated(erf_positive(-x, working, stop));
        }
        return erf_positive(x, working, stop);
      }
      if (x.is_negative()) {
        const bracket  whole {erf_positive(-x, working, stop)};
        const bigfloat one   {integer {1}};
        return bracket {.lower = add(one, whole.lower, working + 8, rounding_mode::toward_negative),
                        .upper = add(one, whole.upper, working + 8, rounding_mode::toward_positive)};
      }
      return erfc_positive(x, working, stop);
    }

    /*!
     * \brief The correctly rounded value of a special function, from brackets at growing working precisions (Ziv's
     *        strategy), as `ziv` has it for the elementary functions.
     * \param[in] function The function. \param[in] x The argument. \param[in] precision The result's precision.
     * \param[in] mode The rounding.
     * \return The value rounded.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr bigfloat special_ziv(special         function,
                                                 const bigfloat& x,
                                                 std::size_t     precision,
                                                 rounding_mode   mode,
                                                 stop_flag       stop = nullptr)
    {
      constexpr std::size_t   guard   {16};
      std::size_t             working {checked_precision(precision) + guard};
      std::optional<bigfloat> found;
      while (!found.has_value()) {
        algebraical::detail::throw_if_stopped(stop);
        const bracket  bounds {evaluate_special(function, x, working, stop)};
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

    //! \brief Whether `x` is a power of two, so that `1/x` is exact, below `2^(−p − 4)`, where `Γ(x)` and `ψ(x)`
    //! differ from `±1/x` by less than a quarter of its last place. \param[in] x The argument, finite and nonzero.
    //! \param[in] precision The result's precision. \return Whether.
    [[nodiscard]] constexpr bool reciprocal_settled(const bigfloat& x,
                                                    std::size_t     precision)
    {
      return x.mantissa().bit_length() == 1 && leading(x) < -signed_bits(precision) - 4;
    }
  } // namespace detail

  /*!
   * \brief The error function `erf(x) = 2/√π ∫₀ˣ e^(−t²) dt`, correctly rounded: NaN for NaN, ±1 for ±∞, ±0 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `erf(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat erf(const bigfloat& x,
                                       std::size_t     precision,
                                       rounding_mode   mode       = rounding_mode::nearest_even,
                                       stop_flag       stop       = nullptr)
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
    return detail::special_ziv(detail::special::erf, x, precision, mode, stop);
  }

  /*!
   * \brief The complementary error function `erfc(x) = 1 − erf(x)`, correctly rounded, without the cancellation of
   *        the difference: NaN for NaN, +0 for +∞, 2 for −∞, 1 for ±0.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `erfc(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond −2^61 (from `x ≥ 2^31`, or a little below).
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat erfc(const bigfloat& x,
                                        std::size_t     precision,
                                        rounding_mode   mode       = rounding_mode::nearest_even,
                                        stop_flag       stop       = nullptr)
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
    if (detail::leading(x) < -detail::signed_bits(detail::checked_precision(precision)) - 4) {
      // erfc x = 1 − 2x/√π + …, |2x/√π| < 2^(−p − 3): below a quarter of a unit of the last place on either side of 1.
      return detail::nudged(bigfloat {integer {1}}, x.is_negative(), precision, mode);
    }
    if (x.is_negative() && detail::error_saturated(x, detail::checked_precision(precision))) {
      return detail::nudged(two, false, precision, mode);
    }
    if (!x.is_negative() && detail::leading(x) >= 31) { // x² ≥ 2^62: e^(−x²) below 2^(−2^61)
      throw std::range_error {"erfc: the result's exponent is beyond -2^61"};
    }
    return detail::special_ziv(detail::special::erfc, x, precision, mode, stop);
  }

  /*!
   * \brief The gamma function, correctly rounded: NaN for NaN, −∞ and the negative integers (its poles), +∞ for +∞,
   *        ±∞ for ±0; `(n − 1)!` rounded for a positive integer `n`.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `Γ(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the result's leading bit lies beyond ±2^61: from `|x| ≥ 2^56` (\ref gamma_limit),
   *         or a little below.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat gamma(const bigfloat& x,
                                         std::size_t     precision,
                                         rounding_mode   mode       = rounding_mode::nearest_even,
                                         stop_flag       stop       = nullptr)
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
    if (detail::reciprocal_settled(x, checked)) { // Γ(x) = 1/x − γ + …
      return detail::nudged(bigfloat::from_parts(integer {x.is_negative() ? -1 : 1}, -detail::leading(x)), x.is_negative(),
                            precision, mode);
    }
    return detail::special_ziv(detail::special::gamma, x, precision, mode, stop);
  }

  /*!
   * \brief The logarithm of the gamma function's magnitude, `ln |Γ(x)|`, correctly rounded: NaN for NaN, +∞ for ±∞
   *        and at the poles (0 and the negative integers), +0 at 1 and 2. The result stays in range, but Stirling's
   *        series squares its argument: from `|x| = 2^(2^60 + 1)` on, that square leaves the exponents' range.
   * \param[in] x The argument. \param[in] precision The result's precision. \param[in] mode The rounding.
   * \return `ln |Γ(x)|`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision. \throws std::range_error for
   *         `|x| ≥ 2^(2^60 + 1)` (see above).
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat lgamma(const bigfloat& x,
                                          std::size_t     precision,
                                          rounding_mode   mode       = rounding_mode::nearest_even,
                                          stop_flag       stop       = nullptr)
  {
    if (x.is_nan()) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite() || x.is_zero() || (x.is_negative() && x.exponent() >= 0)) {
      return bigfloat::infinity(false, precision);
    }
    static_cast<void>(detail::checked_precision(precision));
    if (x == bigfloat {integer {1}} || x == bigfloat {integer {2}}) {
      return bigfloat::zero(false, precision);
    }
    return detail::special_ziv(detail::special::lgamma, x, precision, mode, stop);
  }

  /*!
   * \brief The digamma function `ψ(x) = Γ'(x) / Γ(x)`, correctly rounded: NaN for NaN, −∞ and the negative integers,
   *        +∞ for +∞, ∓∞ for ±0.
   * \param[in] x The argument.
   * \param[in] precision The result's precision.
   * \param[in] mode The rounding.
   * \param[in] stop Polled at each term of the series; null for none.
   * \return `ψ(x)`.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision. \throws std::range_error for
   *         `|x| ≥ 2^(2^60 − 1)`, where Stirling's series squares its argument past the exponents' range.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bigfloat digamma(const bigfloat& x,
                                           std::size_t     precision,
                                           rounding_mode   mode       = rounding_mode::nearest_even,
                                           stop_flag       stop       = nullptr)
  {
    if (x.is_nan() || (x.is_infinite() && x.is_negative()) || (x.is_negative() && !x.is_zero() && x.exponent() >= 0)) {
      return bigfloat::nan(precision);
    }
    if (x.is_infinite() || x.is_zero()) {
      return bigfloat::infinity(!x.is_infinite() && !x.is_negative(), precision);
    }
    if (detail::reciprocal_settled(x, detail::checked_precision(precision))) { // ψ(x) = −1/x − γ + …
      return detail::nudged(bigfloat::from_parts(integer {x.is_negative() ? 1 : -1}, -detail::leading(x)), !x.is_negative(),
                            precision, mode);
    }
    return detail::special_ziv(detail::special::digamma, x, precision, mode, stop);
  }

  /*!
   * \brief The error function of a ball, `|erf a − erf m| ≤ r · 2/√π · e^(−μ²)`, `μ` the smallest `|a|` (5/4 taken
   *        for 2/√π).
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball erf(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop = nullptr);

  namespace detail {
    //! \brief A bound of `|erf'|` over a ball: `5/4 · e^(−μ²)`, and below `2^(−2^30)` from `μ ≥ 2^20`.
    //! \param[in] x The ball, finite. \return It.
    //! \param[in] stop Polled by the series at each term, or passed on; null for none.
    [[nodiscard]] constexpr bigfloat error_derivative(const ball& x,
                                                      stop_flag   stop = nullptr)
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
      return up_mul(ratio, exp(-square, radius_precision, rounding_mode::toward_positive, stop));
    }
  } // namespace detail

  [[nodiscard]] constexpr ball erf(const ball& x,
                                   std::size_t precision,
                                   stop_flag   stop)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {erf(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    return ball::propagated(x, value, precision, detail::error_derivative(x, stop));
  }

  /*!
   * \brief The complementary error function of a ball, `|erfc a − erfc m| ≤ r · 2/√π · e^(−μ²)`.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when the midpoint's `erfc` leaves the exponent range.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball erfc(const ball& x,
                                    std::size_t precision,
                                    stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    const bigfloat value {erfc(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
    if (x.is_exact()) {
      return ball::propagated(x, value, precision, bigfloat {});
    }
    return ball::propagated(x, value, precision, detail::error_derivative(x, stop));
  }

  namespace detail {
    //! \brief The ball of a value between two bounds: the value, and the larger distance to them as the radius.
    //! \param[in] value The midpoint. \param[in] least,most The bounds. \return It.
    [[nodiscard]] constexpr ball ball_between(const bigfloat& value,
                                              const bigfloat& least,
                                              const bigfloat& most)
    {
      bigfloat       radius {sub(most, value, radius_precision, rounding_mode::toward_positive)};
      const bigfloat below  {sub(value, least, radius_precision, rounding_mode::toward_positive)};
      if (radius < below) {
        radius = below;
      }
      return ball {value, radius};
    }

    /*!
     * \brief A ball of a function convex over `[low, high]` (Γ above 0, `ln |Γ|` between two poles), for a ball `[μ ±
     *        r]` within: its largest value is at an end, and its least is at least `2 f(μ) − max(f(μ − r), f(μ + r))`
     *        (convexity at μ, between the least's point and its reflection about μ, which lies in the ball too); each
     *        rounded outward.
     * \param[in] x The ball. \param[in] low,high Its bounds. \param[in] precision The midpoint's precision.
     *            \param[in] logarithm Whether `ln |Γ|` (else Γ).
     * \return It.
     * \param[in] stop Polled by the series at each term, or passed on; null for none.
     */
    [[nodiscard]] constexpr ball convex_ball(const ball&     x,
                                             const bigfloat& low,
                                             const bigfloat& high,
                                             std::size_t     precision,
                                             bool            logarithm,
                                             stop_flag       stop = nullptr)
    {
      const std::size_t inner {precision + 16};
      const auto        f     {[logarithm, stop](const bigfloat& t, std::size_t p, rounding_mode mode) {
                                 if (logarithm) {
                                   return lgamma(t, p, mode, stop);
                                 }
                                 return gamma(t, p, mode, stop);
                               }};
      bigfloat          most  {f(low, inner, rounding_mode::toward_positive)};
      const bigfloat    other {f(high, inner, rounding_mode::toward_positive)};
      if (most < other) {
        most = other;
      }
      // f at the midpoint once: its lower bound, and the ball's midpoint rounded from it (any midpoint will do,
      // the radius reaching both bounds).
      const bigfloat    at_mid {f(x.midpoint(), inner, rounding_mode::toward_negative)};
      const bigfloat    least  {sub(times_power_of_two(at_mid, 1), most, inner, rounding_mode::toward_negative)};
      return ball_between(round(at_mid, precision), least, most);
    }

    //! \brief Whether `[low, high]` meets a pole of Γ (0 or a negative integer): the largest pole at most `high`,
    //! `min(⌊high⌋, 0)`, at least `low`. \param[in] low,high The bounds. \return Whether.
    [[nodiscard]] constexpr bool meets_pole(const bigfloat& low,
                                            const bigfloat& high)
    {
      if (bigfloat {} < low) {
        return false;
      }
      integer pole {high.to_integer(rounding_mode::toward_negative)};
      if (integer {} < pole) {
        pole = integer {};
      }
      return !(exactly(pole) < low);
    }
  } // namespace detail

  /*!
   * \brief The gamma function of a ball: above 0, where it is convex, by \ref detail::convex_ball; below 0
   *        the reflection `π / (sin(πa) Γ(1 − a))` in balls, indeterminate when the ball meets a pole (a negative
   *        integer); a ball that holds 0 is indeterminate.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \throws std::range_error when a bound leaves the exponent range.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball gamma(const ball& x,
                                     std::size_t precision,
                                     stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      const bigfloat value {gamma(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
      return ball::propagated(x, value, precision, bigfloat {});
    }
    const std::size_t inner {precision + 16};
    const bigfloat    low   {x.lower(inner)};
    if (bigfloat {} < low) {
      return detail::convex_ball(x, low, x.upper(inner), precision, false, stop);
    }
    if (!(x.upper(inner) < bigfloat {})) { // the pole 0
      return ball::indeterminate(precision);
    }
    const ball one {bigfloat {integer {1}}};
    return div(ball::pi(inner, stop), mul(sin(mul(ball::pi(inner, stop), x, inner), inner, stop), gamma(sub(one, x, inner), inner, stop),
                                          inner), precision);
  }

  /*!
   * \brief `ln |Γ|` of a ball that meets no pole: convex between the poles (`ψ' > 0`), so \ref detail::convex_ball
   *        bounds it. Indeterminate when the ball meets a pole.
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball lgamma(const ball& x,
                                      std::size_t precision,
                                      stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      const bigfloat value {lgamma(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
      return ball::propagated(x, value, precision, bigfloat {});
    }
    const std::size_t inner {precision + 16};
    const bigfloat    low   {x.lower(inner)};
    const bigfloat    high  {x.upper(inner)};
    if (detail::meets_pole(low, high)) {
      return ball::indeterminate(precision);
    }
    return detail::convex_ball(x, low, high, precision, true, stop);
  }

  /*!
   * \brief The digamma function of a ball: ψ increases between its poles, so the ball holds ψ at its ends rounded
   *        outward; indeterminate when it meets a pole (0 or a negative integer).
   * \param[in] x The ball. \param[in] precision The midpoint's precision.
   * \return It.
   * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
   * \param[in] stop Polled at each term of the series; null for none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr ball digamma(const ball& x,
                                       std::size_t precision,
                                       stop_flag   stop = nullptr)
  {
    if (!x.is_finite()) {
      return ball::indeterminate(precision);
    }
    if (x.is_exact()) {
      const bigfloat value {digamma(x.midpoint(), precision, rounding_mode::nearest_even, stop)};
      return ball::propagated(x, value, precision, bigfloat {});
    }
    const std::size_t inner {precision + 16};
    const bigfloat    low   {x.lower(inner)};
    const bigfloat    high  {x.upper(inner)};
    if (detail::meets_pole(low, high)) {
      return ball::indeterminate(precision);
    }
    return detail::ball_between(digamma(x.midpoint(), precision, rounding_mode::nearest_even, stop), digamma(low, inner, rounding_mode::toward_negative, stop),
                                digamma(high, inner, rounding_mode::toward_positive, stop));
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_SPECIAL_HPP
