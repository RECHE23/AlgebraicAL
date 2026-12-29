/*!
 * \file algebraical/core/limb.hpp
 * \brief The word arithmetic every multiprecision algorithm rests on: a limb is a `std::uint64_t`. This header gives
 *        its addition with carry, its subtraction with borrow, its double-width product, and its division of a
 *        double-width dividend by a reciprocal (Möller and Granlund, *Improved division by invariant integers*,
 *        IEEE Trans. Computers 60(2), 2011).
 *
 *        Its one key idea: each primitive has one portable form on 32-bit halves, usable in constant expressions on
 *        every compiler. Where the compiler offers `unsigned __int128` (GCC and Clang on 64-bit targets, also in
 *        constant expressions), the public functions use it instead. Both forms are always compiled, and the tests
 *        hold them equal.
 */
#ifndef ALGEBRAICAL_CORE_LIMB_HPP
#define ALGEBRAICAL_CORE_LIMB_HPP

#include "config.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>

namespace algebraical {

  //! \brief One word of a multiprecision number; numbers are little-endian sequences of limbs.
  using limb = std::uint64_t;

  //! \brief The number of bits in a limb.
  inline constexpr std::size_t limb_bits {64};

  //! \brief The largest limb, 2^64 - 1.
  inline constexpr limb limb_max {~limb {0}};

  //! \brief A double-width unsigned value `high · 2^64 + low`.
  struct double_limb
  {
    limb high; //!< The more significant word.
    limb low;  //!< The less significant word.
  };

  //! \brief A quotient limb with its remainder limb.
  struct limb_division
  {
    limb quotient;  //!< The quotient, which fits one limb by the caller's precondition.
    limb remainder; //!< The remainder, below the divisor.
  };

  //! \brief A quotient limb with a two-limb remainder, for a division by a two-limb divisor.
  struct limb_division_3by2
  {
    limb quotient;       //!< The quotient, which fits one limb by the caller's precondition.
    limb remainder_high; //!< The remainder's more significant word.
    limb remainder_low;  //!< The remainder's less significant word.
  };

  namespace detail {

#if defined(__SIZEOF_INT128__)
    //! \brief The compiler's 128-bit unsigned integer, where it has one.
    __extension__ using uint128 = unsigned __int128;
#endif

    //! \brief The low 32 bits of a limb.
    inline constexpr limb low_half_mask {0xFFFF'FFFFULL};

    //! \brief The portable double-width product, from four 32-bit products.
    //! \param[in] a,b The factors.
    //! \return `a · b` as two limbs.
    [[nodiscard]] constexpr double_limb mul_wide_portable(limb a,
                                                          limb b) noexcept
    {
      const limb a_low  {a & low_half_mask};
      const limb a_high {a >> 32U};
      const limb b_low  {b & low_half_mask};
      const limb b_high {b >> 32U};
      const limb ll     {a_low * b_low};
      const limb lh     {a_low * b_high};
      const limb hl     {a_high * b_low};
      const limb hh     {a_high * b_high};
      const limb middle {(ll >> 32U) + (lh & low_half_mask) + (hl & low_half_mask)};
      return double_limb {.high = hh + (lh >> 32U) + (hl >> 32U) + (middle >> 32U),
                          .low  = (ll & low_half_mask) | (middle << 32U)};
    }

    //! \brief The portable division of `(high, low)` by a normalised divisor, on 32-bit halves (Knuth's algorithm D
    //!        with two half-word quotient digits, as in Warren's *Hacker's Delight*, `divlu`).
    //! \param[in] high,low The dividend; `high < divisor`.
    //! \param[in] divisor  The divisor, its top bit set.
    //! \return The quotient and the remainder.
    [[nodiscard]] constexpr limb_division div_wide_portable(limb high,
                                                            limb low,
                                                            limb divisor) noexcept
    {
      constexpr limb half_base {limb {1} << 32U};
      const limb     d_high    {divisor >> 32U};
      const limb     d_low     {divisor & low_half_mask};
      const limb     u_high    {low >> 32U};
      const limb     u_low     {low & low_half_mask};
      // The first half-word digit, estimated from the top two half-words and corrected at most twice.
      limb q1                  {high / d_high};
      limb rhat                {high - (q1 * d_high)};
      while (q1 >= half_base || (q1 * d_low) > ((rhat << 32U) | u_high)) {
        --q1;
        rhat += d_high;
        if (rhat >= half_base) {
          break;
        }
      }
      const limb middle {(high << 32U) + u_high - (q1 * divisor)};
      // The second digit, from the partial remainder in the same way.
      limb q0           {middle / d_high};
      rhat = middle - (q0 * d_high);
      while (q0 >= half_base || (q0 * d_low) > ((rhat << 32U) | u_low)) {
        --q0;
        rhat += d_high;
        if (rhat >= half_base) {
          break;
        }
      }
      return limb_division {.quotient  = (q1 << 32U) + q0,
                            .remainder = (middle << 32U) + u_low - (q0 * divisor)};
    }
  } // namespace detail

  //! \brief The double-width product of two limbs.
  //! \param[in] a,b The factors.
  //! \return `a · b` as two limbs.
  [[nodiscard]] constexpr double_limb mul_wide(limb a,
                                               limb b) noexcept
  {
#if defined(__SIZEOF_INT128__)
    const detail::uint128 product {static_cast<detail::uint128>(a) * b};
    return double_limb {.high = static_cast<limb>(product >> 64U), .low = static_cast<limb>(product)};
#else
    return detail::mul_wide_portable(a, b);
#endif
  }

  //! \brief `a + b + carry`, with the carry out.
  //! \param[in]     a,b   The addends.
  //! \param[in,out] carry The carry in, 0 or 1; on return, the carry out, 0 or 1.
  //! \return The low limb of the sum.
  [[nodiscard]] constexpr limb add_with_carry(limb  a,
                                              limb  b,
                                              limb& carry) noexcept
  {
    const limb sum   {a + b};
    const limb total {sum + carry};
    carry = static_cast<limb>(sum < a) | static_cast<limb>(total < sum);
    return total;
  }

  //! \brief `a - b - borrow`, with the borrow out.
  //! \param[in]     a,b    The operands.
  //! \param[in,out] borrow The borrow in, 0 or 1; on return, the borrow out, 0 or 1.
  //! \return The low limb of the difference.
  [[nodiscard]] constexpr limb sub_with_borrow(limb  a,
                                               limb  b,
                                               limb& borrow) noexcept
  {
    const limb difference {a - b};
    const limb total      {difference - borrow};
    borrow = static_cast<limb>(a < b) | static_cast<limb>(difference < borrow);
    return total;
  }

  //! \brief The reciprocal of a normalised limb, `⌊(2^128 - 1) / d⌋ - 2^64`, which turns a division by `d` into
  //!        products.
  //! \param[in] d The divisor, its top bit set.
  //! \return Its reciprocal.
  [[nodiscard]] constexpr limb reciprocal_2by1(limb d) noexcept
  {
#if defined(__SIZEOF_INT128__)
    const detail::uint128 dividend {(static_cast<detail::uint128>(~d) << 64U) | limb_max};
    return static_cast<limb>(dividend / d); // NOLINT(clang-analyzer-core.DivideZero): d has its top bit set
#else
    return detail::div_wide_portable(~d, limb_max, d).quotient;
#endif
  }

  //! \brief The division of `(high, low)` by a normalised limb, through its reciprocal (Möller and Granlund,
  //!        algorithm 4).
  //! \param[in] high,low   The dividend; `high < d`.
  //! \param[in] d          The divisor, its top bit set.
  //! \param[in] reciprocal `reciprocal_2by1(d)`.
  //! \return The quotient and the remainder.
  [[nodiscard]] constexpr limb_division div_2by1(limb high,
                                                 limb low,
                                                 limb d,
                                                 limb reciprocal) noexcept
  {
    const double_limb product {mul_wide(reciprocal, high)};
    limb              carry   {0};
    const limb        q_low   {add_with_carry(product.low, low, carry)};
    limb              q_high  {product.high + high + carry + 1U};
    limb              r       {low - (q_high * d)};
    if (r > q_low) {
      --q_high;
      r += d;
    }
    if (r >= d) {
      ++q_high;
      r -= d;
    }
    return limb_division {.quotient = q_high, .remainder = r};
  }

  //! \brief The reciprocal of a normalised two-limb divisor `(d1, d0)`, `⌊(2^192 - 1) / (d1, d0)⌋ - 2^64`
  //!        (Möller and Granlund, algorithm 6).
  //! \param[in] d1 The divisor's more significant limb, its top bit set.
  //! \param[in] d0 The divisor's less significant limb.
  //! \return Its reciprocal.
  [[nodiscard]] constexpr limb reciprocal_3by2(limb d1,
                                               limb d0) noexcept
  {
    limb v {reciprocal_2by1(d1)};
    limb p {(d1 * v) + d0};
    if (p < d0) {
      --v;
      if (p >= d1) {
        --v;
        p -= d1;
      }
      p -= d1;
    }
    const double_limb t {mul_wide(v, d0)};
    p += t.high;
    if (p < t.high) {
      --v;
      // (p, t.low) >= (d1, d0), as the absence of a borrow from their two-limb difference.
      limb borrow {0};
      (void)sub_with_borrow(t.low, d0, borrow);
      (void)sub_with_borrow(p, d1, borrow);
      if (borrow == 0) {
        --v;
      }
    }
    return v;
  }

  //! \brief The division of `(u2, u1, u0)` by a normalised two-limb divisor `(d1, d0)`, through its reciprocal
  //!        (Möller and Granlund, algorithm 5).
  //! \param[in] u2,u1,u0   The dividend; `(u2, u1) < (d1, d0)`.
  //! \param[in] d1,d0      The divisor, the top bit of `d1` set.
  //! \param[in] reciprocal `reciprocal_3by2(d1, d0)`.
  //! \return The quotient and the two-limb remainder.
  [[nodiscard]] constexpr limb_division_3by2 div_3by2(limb u2,
                                                      limb u1,
                                                      limb u0,
                                                      limb d1,
                                                      limb d0,
                                                      limb reciprocal) noexcept
  {
    const double_limb product {mul_wide(reciprocal, u2)};
    limb              carry   {0};
    const limb        q0      {add_with_carry(product.low, u1, carry)};
    limb              q1      {product.high + u2 + carry};
    limb              r1      {u1 - (q1 * d1)};
    const double_limb t       {mul_wide(d0, q1)};
    // (r1, r0) = (r1, u0) - (t1, t0) - (d1, d0), modulo 2^128.
    limb              borrow  {0};
    limb              r0      {sub_with_borrow(u0, t.low, borrow)};
    r1     = sub_with_borrow(r1, t.high, borrow);
    borrow = 0;
    r0     = sub_with_borrow(r0, d0, borrow);
    r1     = sub_with_borrow(r1, d1, borrow);
    ++q1;
    if (r1 >= q0) {
      --q1;
      carry = 0;
      r0    = add_with_carry(r0, d0, carry);
      r1    = add_with_carry(r1, d1, carry);
    }
    if (r1 > d1 || (r1 == d1 && r0 >= d0)) {
      ++q1;
      borrow = 0;
      r0     = sub_with_borrow(r0, d0, borrow);
      r1     = sub_with_borrow(r1, d1, borrow);
    }
    return limb_division_3by2 {.quotient = q1, .remainder_high = r1, .remainder_low = r0};
  }

  //! \brief The number of significant bits of a limb, 0 for 0.
  //! \param[in] x The limb.
  //! \return `⌊log2 x⌋ + 1`, or 0.
  [[nodiscard]] constexpr std::size_t bit_width(limb x) noexcept
  {
    return static_cast<std::size_t>(std::bit_width(x));
  }
} // namespace algebraical

#endif // ALGEBRAICAL_CORE_LIMB_HPP
