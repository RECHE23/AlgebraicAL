/*!
 * \file algebraical/matrix/floating.hpp
 * \brief A floating-point number in software, `±m · 2^e` with a 63-bit `m` and a 64-bit `e`, for the approximate
 *        Gram–Schmidt coefficients of the floating-point reduction of a lattice basis.
 *
 *        Its one key idea: integer arithmetic alone, so the same results at compile time and at run time, on every
 *        target (the x87 unit of 32-bit x86 computes doubles to 64 bits, other units to 53), with ten more bits than a
 *        double and an exponent no integer can overflow. Every operation truncates; the reduction that uses these
 *        values checks its result exactly, so their only cost of an error is time.
 */
#ifndef ALGEBRAICAL_MATRIX_FLOATING_HPP
#define ALGEBRAICAL_MATRIX_FLOATING_HPP

#include <cstddef>
#include <cstdint>
#include <utility>

#include "../core/limb.hpp"
#include "../core/size.hpp"
#include "../integer/value.hpp"

namespace algebraical::detail {

  //! \brief The significant bits of a `soft_float`: its magnitude lies in `[2^62, 2^63)`, so the sum of two fits
  //!        in a word.
  inline constexpr std::size_t soft_float_bits {63};

  //! \brief A floating-point value `±magnitude · 2^exponent`, zero when the magnitude is.
  struct soft_float
  {
    limb         magnitude {0};     //!< Zero, or in `[2^62, 2^63)`.
    std::int64_t exponent  {0};     //!< The power of two.
    bool         negative  {false}; //!< The sign.
  };

  /*!
   * \brief `±bits · 2^power`, normalised: the bits shifted into `[2^62, 2^63)`, truncated.
   * \param[in] bits The magnitude, any word. \param[in] sign Whether negative. \param[in] power The power of two.
   * \return The value.
   */
  [[nodiscard]] constexpr soft_float soft_normalised(limb         bits,
                                                     bool         sign,
                                                     std::int64_t power) noexcept
  {
    if (bits == 0) {
      return soft_float {};
    }
    const std::size_t width {bit_width(bits)};
    if (width > soft_float_bits) { // a word of 64 bits: one bit too many
      return soft_float {.magnitude = bits >> 1U, .exponent = power + 1, .negative = sign};
    }
    const std::size_t shift {soft_float_bits - width};
    return soft_float {
      .magnitude = bits << shift, .exponent = power - static_cast<std::int64_t>(shift), .negative = sign};
  }

  //! \brief An integer, its top 64 bits kept. \param[in] x The integer. \return The value.
  [[nodiscard]] constexpr soft_float to_soft(const integer& x) noexcept
  {
    const natural::const_limbs limbs {x.limbs()};
    const std::size_t          bits  {x.bit_length()};
    if (bits <= limb_bits) {
      return soft_normalised(limbs.empty() ? limb {0} : limbs[0], x.is_negative(), 0);
    }
    const std::size_t shift  {bits - limb_bits};
    const std::size_t index  {shift / limb_bits};
    const std::size_t offset {shift % limb_bits};
    limb              top    {limbs[index] >> offset};
    if (offset != 0) {
      top |= limbs[index + 1] << (limb_bits - offset);
    }
    return soft_normalised(top, x.is_negative(), static_cast<std::int64_t>(shift));
  }

  //! \brief The negation. \param[in] a The value. \return `−a`.
  [[nodiscard]] constexpr soft_float soft_negated(const soft_float& a) noexcept
  {
    return soft_float {.magnitude = a.magnitude, .exponent = a.exponent, .negative = !a.negative};
  }

  //! \brief The sum, the smaller term's bits below the larger's dropped. \param[in] a,b The terms. \return `a + b`.
  [[nodiscard]] constexpr soft_float soft_add(const soft_float& a,
                                              const soft_float& b) noexcept
  {
    if (a.magnitude == 0) {
      return b;
    }
    if (b.magnitude == 0) {
      return a;
    }
    const bool         a_first {a.exponent >= b.exponent};
    const soft_float&  high    {a_first ? a : b};
    const soft_float&  low     {a_first ? b : a};
    const std::int64_t gap     {high.exponent - low.exponent};
    if (std::cmp_greater_equal(gap, soft_float_bits)) { // the smaller term shifts out entirely
      return high;
    }
    const limb shifted {low.magnitude >> static_cast<std::size_t>(gap)};
    if (high.negative == low.negative) {
      return soft_normalised(high.magnitude + shifted, high.negative, high.exponent);
    }
    if (high.magnitude >= shifted) {
      return soft_normalised(high.magnitude - shifted, high.negative, high.exponent);
    }
    return soft_normalised(shifted - high.magnitude, low.negative, high.exponent); // equal exponents only
  }

  //! \brief The difference. \param[in] a,b The terms. \return `a − b`.
  [[nodiscard]] constexpr soft_float soft_sub(const soft_float& a,
                                              const soft_float& b) noexcept
  {
    return soft_add(a, soft_negated(b));
  }

  //! \brief The product, truncated to its top bits. \param[in] a,b The factors. \return `a · b`.
  [[nodiscard]] constexpr soft_float soft_mul(const soft_float& a,
                                              const soft_float& b) noexcept
  {
    // Two magnitudes in [2^62, 2^63) make a product in [2^124, 2^126): its bits from 62 up fill a word.
    const double_limb product {mul_wide(a.magnitude, b.magnitude)};
    return soft_normalised(
      (product.high << 2U) | (product.low >> 62U), a.negative != b.negative, a.exponent + b.exponent + 62);
  }

  /*!
   * \brief The quotient, truncated; a division by zero gives zero, which the reduction then corrects as it would any
   *        error of rounding.
   * \param[in] a The dividend. \param[in] b The divisor.
   * \return `a / b`, or 0 when `b` is.
   */
  [[nodiscard]] constexpr soft_float soft_div(const soft_float& a,
                                              const soft_float& b) noexcept
  {
    if (b.magnitude == 0) {
      return soft_float {};
    }
    // (a · 2^64) / (2b) = (a / b) · 2^63, the divisor normalised, the high word a below it.
    const limb divisor  {b.magnitude << 1U};
    const limb quotient {div_2by1(a.magnitude, 0, divisor, reciprocal_2by1(divisor)).quotient};
    return soft_normalised(quotient, a.negative != b.negative, a.exponent - b.exponent - 63);
  }

  //! \brief Whether `a < b`, by the sign of their difference. \param[in] a,b The values. \return Whether.
  [[nodiscard]] constexpr bool soft_less(const soft_float& a,
                                         const soft_float& b) noexcept
  {
    const soft_float difference {soft_sub(b, a)};
    return difference.magnitude != 0 && !difference.negative;
  }

  //! \brief The absolute value. \param[in] a The value. \return `|a|`.
  [[nodiscard]] constexpr soft_float soft_abs(const soft_float& a) noexcept
  {
    return soft_float {.magnitude = a.magnitude, .exponent = a.exponent, .negative = false};
  }

  //! \brief The nearest integer, the halves away from zero. \param[in] a The value. \return It.
  [[nodiscard]] constexpr integer soft_rounded(const soft_float& a)
  {
    if (a.exponent < -static_cast<std::int64_t>(soft_float_bits)) { // below 2^63 · 2^−64 = 1/2
      return integer {};
    }
    integer out {};
    if (a.exponent >= 0) {
      out   = integer {a.magnitude};
      out <<= checked_size(a.exponent);
    }
    else {
      const std::size_t shift {static_cast<std::size_t>(-a.exponent)};
      out = integer {(a.magnitude >> shift) + ((a.magnitude >> (shift - 1)) & 1U)};
    }
    return a.negative ? -out : out;
  }

  //! \brief A fraction of integers. \param[in] numerator,denominator The terms. \return Their quotient.
  [[nodiscard]] constexpr soft_float soft_ratio(const integer& numerator,
                                                const integer& denominator) noexcept
  {
    return soft_div(to_soft(numerator), to_soft(denominator));
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_MATRIX_FLOATING_HPP
