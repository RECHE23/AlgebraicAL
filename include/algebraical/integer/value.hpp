/*!
 * \file value.hpp
 * \brief \ref algebraical::integer, an exact signed integer of any size: its construction from built-in integers,
 *        from text and from `double`, its arithmetic, bitwise and comparison operators, its division under four
 *        roundings, its conversion to text, to built-in integers and to `double`, and `freeze_integer`, which carries a
 *        value computed during compilation into the program.
 *
 *        Its one key idea: an `integer` is a sign and a normalised magnitude, a `std::vector` of limbs with no leading
 *        zero limb (empty for zero, which is never negative). Every operation keeps that invariant, so equality is
 *        equality of the representation. The magnitudes are computed by the natural-number kernels.
 */
#ifndef ALGEBRAICAL_INTEGER_VALUE_HPP
#define ALGEBRAICAL_INTEGER_VALUE_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include "../core/limb.hpp"
#include "natural.hpp"

namespace algebraical {

  //! \brief A built-in integer type an `integer` converts from and to: any standard integer type but `bool`, at most
  //!        64 bits wide.
  template <typename T>
  concept builtin_integer = std::integral<T> && !std::same_as<T, bool> && (sizeof(T) <= sizeof(limb));

  //! \brief How a division rounds its quotient.
  enum class rounding : std::uint8_t
  {
    toward_zero, //!< Truncation, as `/` and `%` in C++: the remainder takes the dividend's sign.
    floor,       //!< Toward negative infinity, as `//` and `%` in Python: the remainder takes the divisor's sign.
    ceiling,     //!< Toward positive infinity: the remainder takes the opposite of the divisor's sign.
    euclidean    //!< The remainder is never negative.
  };

  class integer;

  //! \brief A quotient with its remainder, `dividend = quotient · divisor + remainder`.
  struct quotient_remainder;

  /*!
   * \brief An exact signed integer of any size.
   *
   *        It converts implicitly from the built-in integer types, so `x + 1` and `x < 0` read as with a built-in
   *        integer. `/` and `%` truncate, as in C++; \ref algebraical::div_rem takes the rounding. `>>` rounds toward
   *        negative infinity, and `&`, `|`, `^` and `~` act on the two's complement of infinite width, as in Python
   *        and GMP. A division by zero throws `std::domain_error`.
   */
  class integer
  {
  public:

    //! \brief Zero.
    constexpr integer() noexcept = default;

    //! \brief The value of a built-in integer.
    //! \param[in] value The value.
    template <builtin_integer T>
    constexpr integer(T value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number type
      : integer {two_complement_tag {}, value < T {0}, static_cast<limb>(value)}
    {}

    /*!
     * \brief The value written in `text`: an optional sign (`+` or `-`) then at least one digit of `base`, the
     *        digits past 9 written as letters of either case.
     * \param[in] text The text.
     * \param[in] base The base, from 2 to 36.
     * \throws std::invalid_argument when the base is outside [2, 36] or the text is not a number in it.
     */
    constexpr explicit integer(std::string_view text,
                               unsigned         base = 10)
    {
      check_base(base);
      std::size_t position {0};
      bool        negative {false};
      if (!text.empty() && (text[0] == '+' || text[0] == '-')) {
        negative = text[0] == '-';
        position = 1;
      }
      if (position == text.size()) {
        throw std::invalid_argument {"integer: no digit"};
      }
      const chunk_size chunk {chunk_for(base)};
      while (position < text.size()) {
        const std::size_t length {std::min(chunk.digits, text.size() - position)};
        limb              value  {0};
        limb              scale  {1};
        for (std::size_t k {0}; k < length; ++k) {
          const unsigned digit {digit_value(text[position + k])};
          if (digit >= base) {
            throw std::invalid_argument {"integer: not a digit of the base"};
          }
          value  = (value * base) + digit;
          scale *= base;
        }
        position += length;
        const limb high  {natural::mul_1(magnitude_, magnitude_, scale)};
        const limb carry {natural::add_1(magnitude_, magnitude_, value)};
        if (high != 0 || carry != 0) {
          magnitude_.push_back(high + carry);
        }
        trim();
      }
      negative_ = negative && !magnitude_.empty();
    }

    /*!
     * \brief The integer of the given magnitude and sign.
     * \param[in] magnitude The magnitude's limbs, least significant first; leading zero limbs are dropped.
     * \param[in] negative  Whether the value is negative (ignored for a zero magnitude).
     * \return The integer.
     */
    [[nodiscard]] static constexpr integer from_limbs(natural::const_limbs magnitude,
                                                      bool                 negative = false)
    {
      integer out;
      out.magnitude_.assign(magnitude.begin(), magnitude.end());
      out.negative_ = negative;
      out.trim();
      return out;
    }

    /*!
     * \brief The integer part of a `double`, truncated toward zero; exact, since a finite `double` is a dyadic
     *        rational.
     * \param[in] value The value, finite.
     * \return Its integer part.
     * \throws std::domain_error when `value` is infinite or not a number.
     */
    [[nodiscard]] static constexpr integer from_double(double value)
    {
      const auto     bits     {std::bit_cast<std::uint64_t>(value)};
      const auto     exponent {static_cast<int>((bits >> 52U) & 0x7FFU)};
      const bool     negative {(bits >> 63U) != 0};
      constexpr limb fraction {(limb {1} << 52U) - 1};
      if (exponent == 0x7FF) {
        throw std::domain_error {"integer: not a finite double"};
      }
      // value = significand · 2^(exponent - 1075) for a normal double; below 1 in magnitude, the integer part is 0.
      if (exponent < 1023) {
        return integer {};
      }
      const limb significand {(bits & fraction) | (limb {1} << 52U)};
      integer    out         {significand};
      if (exponent >= 1075) {
        out <<= static_cast<std::size_t>(exponent - 1075);
      }
      else {
        out >>= static_cast<std::size_t>(1075 - exponent);
      }
      out.negative_ = negative;
      out.trim();
      return out;
    }

    //! \brief -1, 0 or 1 as the value is negative, zero or positive.
    [[nodiscard]] constexpr int sign() const noexcept
    {
      if (magnitude_.empty()) {
        return 0;
      }
      return negative_ ? -1 : 1;
    }

    //! \brief Whether the value is zero.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return magnitude_.empty();
    }

    //! \brief Whether the value is below zero.
    [[nodiscard]] constexpr bool is_negative() const noexcept
    {
      return negative_;
    }

    //! \brief Whether the value is odd.
    [[nodiscard]] constexpr bool is_odd() const noexcept
    {
      return !magnitude_.empty() && (magnitude_[0] & 1U) != 0;
    }

    //! \brief Whether the value is even.
    [[nodiscard]] constexpr bool is_even() const noexcept
    {
      return !is_odd();
    }

    //! \brief Whether the value is nonzero.
    [[nodiscard]] constexpr explicit operator bool() const noexcept
    {
      return !magnitude_.empty();
    }

    //! \brief The number of bits of the magnitude, `⌊log2 |x|⌋ + 1`, and 0 for zero.
    [[nodiscard]] constexpr std::size_t bit_length() const noexcept
    {
      if (magnitude_.empty()) {
        return 0;
      }
      return ((magnitude_.size() - 1) * limb_bits) + bit_width(magnitude_.back());
    }

    //! \brief The number of one bits of the magnitude.
    [[nodiscard]] constexpr std::size_t popcount() const noexcept
    {
      std::size_t count {0};
      for (const limb x : magnitude_) {
        count += static_cast<std::size_t>(std::popcount(x));
      }
      return count;
    }

    //! \brief The number of trailing zero bits, the exponent of 2 in the value; 0 for zero.
    [[nodiscard]] constexpr std::size_t trailing_zeros() const noexcept
    {
      std::size_t i {0};
      while (i < magnitude_.size() && magnitude_[i] == 0) {
        ++i;
      }
      if (i == magnitude_.size()) {
        return 0;
      }
      return (i * limb_bits) + static_cast<std::size_t>(std::countr_zero(magnitude_[i]));
    }

    //! \brief Bit `index` of the value's two's complement of infinite width.
    //! \param[in] index The bit position, 0 for the least significant.
    //! \return The bit.
    [[nodiscard]] constexpr bool test_bit(std::size_t index) const noexcept
    {
      const std::size_t word {index / limb_bits};
      const auto        bit  {static_cast<unsigned>(index % limb_bits)};
      if (!negative_) {
        return word < magnitude_.size() && ((magnitude_[word] >> bit) & 1U) != 0;
      }
      // -m = ~(m - 1): the bit of m - 1, inverted. Below the lowest nonzero limb of m, m - 1 is all ones.
      if (word >= magnitude_.size()) {
        return true;
      }
      std::size_t low {0};
      while (magnitude_[low] == 0) {
        ++low;
      }
      limb x {magnitude_[word]};
      if (word < low) {
        x = limb_max;
      }
      else if (word == low) {
        x -= 1;
      }
      return ((x >> bit) & 1U) == 0;
    }

    //! \brief The magnitude's limbs, least significant first, with no leading zero limb (empty for zero).
    [[nodiscard]] constexpr natural::const_limbs limbs() const noexcept
    {
      return magnitude_;
    }

    //! \brief Whether the value is representable in `T`.
    template <builtin_integer T>
    [[nodiscard]] constexpr bool fits() const noexcept
    {
      return fits_range(std::is_signed_v<T>, static_cast<limb>(std::numeric_limits<T>::max()));
    }

    //! \brief The value as a `T`.
    //! \return The value.
    //! \throws std::out_of_range when it is not representable in `T`.
    template <builtin_integer T>
    [[nodiscard]] constexpr T to() const
    {
      return static_cast<T>(checked_bits(std::is_signed_v<T>, static_cast<limb>(std::numeric_limits<T>::max())));
    }

    /*!
     * \brief The nearest `double`, ties to even; infinite past the largest finite `double`.
     *
     *        The top 64 bits of the magnitude, their lowest bit forced to 1 when any bit below them is set, round to
     *        the same `double` as the whole magnitude: that bit lies below the rounding position and stands for the
     *        bits dropped, which only decide ties.
     */
    [[nodiscard]] constexpr double to_double() const noexcept
    {
      const std::size_t bits {bit_length()};
      double            out  {0.0};
      if (bits <= limb_bits) {
        out = magnitude_.empty() ? 0.0 : static_cast<double>(magnitude_[0]);
      }
      else if (bits > 1024) {
        out = std::numeric_limits<double>::infinity();
      }
      else {
        const std::size_t shift {bits - limb_bits};
        limb              top   {bits_at(shift)};
        if (any_bit_below(shift)) {
          top |= 1U;
        }
        out = static_cast<double>(top);
        for (std::size_t k {0}; k < shift; k += 32) {
          const std::size_t step {std::min<std::size_t>(32, shift - k)};
          out *= static_cast<double>(limb {1} << step);
        }
      }
      return negative_ ? -out : out;
    }

    /*!
     * \brief The value written in `base`: a `-` for a negative value, then the digits, lower-case past 9, with no
     *        leading zero.
     * \param[in] base The base, from 2 to 36.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      check_base(base);
      if (magnitude_.empty()) {
        return "0";
      }
      std::string digits;
      if (std::has_single_bit(base)) {
        const auto        width {static_cast<std::size_t>(std::countr_zero(base))};
        const std::size_t count {(bit_length() + width - 1) / width};
        for (std::size_t k {0}; k < count; ++k) {
          digits.push_back(digit_char(static_cast<unsigned>(field_at(k * width, width))));
        }
      }
      else {
        const chunk_size  chunk {chunk_for(base)};
        std::vector<limb> rest  {magnitude_};
        std::size_t       size  {rest.size()};
        while (size > 0) {
          limb remainder {natural::divrem_1(natural::limbs {rest}.first(size), natural::const_limbs {rest}.first(size),
                                            chunk.scale)};
          size = natural::normalized_size(natural::const_limbs {rest}.first(size));
          for (std::size_t k {0}; k < chunk.digits && (size > 0 || remainder != 0); ++k) {
            digits.push_back(digit_char(static_cast<unsigned>(remainder % base)));
            remainder /= base;
          }
        }
      }
      if (negative_) {
        digits.push_back('-');
      }
      std::ranges::reverse(digits);
      return digits;
    }

    //! \brief The value itself.
    [[nodiscard]] constexpr integer operator+() const
    {
      return *this;
    }

    //! \brief The opposite.
    [[nodiscard]] constexpr integer operator-() const
    {
      integer out {*this};
      out.negative_ = !out.negative_ && !out.magnitude_.empty();
      return out;
    }

    //! \brief The bitwise complement, `-x - 1`.
    [[nodiscard]] constexpr integer operator~() const
    {
      integer out {-*this};
      out -= 1;
      return out;
    }

    //! \brief Adds `rhs`. \param[in] rhs The addend. \return This integer.
    constexpr integer& operator+=(const integer& rhs)
    {
      add_signed(rhs, rhs.negative_);
      return *this;
    }

    //! \brief Subtracts `rhs`. \param[in] rhs The subtrahend. \return This integer.
    constexpr integer& operator-=(const integer& rhs)
    {
      add_signed(rhs, !rhs.negative_ && !rhs.magnitude_.empty());
      return *this;
    }

    //! \brief Multiplies by `rhs`. \param[in] rhs The factor. \return This integer.
    constexpr integer& operator*=(const integer& rhs)
    {
      *this = *this * rhs;
      return *this;
    }

    //! \brief Divides by `rhs`, truncating. \param[in] rhs The divisor. \return This integer.
    //! \throws std::domain_error when `rhs` is zero.
    constexpr integer& operator/=(const integer& rhs)
    {
      *this = *this / rhs;
      return *this;
    }

    //! \brief Keeps the remainder of the truncating division by `rhs`. \param[in] rhs The divisor.
    //! \return This integer.
    //! \throws std::domain_error when `rhs` is zero.
    constexpr integer& operator%=(const integer& rhs)
    {
      *this = *this % rhs;
      return *this;
    }

    //! \brief Multiplies by `2^count`. \param[in] count The shift. \return This integer.
    constexpr integer& operator<<=(std::size_t count)
    {
      if (magnitude_.empty() || count == 0) {
        return *this;
      }
      const std::size_t words  {count / limb_bits};
      const auto        bits   {static_cast<unsigned>(count % limb_bits)};
      const std::size_t size   {magnitude_.size()};
      magnitude_.resize(size + words + 1, 0);
      const natural::limbs all {magnitude_};
      if (bits == 0) {
        std::copy_backward(magnitude_.begin(), magnitude_.begin() + static_cast<std::ptrdiff_t>(size),
                           magnitude_.begin() + static_cast<std::ptrdiff_t>(size + words));
      }
      else {
        all[size + words] = natural::lshift(all.subspan(words, size), all.first(size), bits);
      }
      std::fill(magnitude_.begin(), magnitude_.begin() + static_cast<std::ptrdiff_t>(words), 0);
      trim();
      return *this;
    }

    //! \brief Divides by `2^count`, rounding toward negative infinity. \param[in] count The shift.
    //! \return This integer.
    constexpr integer& operator>>=(std::size_t count)
    {
      if (magnitude_.empty() || count == 0) {
        return *this;
      }
      // trim() clears the sign of a magnitude shifted to zero, before the rounding of a negative value restores it.
      const bool        negative {negative_};
      const bool        inexact  {negative && any_bit_below(count)};
      const std::size_t words    {count / limb_bits};
      if (words >= magnitude_.size()) {
        magnitude_.clear();
      }
      else {
        const auto           bits {static_cast<unsigned>(count % limb_bits)};
        const auto           keep {magnitude_.size() - words};
        const natural::limbs all  {magnitude_};
        if (bits == 0) {
          std::copy(magnitude_.begin() + static_cast<std::ptrdiff_t>(words), magnitude_.end(), magnitude_.begin());
        }
        else {
          (void)natural::rshift(all.first(keep), all.subspan(words), bits);
        }
        magnitude_.resize(keep);
        trim();
      }
      if (inexact) {
        // ⌊-m / 2^count⌋ = -⌈m / 2^count⌉.
        increment_magnitude();
      }
      // A negative value stays negative: shifted to zero, its magnitude lost set bits, and the rounding made it -1.
      negative_ = negative;
      return *this;
    }

    //! \brief The bitwise and with `rhs`, in two's complement. \param[in] rhs The operand. \return This integer.
    constexpr integer& operator&=(const integer& rhs)
    {
      *this = bitwise(*this, rhs, bit_operation::conjunction);
      return *this;
    }

    //! \brief The bitwise or with `rhs`, in two's complement. \param[in] rhs The operand. \return This integer.
    constexpr integer& operator|=(const integer& rhs)
    {
      *this = bitwise(*this, rhs, bit_operation::disjunction);
      return *this;
    }

    //! \brief The bitwise exclusive or with `rhs`, in two's complement. \param[in] rhs The operand.
    //! \return This integer.
    constexpr integer& operator^=(const integer& rhs)
    {
      *this = bitwise(*this, rhs, bit_operation::exclusive);
      return *this;
    }

    //! \brief Adds one. \return This integer.
    constexpr integer& operator++()
    {
      *this += 1;
      return *this;
    }

    //! \brief Subtracts one. \return This integer.
    constexpr integer& operator--()
    {
      *this -= 1;
      return *this;
    }

    //! \brief Adds one. \return The value before.
    constexpr integer operator++(int)
    {
      integer before {*this};
      *this += 1;
      return before;
    }

    //! \brief Subtracts one. \return The value before.
    constexpr integer operator--(int)
    {
      integer before {*this};
      *this -= 1;
      return before;
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr integer operator+(integer        a,
                                                     const integer& b)
    {
      a += b;
      return a;
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a - b`.
    [[nodiscard]] friend constexpr integer operator-(integer        a,
                                                     const integer& b)
    {
      a -= b;
      return a;
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr integer operator*(const integer& a,
                                                     const integer& b)
    {
      integer out;
      if (a.magnitude_.empty() || b.magnitude_.empty()) {
        return out;
      }
      const natural::const_limbs x {a.magnitude_};
      const natural::const_limbs y {b.magnitude_};
      out.magnitude_.assign(x.size() + y.size(), 0);
      if (&a == &b) {
        natural::sqr(out.magnitude_, x);
      }
      else if (x.size() >= y.size()) {
        natural::mul(out.magnitude_, x, y);
      }
      else {
        natural::mul(out.magnitude_, y, x);
      }
      out.negative_ = a.negative_ != b.negative_;
      out.trim();
      return out;
    }

    //! \brief The quotient, truncated toward zero. \param[in] a,b The dividend and the divisor. \return `a / b`.
    //! \throws std::domain_error when `b` is zero.
    [[nodiscard]] friend constexpr integer operator/(const integer& a,
                                                     const integer& b)
    {
      integer quotient;
      integer remainder;
      divide(a, b, rounding::toward_zero, quotient, remainder);
      return quotient;
    }

    //! \brief The remainder of the truncating division, of the sign of `a`. \param[in] a,b The dividend and the
    //!        divisor. \return `a % b`.
    //! \throws std::domain_error when `b` is zero.
    [[nodiscard]] friend constexpr integer operator%(const integer& a,
                                                     const integer& b)
    {
      integer quotient;
      integer remainder;
      divide(a, b, rounding::toward_zero, quotient, remainder);
      return remainder;
    }

    //! \brief `a · 2^count`. \param[in] a The value. \param[in] count The shift. \return The product.
    [[nodiscard]] friend constexpr integer operator<<(integer     a,
                                                      std::size_t count)
    {
      a <<= count;
      return a;
    }

    //! \brief `⌊a / 2^count⌋`. \param[in] a The value. \param[in] count The shift. \return The quotient.
    [[nodiscard]] friend constexpr integer operator>>(integer     a,
                                                      std::size_t count)
    {
      a >>= count;
      return a;
    }

    //! \brief The bitwise and, in two's complement. \param[in] a,b The operands. \return `a & b`.
    [[nodiscard]] friend constexpr integer operator&(const integer& a,
                                                     const integer& b)
    {
      return bitwise(a, b, bit_operation::conjunction);
    }

    //! \brief The bitwise or, in two's complement. \param[in] a,b The operands. \return `a | b`.
    [[nodiscard]] friend constexpr integer operator|(const integer& a,
                                                     const integer& b)
    {
      return bitwise(a, b, bit_operation::disjunction);
    }

    //! \brief The bitwise exclusive or, in two's complement. \param[in] a,b The operands. \return `a ^ b`.
    [[nodiscard]] friend constexpr integer operator^(const integer& a,
                                                     const integer& b)
    {
      return bitwise(a, b, bit_operation::exclusive);
    }

    //! \brief Equality. \param[in] a,b The operands. \return Whether `a == b`.
    [[nodiscard]] friend constexpr bool operator==(const integer& a,
                                                   const integer& b) noexcept
    {
      return a.negative_ == b.negative_ && a.magnitude_ == b.magnitude_;
    }

    //! \brief The order of the integers. \param[in] a,b The operands. \return How `a` compares with `b`.
    [[nodiscard]] friend constexpr std::strong_ordering operator<=>(const integer& a,
                                                                    const integer& b) noexcept
    {
      if (a.negative_ != b.negative_) {
        return a.negative_ ? std::strong_ordering::less : std::strong_ordering::greater;
      }
      const int order        {natural::compare(a.magnitude_, b.magnitude_)};
      const int signed_order {a.negative_ ? -order : order};
      return signed_order <=> 0;
    }

    friend constexpr quotient_remainder div_rem(const integer& dividend,
                                                const integer& divisor,
                                                rounding       mode);

  private:

    //! \brief Selects the constructor from a sign and the two's complement bits of a built-in integer.
    struct two_complement_tag
    {};

    //! \brief The value whose two's complement on 64 bits is `bits`, negative when `negative` is set.
    //! \param[in] negative Whether the value is negative.
    //! \param[in] bits     Its bits, as a built-in integer converted to a limb gives them.
    constexpr integer(two_complement_tag /*tag*/,
                      bool               negative,
                      limb               bits)
      : negative_ {negative}
    {
      const limb magnitude {negative ? limb {0} - bits : bits};
      if (magnitude != 0) {
        magnitude_.push_back(magnitude);
      }
    }

    //! \brief Whether the value lies in the range of a built-in type of the given signedness and maximum.
    //! \param[in] is_signed Whether the type is signed (its minimum then `-maximum - 1`, else 0).
    //! \param[in] maximum   Its maximum.
    [[nodiscard]] constexpr bool fits_range(bool is_signed,
                                            limb maximum) const noexcept
    {
      if (magnitude_.size() > 1) {
        return false;
      }
      const limb magnitude {magnitude_.empty() ? limb {0} : magnitude_[0]};
      if (negative_) {
        return is_signed && magnitude <= maximum + 1U;
      }
      return magnitude <= maximum;
    }

    //! \brief The value's two's complement on 64 bits, checked against a built-in type's range.
    //! \param[in] is_signed Whether the type is signed.
    //! \param[in] maximum   Its maximum.
    //! \return The bits, which the conversion to the type truncates to its width.
    //! \throws std::out_of_range when the value lies outside the range.
    [[nodiscard]] constexpr limb checked_bits(bool is_signed,
                                              limb maximum) const
    {
      if (!fits_range(is_signed, maximum)) {
        throw std::out_of_range {"integer: the value does not fit the target type"};
      }
      const limb magnitude {magnitude_.empty() ? limb {0} : magnitude_[0]};
      return negative_ ? limb {0} - magnitude : magnitude;
    }

    //! \brief The number of digits of a base that fit one limb, with that power of the base.
    struct chunk_size
    {
      std::size_t digits; //!< The digit count.
      limb        scale;  //!< The base to that count.
    };

    //! \brief The bitwise operations in two's complement.
    enum class bit_operation : std::uint8_t
    {
      conjunction, //!< And.
      disjunction, //!< Or.
      exclusive    //!< Exclusive or.
    };

    //! \brief Refuses a base outside [2, 36]. \param[in] base The base.
    //! \throws std::invalid_argument when it is outside.
    static constexpr void check_base(unsigned base)
    {
      if (base < 2 || base > 36) {
        throw std::invalid_argument {"integer: the base must lie in [2, 36]"};
      }
    }

    //! \brief The largest count of digits of `base` whose power fits a limb. \param[in] base The base.
    //! \return That count and that power.
    [[nodiscard]] static constexpr chunk_size chunk_for(unsigned base) noexcept
    {
      chunk_size chunk {.digits = 0, .scale = 1};
      while (chunk.scale <= limb_max / base) {
        chunk.scale *= base;
        ++chunk.digits;
      }
      return chunk;
    }

    //! \brief The value of a digit character, 36 or more for a character that is no digit. \param[in] c The
    //!        character. \return Its value.
    [[nodiscard]] static constexpr unsigned digit_value(char c) noexcept
    {
      if (c >= '0' && c <= '9') {
        return static_cast<unsigned>(c - '0');
      }
      if (c >= 'a' && c <= 'z') {
        return static_cast<unsigned>(c - 'a') + 10U;
      }
      if (c >= 'A' && c <= 'Z') {
        return static_cast<unsigned>(c - 'A') + 10U;
      }
      return 36U;
    }

    //! \brief The character of a digit below 36. \param[in] digit The digit. \return Its character.
    [[nodiscard]] static constexpr char digit_char(unsigned digit) noexcept
    {
      constexpr std::string_view alphabet {"0123456789abcdefghijklmnopqrstuvwxyz"};
      return alphabet[digit];
    }

    //! \brief Drops leading zero limbs; a zero is not negative.
    constexpr void trim() noexcept
    {
      while (!magnitude_.empty() && magnitude_.back() == 0) {
        magnitude_.pop_back();
      }
      if (magnitude_.empty()) {
        negative_ = false;
      }
    }

    //! \brief The 64 bits of the magnitude from bit `shift` up, zero past its top.
    //! \param[in] shift The position, below the bit length.
    //! \return Those bits.
    [[nodiscard]] constexpr limb bits_at(std::size_t shift) const noexcept
    {
      const std::size_t word {shift / limb_bits};
      const auto        bit  {static_cast<unsigned>(shift % limb_bits)};
      const limb        low  {magnitude_[word]};
      if (bit == 0) {
        return low;
      }
      const limb high {word + 1 < magnitude_.size() ? magnitude_[word + 1] : limb {0}};
      return (low >> bit) | (high << (static_cast<unsigned>(limb_bits) - bit));
    }

    //! \brief The `width` bits of the magnitude from bit `shift` up, `width` at most 5. \param[in] shift The position.
    //! \param[in] width The count. \return Those bits.
    [[nodiscard]] constexpr limb field_at(std::size_t shift,
                                          std::size_t width) const noexcept
    {
      return bits_at(shift) & ((limb {1} << width) - 1U);
    }

    //! \brief Whether any bit of the magnitude below position `count` is set.
    //! \param[in] count The position.
    //! \pre The value is nonzero.
    [[nodiscard]] constexpr bool any_bit_below(std::size_t count) const noexcept
    {
      const std::size_t words {std::min(count / limb_bits, magnitude_.size())};
      for (std::size_t i {0}; i < words; ++i) {
        if (magnitude_[i] != 0) {
          return true;
        }
      }
      // Past the loop, words is below the size: a nonzero normalised magnitude has its top limb nonzero, so a loop
      // over every limb returns.
      const auto bits {static_cast<unsigned>(count % limb_bits)};
      return bits != 0 && (magnitude_[words] & ((limb {1} << bits) - 1U)) != 0;
    }

    //! \brief Adds one to the magnitude.
    constexpr void increment_magnitude()
    {
      if (natural::add_1(magnitude_, magnitude_, 1) != 0) {
        magnitude_.push_back(1);
      }
    }

    //! \brief Adds `rhs` taken with the sign `rhs_negative` (its own, or the opposite for a subtraction).
    //! \param[in] rhs          The operand.
    //! \param[in] rhs_negative The sign it is added with.
    constexpr void add_signed(const integer& rhs,
                              bool           rhs_negative)
    {
      if (rhs.magnitude_.empty()) {
        return;
      }
      if (magnitude_.empty()) {
        magnitude_ = rhs.magnitude_;
        negative_  = rhs_negative;
        return;
      }
      if (negative_ == rhs_negative) {
        if (magnitude_.size() >= rhs.magnitude_.size()) {
          const limb carry {natural::add(magnitude_, magnitude_, rhs.magnitude_)};
          if (carry != 0) {
            magnitude_.push_back(carry);
          }
        }
        else {
          std::vector<limb> sum(rhs.magnitude_.size() + 1, 0);
          sum.back() = natural::add(natural::limbs {sum}.first(rhs.magnitude_.size()), rhs.magnitude_, magnitude_);
          magnitude_ = std::move(sum);
          trim();
        }
        return;
      }
      const int order {natural::compare(magnitude_, rhs.magnitude_)};
      if (order >= 0) {
        (void)natural::sub(magnitude_, magnitude_, rhs.magnitude_);
      }
      else {
        std::vector<limb> difference(rhs.magnitude_.size(), 0);
        (void)natural::sub(difference, rhs.magnitude_, magnitude_);
        magnitude_ = std::move(difference);
        negative_  = rhs_negative;
      }
      trim();
    }

    /*!
     * \brief The division of `dividend` by `divisor`, the quotient rounded by `mode`, into `quotient` and
     *        `remainder`, which must be zero on entry.
     * \param[in]  dividend  The dividend.
     * \param[in]  divisor   The divisor, nonzero.
     * \param[in]  mode      The rounding of the quotient.
     * \param[out] quotient  The quotient.
     * \param[out] remainder The remainder.
     * \throws std::domain_error when `divisor` is zero.
     */
    static constexpr void divide(const integer& dividend,
                                 const integer& divisor,
                                 rounding       mode,
                                 integer&       quotient,
                                 integer&       remainder)
    {
      if (divisor.magnitude_.empty()) {
        throw std::domain_error {"integer: division by zero"};
      }
      const natural::const_limbs a {dividend.magnitude_};
      const natural::const_limbs b {divisor.magnitude_};
      if (natural::compare(a, b) < 0) {
        remainder = dividend;
      }
      else if (b.size() == 1) {
        quotient.magnitude_.assign(a.size(), 0);
        const limb r {natural::divrem_1(quotient.magnitude_, a, b[0])};
        if (r != 0) {
          remainder.magnitude_.push_back(r);
        }
      }
      else {
        quotient.magnitude_.assign(a.size() - b.size() + 1, 0);
        remainder.magnitude_.assign(b.size(), 0);
        natural::divrem(quotient.magnitude_, remainder.magnitude_, a, b);
      }
      quotient.negative_  = dividend.negative_ != divisor.negative_;
      remainder.negative_ = dividend.negative_;
      quotient.trim();
      remainder.trim();
      if (remainder.magnitude_.empty()) {
        return;
      }
      // The truncated division adjusted: one step down or up moves the remainder by one divisor.
      const bool signs_differ {dividend.negative_ != divisor.negative_};
      const bool down         {(mode == rounding::floor && signs_differ)
                               || (mode == rounding::euclidean && dividend.negative_ && !divisor.negative_)};
      const bool up           {(mode == rounding::ceiling && !signs_differ)
                               || (mode == rounding::euclidean && dividend.negative_ && divisor.negative_)};
      if (down) {
        --quotient;
        remainder += divisor;
      }
      else if (up) {
        ++quotient;
        remainder -= divisor;
      }
    }

    //! \brief The two's complement of `x` over `size` limbs, `size` past its magnitude.
    //! \param[in] x    The value.
    //! \param[in] size The width, in limbs.
    //! \return The limbs.
    [[nodiscard]] static constexpr std::vector<limb> twos_complement(const integer& x,
                                                                     std::size_t    size)
    {
      std::vector<limb> out(size, 0);
      std::ranges::copy(x.magnitude_, out.begin());
      if (x.negative_) {
        // -m = ~(m - 1).
        (void)natural::sub_1(out, out, 1);
        for (limb& w : out) {
          w = ~w;
        }
      }
      return out;
    }

    //! \brief A bitwise operation on the two's complements of `a` and `b`.
    //! \param[in] a,b       The operands.
    //! \param[in] operation The operation.
    //! \return Its result.
    [[nodiscard]] static constexpr integer bitwise(const integer& a,
                                                   const integer& b,
                                                   bit_operation  operation)
    {
      const std::size_t       size {std::max(a.magnitude_.size(), b.magnitude_.size()) + 1};
      std::vector<limb>       x    {twos_complement(a, size)};
      const std::vector<limb> y    {twos_complement(b, size)};
      for (std::size_t i {0}; i < size; ++i) {
        if (operation == bit_operation::conjunction) {
          x[i] &= y[i];
        }
        else if (operation == bit_operation::disjunction) {
          x[i] |= y[i];
        }
        else {
          x[i] ^= y[i];
        }
      }
      integer out;
      out.negative_ = (x.back() >> (limb_bits - 1)) != 0;
      if (out.negative_) {
        for (limb& w : x) {
          w = ~w;
        }
        (void)natural::add_1(x, x, 1);
      }
      out.magnitude_ = std::move(x);
      out.trim();
      return out;
    }

    std::vector<limb> magnitude_;          //!< The magnitude, normalised.
    bool              negative_ {false};   //!< The sign; false for zero.
  };

  struct quotient_remainder
  {
    integer quotient;  //!< The quotient, rounded as asked.
    integer remainder; //!< `dividend - quotient · divisor`.
  };

  /*!
   * \brief The quotient and the remainder of `dividend` by `divisor`, the quotient rounded by `mode`.
   * \param[in] dividend The dividend.
   * \param[in] divisor  The divisor, nonzero.
   * \param[in] mode     The rounding of the quotient.
   * \return The quotient and the remainder, `dividend = quotient · divisor + remainder` and `|remainder| < |divisor|`.
   * \throws std::domain_error when `divisor` is zero.
   */
  [[nodiscard]] constexpr quotient_remainder div_rem(const integer& dividend,
                                                     const integer& divisor,
                                                     rounding       mode = rounding::toward_zero)
  {
    quotient_remainder out;
    integer::divide(dividend, divisor, mode, out.quotient, out.remainder);
    return out;
  }

  //! \brief The absolute value. \param[in] x The value. \return `|x|`.
  [[nodiscard]] constexpr integer abs(const integer& x)
  {
    return x.is_negative() ? -x : x;
  }

  /*!
   * \brief An integer computed during compilation, held in a fixed array of limbs that owns no heap memory; the
   *        result of \ref algebraical::freeze_integer.
   */
  template <std::size_t N>
  struct static_integer
  {
    std::array<limb, N> magnitude {};       //!< The magnitude's limbs, least significant first.
    bool                negative  {false};  //!< The sign.

    //! \brief The value, as an `integer`.
    [[nodiscard]] constexpr integer value() const
    {
      return integer::from_limbs(magnitude, negative);
    }
  };

  /*!
   * \brief The integer `F()` returns, computed during compilation and frozen into a \ref algebraical::static_integer.
   *
   *        \code
   *        constexpr auto f100 = algebraical::freeze_integer<[] { return algebraical::factorial(100); }>();
   *        const algebraical::integer x {f100.value()};
   *        \endcode
   */
  template <auto F>
  [[nodiscard]] consteval auto freeze_integer()
  {
    constexpr std::size_t size     {F().limbs().size()};
    static_integer<size>  out      {};
    const integer         computed {F()};
    const auto            limbs    {computed.limbs()};
    std::ranges::copy(limbs, out.magnitude.begin());
    out.negative = computed.is_negative();
    return out;
  }
} // namespace algebraical

#endif // ALGEBRAICAL_INTEGER_VALUE_HPP
