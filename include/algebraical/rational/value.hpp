/*!
 * \file algebraical/rational/value.hpp
 * \brief \ref algebraical::rational, an exact fraction of integers: its construction from integers, from text (a
 *        fraction, or decimal notation) and from `double`, its arithmetic and comparison operators, and its
 *        conversion to text and to `double`, correctly rounded.
 *
 *        Its one key idea: a `rational` is canonical, a numerator and a positive denominator with no common factor
 *        (zero is 0/1). Every operation keeps that invariant, so equality is equality of the representation. The sum
 *        and the product follow Henrici: the GCDs are taken of the smaller operands, before the products, rather
 *        than of the result.
 */
#ifndef ALGEBRAICAL_RATIONAL_VALUE_HPP
#define ALGEBRAICAL_RATIONAL_VALUE_HPP

#include <algorithm>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include "../core/error.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"

namespace algebraical {

  /*!
   * \brief An exact fraction of integers, always canonical.
   *
   *        It converts implicitly from the built-in integer types and from \ref algebraical::integer, so `x + 1` and
   *        `x < n` read as with a number. Division is exact; dividing by zero throws `std::domain_error`, as does a
   *        zero denominator.
   */
  class rational
  {
  public:

    //! \brief Zero.
    constexpr rational() noexcept = default;

    //! \brief A copy. \param[in] other The value.
    constexpr rational(const rational& other) = default;

    //! \brief Takes `other`'s value, leaving it zero, `0/1` (not `0/0`). \param[in,out] other The value.
    constexpr rational(rational&& other) noexcept
      : numerator_ {std::move(other.numerator_)}
        , denominator_ {std::exchange(other.denominator_, integer {1})}
    {}

    //! \brief A copy. \param[in] other The value. \return This rational.
    constexpr rational& operator=(const rational& other) = default;

    //! \brief Takes `other`'s value, leaving it zero, `0/1` (not `0/0`). \param[in,out] other The value.
    //! \return This rational.
    constexpr rational& operator=(rational&& other) noexcept
    {
      if (this != &other) {
        numerator_   = std::move(other.numerator_);
        denominator_ = std::exchange(other.denominator_, integer {1});
      }
      return *this;
    }

    constexpr ~rational() = default;

    /*!
     * \brief The value of a built-in integer.
     * \param[in] value The value.
     */
    template <builtin_integer T>
    constexpr rational(T value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number type
      : numerator_ {value}
    {}

    /*!
     * \brief The value of an integer.
     * \param[in] value The value.
     */
    constexpr rational(integer value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number
      : numerator_ {std::move(value)}
    {}

    /*!
     * \brief The fraction `numerator / denominator`, reduced.
     * \param[in] numerator   The numerator.
     * \param[in] denominator The denominator, nonzero.
     * \throws algebraical::division_by_zero when the denominator is zero.
     */
    constexpr rational(integer numerator,
                       integer denominator)
      : numerator_ {std::move(numerator)}
        , denominator_ {std::move(denominator)}
    {
      if (denominator_.is_zero()) {
        throw division_by_zero {"rational: zero denominator"};
      }
      reduce();
    }

    /*!
     * \brief The fraction `numerator / denominator` of built-in integers, reduced (exact matches, so that a literal 0
     *        never reads as text).
     * \param[in] numerator   The numerator.
     * \param[in] denominator The denominator, nonzero.
     * \throws algebraical::division_by_zero when the denominator is zero.
     */
    template <builtin_integer T, builtin_integer U>
    constexpr rational(T numerator,
                       U denominator)
      : rational {integer {numerator}, integer {denominator}}
    {}

    /*!
     * \brief The value written in `text`: an integer or a fraction `a/b` in `base` (a sign only before `a`), or, in
     *        base 10, decimal notation (`-1.25`, `.5`, `3.`, `6.02e23`, `1E-9`).
     * \param[in] text The text.
     * \param[in] base The base, from 2 to 36.
     * \throws std::invalid_argument when the base is outside [2, 36] or the text is not such a number.
     * \throws algebraical::division_by_zero when the denominator is zero.
     */
    constexpr explicit rational(std::string_view text,
                                unsigned         base = 10)
    {
      const std::size_t slash {text.find('/')};
      if (slash != std::string_view::npos) {
        const std::string_view lower {text.substr(slash + 1)};
        if (!lower.empty() && (lower[0] == '+' || lower[0] == '-')) {
          throw std::invalid_argument {"rational: a sign in the denominator"};
        }
        *this = rational {integer {text.substr(0, slash), base}, integer {lower, base}};
        return;
      }
      if (base == 10 && text.find_first_of(".eE") != std::string_view::npos) {
        *this = parse_decimal(text);
        return;
      }
      numerator_ = integer {text, base};
    }

    /*!
     * \brief The exact value of a finite `double`.
     * \param[in] value The value.
     * \return The fraction, whose denominator is a power of 2.
     * \throws std::domain_error when the value is infinite or not a number.
     */
    [[nodiscard]] static constexpr rational from_double(double value)
    {
      constexpr unsigned      mantissa_bits {52};
      constexpr std::uint64_t exponent_mask {0x7ffU};
      const auto              bits          {std::bit_cast<std::uint64_t>(value)};
      const std::uint64_t     exponent      {(bits >> mantissa_bits) & exponent_mask};
      if (exponent == exponent_mask) {
        throw std::domain_error {"rational: not a finite double"};
      }
      std::uint64_t mantissa {bits & ((std::uint64_t {1} << mantissa_bits) - 1)};
      // value = ±mantissa · 2^scale, the hidden bit restored for a normal number.
      std::int64_t scale     {-1074};
      if (exponent != 0) {
        mantissa |= std::uint64_t {1} << mantissa_bits;
        scale     = static_cast<std::int64_t>(exponent) - 1075;
      }
      if (mantissa == 0) {
        return rational {};
      }
      const auto zeros {std::countr_zero(mantissa)};
      mantissa >>= static_cast<unsigned>(zeros);
      scale     += zeros;
      integer numerator   {mantissa};
      integer denominator {1};
      if (scale >= 0) {
        numerator <<= static_cast<std::size_t>(scale);
      }
      else {
        denominator <<= static_cast<std::size_t>(-scale);
      }
      if ((bits >> 63U) != 0) {
        numerator = -numerator;
      }
      return rational {canonical_tag {}, std::move(numerator), std::move(denominator)};
    }

    //! \brief The numerator, of the sign of the value.
    [[nodiscard]] constexpr const integer& numerator() const noexcept
    {
      return numerator_;
    }

    //! \brief The denominator, positive.
    [[nodiscard]] constexpr const integer& denominator() const noexcept
    {
      return denominator_;
    }

    //! \brief -1, 0 or 1.
    [[nodiscard]] constexpr int sign() const noexcept
    {
      return numerator_.sign();
    }

    //! \brief Whether the value is zero.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return numerator_.is_zero();
    }

    //! \brief Whether the value is an integer (its denominator is 1).
    [[nodiscard]] constexpr bool is_integer() const noexcept
    {
      return denominator_ == 1;
    }

    /*!
     * \brief The nearest `double`, ties to even: infinite past the largest finite one, subnormal or zero below the
     *        smallest normal one.
     * \return The value.
     */
    [[nodiscard]] constexpr double to_double() const
    {
      if (numerator_.is_zero()) {
        return 0.0;
      }
      const integer          magnitude        {abs(numerator_)};
      constexpr std::int64_t largest_exponent {1024};
      constexpr std::int64_t below_half_least {-1076};
      // e = ⌊log2(|n| / d)⌋, one of the two values the bit lengths allow: lengths or lengths − 1.
      const auto   lengths                    {static_cast<std::int64_t>(magnitude.bit_length()) -
                                               static_cast<std::int64_t>(denominator_.bit_length())};
      // Far enough out, an infinity or a zero whichever e is: no shift of a term by a length that large.
      if (lengths > largest_exponent || lengths <= below_half_least) {
        const double edge {lengths > 0 ? std::numeric_limits<double>::infinity() : 0.0};
        return numerator_.is_negative() ? -edge : edge;
      }
      const bool   upper                      {lengths >= 0 ? magnitude >= (denominator_ << static_cast<std::size_t>(lengths))
                                         : (magnitude << static_cast<std::size_t>(-lengths)) >= denominator_};
      const auto             e                {upper ? lengths : lengths - 1};
      double                 out              {std::numeric_limits<double>::infinity()};
      if (e < largest_exponent) {
        out = 0.0;
        if (e > below_half_least) {
          // The unit of the last place: 2^(e − 52) for a normal result, 2^-1074 for a subnormal one; q, the value in
          // those units rounded half to even, fits 53 bits (or is 2^53), so q · 2^unit is exact or overflows.
          const std::int64_t unit     {std::max<std::int64_t>(e - 52, -1074)};
          const integer      scaled_n {unit <= 0 ? magnitude << static_cast<std::size_t>(-unit) : magnitude};
          const integer      scaled_d {unit <= 0 ? denominator_ : denominator_ << static_cast<std::size_t>(unit)};
          quotient_remainder parts    {div_rem(scaled_n, scaled_d)};
          const auto         half     {(parts.remainder << 1) <=> scaled_d};
          if (half > 0 || (half == 0 && parts.quotient.is_odd())) {
            ++parts.quotient;
          }
          // Below 2^-1022 the unit is itself subnormal, read as 0 under a denormals-are-zero mode: by two normal powers.
          constexpr std::int64_t least_normal {-1022};
          constexpr std::int64_t lift         {64};
          const double           significand  {parts.quotient.to_double()};
          out = unit < least_normal ? (significand * power_of_two(unit + lift)) * power_of_two(-lift)
                                    : significand * power_of_two(unit);
        }
      }
      return numerator_.is_negative() ? -out : out;
    }

    /*!
     * \brief The value written in `base`: the numerator, then `/` and the denominator unless it is 1.
     * \param[in] base The base, from 2 to 36.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      std::string out {numerator_.to_string(base)};
      if (!is_integer()) {
        out += '/';
        out += denominator_.to_string(base);
      }
      return out;
    }

    //! \brief The value itself.
    [[nodiscard]] constexpr rational operator+() const
    {
      return *this;
    }

    //! \brief The opposite.
    [[nodiscard]] constexpr rational operator-() const
    {
      return rational {canonical_tag {}, -numerator_, denominator_};
    }

    //! \brief Adds `other`. \param[in] other The addend. \return This value.
    constexpr rational& operator+=(const rational& other)
    {
      *this = sum(*this, other, false);
      return *this;
    }

    //! \brief Subtracts `other`. \param[in] other The subtrahend. \return This value.
    constexpr rational& operator-=(const rational& other)
    {
      *this = sum(*this, other, true);
      return *this;
    }

    //! \brief Multiplies by `other`. \param[in] other The factor. \return This value.
    constexpr rational& operator*=(const rational& other)
    {
      *this = product(*this, other);
      return *this;
    }

    /*!
     * \brief Divides by `other`.
     * \param[in] other The divisor.
     * \return This value.
     * \throws algebraical::division_by_zero when `other` is zero.
     */
    constexpr rational& operator/=(const rational& other)
    {
      *this = product(*this, reciprocal(other));
      return *this;
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr rational operator+(const rational& a,
                                                      const rational& b)
    {
      return sum(a, b, false);
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a - b`.
    [[nodiscard]] friend constexpr rational operator-(const rational& a,
                                                      const rational& b)
    {
      return sum(a, b, true);
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr rational operator*(const rational& a,
                                                      const rational& b)
    {
      return product(a, b);
    }

    /*!
     * \brief The quotient.
     * \param[in] a,b The operands.
     * \return `a / b`.
     * \throws algebraical::division_by_zero when `b` is zero.
     */
    [[nodiscard]] friend constexpr rational operator/(const rational& a,
                                                      const rational& b)
    {
      return product(a, reciprocal(b));
    }

    //! \brief Equality, of the canonical representations. \param[in] a,b The operands.
    [[nodiscard]] friend constexpr bool operator==(const rational& a,
                                                   const rational& b) noexcept
    {
      return a.numerator_ == b.numerator_ && a.denominator_ == b.denominator_;
    }

    //! \brief The order, by the signs and then the cross products. \param[in] a,b The operands.
    [[nodiscard]] friend constexpr std::strong_ordering operator<=>(const rational& a,
                                                                    const rational& b)
    {
      if (a.sign() != b.sign()) {
        return a.sign() <=> b.sign();
      }
      if (a.denominator_ == b.denominator_) {
        return a.numerator_ <=> b.numerator_;
      }
      return (a.numerator_ * b.denominator_) <=> (b.numerator_ * a.denominator_);
    }

    /*!
     * \brief The reciprocal, `1 / x`.
     * \param[in] x The value.
     * \return Its reciprocal.
     * \throws algebraical::division_by_zero when `x` is zero.
     */
    [[nodiscard]] friend constexpr rational reciprocal(const rational& x)
    {
      if (x.is_zero()) {
        throw division_by_zero {"rational: division by zero"};
      }
      if (x.numerator_.is_negative()) {
        return rational {canonical_tag {}, -x.denominator_, -x.numerator_};
      }
      return rational {canonical_tag {}, x.denominator_, x.numerator_};
    }

    // pow (rational/functions.hpp) builds its result with the canonical constructor: powers of coprime terms are
    // coprime.
    friend constexpr rational pow(const rational& base,
                                  std::int64_t    exponent);

  private:

    //! \brief Selects the constructor that takes a numerator and a denominator already canonical.
    struct canonical_tag
    {};

    //! \brief A fraction known to be canonical. \param[in] numerator,denominator Its terms.
    constexpr rational(canonical_tag /* tag */,
                       integer numerator,
                       integer denominator) noexcept
      : numerator_ {std::move(numerator)}
        , denominator_ {std::move(denominator)}
    {}

    //! \brief Makes the denominator positive and the terms coprime.
    constexpr void reduce()
    {
      if (denominator_.is_negative()) {
        numerator_   = -numerator_;
        denominator_ = -denominator_;
      }
      const integer g {gcd(numerator_, denominator_)};
      if (g != 1) {
        numerator_   /= g;
        denominator_ /= g;
      }
    }

    /*!
     * \brief `a ± b` by Henrici's method: with `g = gcd(b.den, d.den)`, the sum is already canonical when `g` is 1,
     *        and otherwise only `gcd(t, g)` divides the new numerator `t`.
     * \param[in] a,b      The operands.
     * \param[in] subtract Whether to subtract `b`.
     * \return The sum or the difference.
     */
    [[nodiscard]] static constexpr rational sum(const rational& a,
                                                const rational& b,
                                                bool            subtract)
    {
      integer other {b.numerator_};
      if (subtract) {
        other = -other;
      }
      const integer g     {gcd(a.denominator_, b.denominator_)};
      if (g == 1) {
        return rational {canonical_tag {}, (a.numerator_ * b.denominator_) + (other * a.denominator_),
                         a.denominator_ * b.denominator_};
      }
      const integer a_part {a.denominator_ / g};
      const integer t      {(a.numerator_ * (b.denominator_ / g)) + (other * a_part)};
      const integer h      {gcd(t, g)};
      if (h == 1) {
        return rational {canonical_tag {}, t, a_part * b.denominator_};
      }
      return rational {canonical_tag {}, t / h, a_part * (b.denominator_ / h)};
    }

    /*!
     * \brief `a · b` by Henrici's method: each numerator reduced by the other's denominator first.
     * \param[in] a,b The factors.
     * \return The product.
     */
    [[nodiscard]] static constexpr rational product(const rational& a,
                                                    const rational& b)
    {
      if (a.is_zero() || b.is_zero()) {
        return rational {};
      }
      const integer g {gcd(a.numerator_, b.denominator_)};
      const integer h {gcd(b.numerator_, a.denominator_)};
      return rational {canonical_tag {}, (a.numerator_ / g) * (b.numerator_ / h),
                       (a.denominator_ / h) * (b.denominator_ / g)};
    }

    //! \brief `2^exponent` as a `double`, exact for an exponent from -1074 to 1023, by repeated squaring.
    //! \param[in] exponent The exponent.
    //! \return The power.
    [[nodiscard]] static constexpr double power_of_two(std::int64_t exponent) noexcept
    {
      double        base {exponent < 0 ? 0.5 : 2.0};
      std::uint64_t rest {static_cast<std::uint64_t>(exponent < 0 ? -exponent : exponent)};
      double        out  {1.0};
      while (rest != 0) {
        if ((rest & 1U) != 0) {
          out *= base;
        }
        base  *= base;
        rest >>= 1U;
      }
      return out;
    }

    /*!
     * \brief A number in decimal notation: a sign, digits with at most one point (at least one digit), then
     *        optionally `e` or `E`, a sign and digits.
     * \param[in] text The text.
     * \return Its value.
     * \throws std::invalid_argument when the text is not such a number.
     */
    [[nodiscard]] static constexpr rational parse_decimal(std::string_view text)
    {
      const std::size_t mark     {text.find_first_of("eE")};
      std::string_view  mantissa {text.substr(0, mark)};
      std::int64_t      exponent {0};
      if (mark != std::string_view::npos) {
        exponent = parse_exponent(text.substr(mark + 1));
      }
      std::string digits;
      if (!mantissa.empty() && (mantissa[0] == '+' || mantissa[0] == '-')) {
        digits.push_back(mantissa[0]);
        mantissa.remove_prefix(1);
      }
      const std::size_t point    {mantissa.find('.')};
      std::size_t       fraction {0};
      if (point != std::string_view::npos) {
        const std::string_view whole {mantissa.substr(0, point)};
        const std::string_view after {mantissa.substr(point + 1)};
        if (whole.empty() && after.empty()) {
          throw std::invalid_argument {"rational: no digit"};
        }
        digits  += whole;
        digits  += after;
        fraction = after.size();
      }
      else {
        digits += mantissa;
      }
      // An empty or signed run of digits, or a character that is no digit, is refused by integer's parser.
      const integer value {digits, 10};
      // Zero whatever the exponent: no power of ten computed for it.
      if (value.is_zero()) {
        return rational {};
      }
      exponent -= static_cast<std::int64_t>(fraction);
      if (exponent >= 0) {
        return rational {value * pow(integer {10}, static_cast<std::uint64_t>(exponent))};
      }
      return rational {value, pow(integer {10}, static_cast<std::uint64_t>(-exponent))};
    }

    /*!
     * \brief A decimal exponent: a sign, then one to 18 digits.
     * \param[in] text The text.
     * \return Its value.
     * \throws std::invalid_argument when the text is not such an exponent.
     */
    [[nodiscard]] static constexpr std::int64_t parse_exponent(std::string_view text)
    {
      bool negative {false};
      if (!text.empty() && (text[0] == '+' || text[0] == '-')) {
        negative = text[0] == '-';
        text.remove_prefix(1);
      }
      // Leading zeros do not count against the length.
      while (text.size() > 1 && text[0] == '0') {
        text.remove_prefix(1);
      }
      constexpr std::size_t longest {18};
      if (text.empty() || text.size() > longest) {
        throw std::invalid_argument {"rational: a malformed exponent"};
      }
      std::int64_t value {0};
      for (const char c : text) {
        if (c < '0' || c > '9') {
          throw std::invalid_argument {"rational: a malformed exponent"};
        }
        value = (value * 10) + (c - '0');
      }
      return negative ? -value : value;
    }

    integer numerator_;       //!< The numerator, of the sign of the value.
    integer denominator_ {1}; //!< The denominator, positive and coprime to the numerator.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_RATIONAL_VALUE_HPP
