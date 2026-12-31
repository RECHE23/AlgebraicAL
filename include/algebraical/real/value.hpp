/*!
 * \file algebraical/real/value.hpp
 * \brief \ref algebraical::real::bigfloat, a binary floating-point number whose precision is chosen per value: its
 *        special values (NaN, the infinities, the signed zeros), the six rounding modes (IEEE 754's five and MPFR's
 *        away from zero), the four operations and the square root correctly rounded in each, the comparisons, and the
 *        conversions from and to integers, rationals, `double` and decimal text, exact or correctly rounded.
 *
 *        Its one key idea: every result is the exact one rounded once. A finite value is `±m · 2^e`, `m` odd (so
 *        equal values have one representation), of at most `precision` bits; each operation computes enough of the
 *        exact result to round it as if it had it all. A sum keeps the far operand's bits only down to three below
 *        the result's last place and folds the rest into one sticky bit (the mantissa being odd, that bit is never
 *        zero), so its cost does not depend on how far apart the exponents are; a quotient and a square root are
 *        computed to one bit past the last place, and a nonzero remainder becomes a sticky bit below it. Between two
 *        representable values the result only has to land on the right side of the midpoint, which those bits
 *        decide exactly. Decimal text whose exponent is far out goes through Ziv's loop: bounds of the scaled value
 *        by directed roundings, the working precision doubled until both bounds round alike.
 */
#ifndef ALGEBRAICAL_REAL_VALUE_HPP
#define ALGEBRAICAL_REAL_VALUE_HPP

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

#include "../core/size.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"

namespace algebraical::real {

  /*!
   * \brief How a result between two representable values is rounded: IEEE 754's five attributes and MPFR's away
   *        from zero.
   */
  enum class rounding_mode : std::uint8_t
  {
    nearest_even,    //!< To the nearer, a tie to the even last bit (IEEE's roundTiesToEven, the default).
    nearest_away,    //!< To the nearer, a tie away from zero (IEEE's roundTiesToAway).
    toward_zero,     //!< Truncation (IEEE's roundTowardZero).
    toward_positive, //!< Up, toward +∞ (IEEE's roundTowardPositive).
    toward_negative, //!< Down, toward −∞ (IEEE's roundTowardNegative).
    away_from_zero   //!< Away from zero (MPFR's MPFR_RNDA).
  };

  //! \brief The precision a value takes when none is given: 53 bits, a `double`'s.
  inline constexpr std::size_t default_precision {53};

  //! \brief The largest precision, `2^31 − 1` bits.
  inline constexpr std::size_t max_precision {(std::size_t {1} << 31U) - 1};

  //! \brief The largest position of a finite value's leading bit, in absolute value: `|x|` lies in
  //!        `[2^−2^61, 2^(2^61 + 1))`; a result beyond throws `std::range_error`.
  inline constexpr std::int64_t exponent_limit {static_cast<std::int64_t>(std::uint64_t {1} << 61U)};

  class bigfloat;

  namespace detail {
    //! \brief The class of a value.
    enum class kind : std::uint8_t
    {
      zero,     //!< ±0.
      finite,   //!< Finite and nonzero.
      infinite, //!< ±∞.
      nan       //!< Not a number.
    };

    //! \brief An exact magnitude `m · 2^e`, before or after rounding.
    struct scaled
    {
      integer      magnitude; //!< `m`, not negative.
      std::int64_t exponent;  //!< `e`.
    };

    //! \brief The precision checked. \param[in] precision Bits. \return It.
    //! \throws std::invalid_argument when it is 0 or above \ref max_precision.
    [[nodiscard]] constexpr std::size_t checked_precision(std::size_t precision)
    {
      if (precision == 0 || precision > max_precision) {
        throw std::invalid_argument {"bigfloat: the precision must be from 1 to 2^31 - 1 bits"};
      }
      return precision;
    }

    //! \brief An integer known to fit 63 bits, as one. \param[in] value The integer. \return It.
    [[nodiscard]] constexpr std::int64_t small(const integer& value) noexcept
    {
      const auto magnitude {value.is_zero() ? std::int64_t {0} : static_cast<std::int64_t>(abs(value).limbs()[0])};
      return value.is_negative() ? -magnitude : magnitude;
    }

    //! \brief A bit count as a signed exponent. \param[in] bits The count, below 2^62. \return It.
    [[nodiscard]] constexpr std::int64_t signed_bits(std::size_t bits) noexcept
    {
      return static_cast<std::int64_t>(bits);
    }

    /*!
     * \brief Whether the rounding of a magnitude carries into its last kept bit.
     * \param[in] mode The mode. \param[in] negative The value's sign. \param[in] odd Whether the kept part is odd.
     * \param[in] above Whether the dropped part exceeds half a unit. \param[in] tie Whether it is exactly half.
     * \param[in] inexact Whether it is nonzero.
     * \return Whether to add one unit.
     */
    [[nodiscard]] constexpr bool carries(rounding_mode mode,
                                         bool          negative,
                                         bool          odd,
                                         bool          above,
                                         bool          tie,
                                         bool          inexact) noexcept
    {
      // A chain rather than a switch: every mode is one, and none is left for a branch nothing reaches.
      if (mode == rounding_mode::nearest_even) {
        return above || (tie && odd);
      }
      if (mode == rounding_mode::nearest_away) {
        return above || tie;
      }
      if (mode == rounding_mode::toward_zero) {
        return false;
      }
      if (mode == rounding_mode::toward_positive) {
        return inexact && !negative;
      }
      if (mode == rounding_mode::toward_negative) {
        return inexact && negative;
      }
      return inexact;
    }

    /*!
     * \brief `±m · 2^e` rounded to a multiple of `2^lowest`.
     * \param[in] value The exact magnitude, `m` positive. \param[in] negative Its sign.
     * \param[in] lowest The position of the last kept bit. \param[in] mode The rounding.
     * \return The rounded magnitude (possibly zero, or a power of two one bit longer), its exponent `max(e,
     *         lowest)`.
     */
    [[nodiscard]] constexpr scaled round_at(const scaled& value,
                                            bool          negative,
                                            std::int64_t  lowest,
                                            rounding_mode mode)
    {
      if (value.exponent >= lowest) {
        return value;
      }
      const std::int64_t shift   {lowest - value.exponent};
      integer            kept    {};
      bool               above   {false};
      bool               tie     {false};
      bool               inexact {true}; // m < 2^(shift − 1) when shift exceeds its bits: below half a unit, not zero
      if (shift <= signed_bits(value.magnitude.bit_length())) {
        const auto    count   {static_cast<std::size_t>(shift)};
        kept                  = value.magnitude >> count;
        const integer dropped {value.magnitude - (kept << count)};
        const auto    order   {dropped <=> (integer {1} << (count - 1))};
        above                 = order > 0;
        tie                   = order == 0;
        inexact               = !dropped.is_zero();
      }
      const bool odd   {kept.is_odd()};
      const bool carry {carries(mode, negative, odd, above, tie, inexact)};
      if (carry) {
        ++kept;
      }
      return scaled {.magnitude = std::move(kept), .exponent = lowest};
    }

    /*!
     * \brief The position of the leading bit of `m · 2^e`.
     * \param[in] value The magnitude, `m` positive.
     * \return `e + bits(m) − 1`.
     */
    [[nodiscard]] constexpr std::int64_t top(const scaled& value) noexcept
    {
      return value.exponent + signed_bits(value.magnitude.bit_length()) - 1;
    }
  } // namespace detail

  /*!
   * \brief A binary floating-point number with its own precision: NaN, ±∞, ±0, or `±m · 2^e` with `m` odd of at
   *        most `precision` bits.
   *
   *        Each operation rounds its exact result once, to the precision and in the mode it is given (the operators:
   *        the larger of the operands' precisions, to nearest, ties to even), so results are those of MPFR. The
   *        special values follow IEEE 754: an invalid operation (∞ − ∞, 0 · ∞, 0/0, ∞/∞, the square root of a
   *        negative number) gives NaN, a nonzero number divided by zero gives an infinity, an exact zero sum is +0
   *        but in the mode toward −∞, and NaN compares unordered, unequal even to itself. A finite result whose
   *        leading bit lies beyond ±2^61 throws `std::range_error`, rather than overflowing or underflowing.
   */
  class bigfloat
  {
  public:

    //! \brief +0, of the default precision.
    constexpr bigfloat() noexcept = default;

    //! \brief A copy. \param[in] other The value.
    constexpr bigfloat(const bigfloat& other) = default;

    //! \brief Takes `other`'s value, leaving it +0 of its precision (its magnitude moved out, never a finite value
    //! of magnitude 0). \param[in,out] other The value.
    constexpr bigfloat(bigfloat&& other) noexcept
      : magnitude_ {std::move(other.magnitude_)}
        , exponent_ {std::exchange(other.exponent_, 0)}
        , precision_ {other.precision_}
        , kind_ {std::exchange(other.kind_, detail::kind::zero)}
        , negative_ {std::exchange(other.negative_, false)}
    {}

    //! \brief A copy. \param[in] other The value. \return This number.
    constexpr bigfloat& operator=(const bigfloat& other) = default;

    //! \brief Takes `other`'s value, leaving it +0 of its precision. \param[in,out] other The value.
    //! \return This number.
    constexpr bigfloat& operator=(bigfloat&& other) noexcept
    {
      if (this != &other) {
        magnitude_ = std::move(other.magnitude_);
        exponent_  = std::exchange(other.exponent_, 0);
        precision_ = other.precision_;
        kind_      = std::exchange(other.kind_, detail::kind::zero);
        negative_  = std::exchange(other.negative_, false);
      }
      return *this;
    }

    constexpr ~bigfloat() = default;

    /*!
     * \brief An integer rounded to `precision` bits.
     * \param[in] value The integer. \param[in] precision The precision. \param[in] mode The rounding.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    constexpr explicit bigfloat(const integer& value,
                                std::size_t    precision = default_precision,
                                rounding_mode  mode      = rounding_mode::nearest_even)
      : precision_ {detail::checked_precision(precision)}
    {
      if (!value.is_zero()) {
        assign(value.is_negative(), detail::scaled {.magnitude = abs(value), .exponent = 0}, mode);
      }
    }

    /*!
     * \brief A rational rounded to `precision` bits.
     * \param[in] value The rational. \param[in] precision The precision. \param[in] mode The rounding.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    constexpr explicit bigfloat(const rational& value,
                                std::size_t     precision = default_precision,
                                rounding_mode   mode      = rounding_mode::nearest_even)
      : precision_ {detail::checked_precision(precision)}
    {
      if (!value.is_zero()) {
        assign(value.sign() < 0,
               quotient(detail::scaled {.magnitude = abs(value.numerator()), .exponent = 0},
                        detail::scaled {.magnitude = value.denominator(), .exponent = 0}, precision_),
               mode);
      }
    }

    /*!
     * \brief A `double`, exactly from 53 bits of precision, rounded below; NaN, the infinities and the signed zeros
     *        are kept.
     * \param[in] value The value. \param[in] precision The precision. \param[in] mode The rounding.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    constexpr explicit bigfloat(double        value,
                                std::size_t   precision = default_precision,
                                rounding_mode mode      = rounding_mode::nearest_even)
      : precision_ {detail::checked_precision(precision)}
    {
      constexpr unsigned      mantissa_bits {52};
      constexpr std::uint64_t exponent_mask {0x7ffU};
      const auto              bits          {std::bit_cast<std::uint64_t>(value)};
      const std::uint64_t     exponent      {(bits >> mantissa_bits) & exponent_mask};
      std::uint64_t           mantissa      {bits & ((std::uint64_t {1} << mantissa_bits) - 1)};
      negative_                             = (bits >> 63U) != 0;
      if (exponent == exponent_mask) {
        kind_ = mantissa == 0 ? detail::kind::infinite : detail::kind::nan;
      }
      else {
        std::int64_t scale {-1074};
        if (exponent != 0) {
          mantissa |= std::uint64_t {1} << mantissa_bits;
          scale     = static_cast<std::int64_t>(exponent) - 1075;
        }
        if (mantissa != 0) {
          assign(negative_, detail::scaled {.magnitude = integer {mantissa}, .exponent = scale}, mode);
        }
      }
    }

    /*!
     * \brief `m · 2^e`, rounded to `precision` bits.
     * \param[in] mantissa `m`. \param[in] exponent `e`. \param[in] precision The precision.
     * \param[in] mode The rounding.
     * \return The value.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] static constexpr bigfloat from_parts(const integer& mantissa,
                                                       std::int64_t   exponent,
                                                       std::size_t    precision = default_precision,
                                                       rounding_mode  mode      = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      if (!mantissa.is_zero()) {
        // Out of range whatever the mantissa (its bits being far fewer than 2^61), and the sums below kept in 64 bits.
        if (exponent > exponent_limit || exponent < -2 * exponent_limit) {
          throw std::range_error {"bigfloat: the exponent leaves the range of 2^61"};
        }
        out.assign(mantissa.is_negative(), detail::scaled {.magnitude = abs(mantissa), .exponent = exponent}, mode);
      }
      return out;
    }

    //! \brief NaN. \param[in] precision The precision. \return It.
    //! \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
    [[nodiscard]] static constexpr bigfloat nan(std::size_t precision = default_precision)
    {
      return special(detail::kind::nan, false, precision);
    }

    //! \brief An infinity. \param[in] negative Whether it is −∞. \param[in] precision The precision. \return It.
    //! \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
    [[nodiscard]] static constexpr bigfloat infinity(bool        negative  = false,
                                                     std::size_t precision = default_precision)
    {
      return special(detail::kind::infinite, negative, precision);
    }

    //! \brief A zero. \param[in] negative Whether it is −0. \param[in] precision The precision. \return It.
    //! \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
    [[nodiscard]] static constexpr bigfloat zero(bool        negative  = false,
                                                 std::size_t precision = default_precision)
    {
      return special(detail::kind::zero, negative, precision);
    }

    //! \brief The precision, in bits.
    [[nodiscard]] constexpr std::size_t precision() const noexcept
    {
      return precision_;
    }

    //! \brief Whether the value is NaN.
    [[nodiscard]] constexpr bool is_nan() const noexcept
    {
      return kind_ == detail::kind::nan;
    }

    //! \brief Whether the value is ±∞.
    [[nodiscard]] constexpr bool is_infinite() const noexcept
    {
      return kind_ == detail::kind::infinite;
    }

    //! \brief Whether the value is ±0.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return kind_ == detail::kind::zero;
    }

    //! \brief Whether the value is finite (zero included).
    [[nodiscard]] constexpr bool is_finite() const noexcept
    {
      return kind_ == detail::kind::zero || kind_ == detail::kind::finite;
    }

    //! \brief Whether the sign bit is set: a negative number, −0, −∞ (or a NaN so made).
    [[nodiscard]] constexpr bool is_negative() const noexcept
    {
      return negative_;
    }

    //! \brief The mantissa `m` of a finite value `m · 2^e`, odd and signed; zero otherwise.
    [[nodiscard]] constexpr integer mantissa() const
    {
      return negative_ ? -magnitude_ : magnitude_;
    }

    //! \brief The exponent `e` of a finite nonzero value `m · 2^e`; zero otherwise.
    [[nodiscard]] constexpr std::int64_t exponent() const noexcept
    {
      return exponent_;
    }

    /*!
     * \brief The exact value as a fraction.
     * \return It.
     * \throws std::domain_error when the value is NaN or infinite.
     */
    [[nodiscard]] constexpr rational to_rational() const
    {
      require_finite();
      if (kind_ == detail::kind::zero) {
        return rational {};
      }
      if (exponent_ >= 0) {
        return rational {mantissa() << algebraical::detail::checked_size(exponent_)};
      }
      return rational {mantissa(), integer {1} << algebraical::detail::checked_size(-exponent_)};
    }

    /*!
     * \brief The value rounded to an integer.
     * \param[in] mode The rounding.
     * \return It.
     * \throws std::domain_error when the value is NaN or infinite.
     */
    [[nodiscard]] constexpr integer to_integer(rounding_mode mode = rounding_mode::nearest_even) const
    {
      require_finite();
      if (kind_ == detail::kind::zero) {
        return integer {};
      }
      const detail::scaled rounded {detail::round_at(scaled(), negative_, 0, mode)};
      const integer        value   {rounded.magnitude << algebraical::detail::checked_size(rounded.exponent)};
      return negative_ ? -value : value;
    }

    /*!
     * \brief The nearest `double`, ties to even: an infinity past the largest finite one, subnormal or zero below
     *        the smallest normal one; NaN, the infinities and the signed zeros are kept.
     * \return The value.
     */
    [[nodiscard]] constexpr double to_double() const
    {
      constexpr std::int64_t largest   {1023};
      constexpr std::int64_t subnormal {-1074};
      double                 out       {std::numeric_limits<double>::quiet_NaN()};
      if (kind_ == detail::kind::infinite) {
        out = std::numeric_limits<double>::infinity();
      }
      else if (kind_ == detail::kind::zero) {
        out = 0.0;
      }
      else if (kind_ == detail::kind::finite) {
        const std::int64_t lead {detail::top(scaled())};
        out = std::numeric_limits<double>::infinity();
        if (lead <= largest) {
          const detail::scaled rounded {detail::round_at(scaled(), negative_,
                                                         std::max<std::int64_t>(lead - 52, subnormal),
                                                         rounding_mode::nearest_even)};
          if (rounded.magnitude.is_zero()) {
            out = 0.0;
          }
          else if (detail::top(rounded) <= largest) {
            // Below 2^-1022 the unit is itself subnormal, read as 0 under a denormals-are-zero mode: by two normal
            // powers.
            constexpr std::int64_t least_normal {-1022};
            constexpr std::int64_t lift         {64};
            const double           significand  {rounded.magnitude.to_double()};
            out = rounded.exponent < least_normal ? (significand * power_of_two(rounded.exponent + lift)) * power_of_two(-lift)
                                                  : significand * power_of_two(rounded.exponent);
          }
        }
      }
      return negative_ ? -out : out;
    }

    /*!
     * \brief The value in decimal scientific notation, correctly rounded to `digits` significant digits:
     *        `-1.25e-7`, trailing zeros of the fraction dropped; `0`, `-0`, `inf`, `-inf`, `nan`.
     * \param[in] digits The significant digits; 0 for enough to read the same value back at its precision,
     *            `⌈precision · log10 2⌉ + 1`.
     * \param[in] mode The rounding of the last digit.
     * \return The text.
     */
    [[nodiscard]] constexpr std::string to_string(std::size_t   digits = 0,
                                                  rounding_mode mode   = rounding_mode::nearest_even) const;

    /*!
     * \brief The value of decimal text, correctly rounded: an optional sign, digits with an optional point, an
     *        optional exponent `e` or `E` with an optional sign; or `inf`, `infinity`, `nan`, signed, in any case.
     * \param[in] text The text. \param[in] precision The precision. \param[in] mode The rounding.
     * \return The value.
     * \throws std::invalid_argument when the text is not such a number, or the precision is 0 or above
     *         \ref max_precision.
     * \throws std::range_error when the value's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] static constexpr bigfloat from_string(std::string_view text,
                                                        std::size_t      precision = default_precision,
                                                        rounding_mode    mode      = rounding_mode::nearest_even);

    //! \brief The value with its sign changed, exactly. \param[in] x The value. \return `−x`.
    [[nodiscard]] friend constexpr bigfloat operator-(bigfloat x)
    {
      x.negative_ = !x.negative_;
      return x;
    }

    //! \brief The sum, to the larger precision, ties to even. \param[in] x,y The terms. \return `x + y`.
    [[nodiscard]] friend constexpr bigfloat operator+(const bigfloat& x,
                                                      const bigfloat& y)
    {
      return add(x, y, std::max(x.precision_, y.precision_));
    }

    //! \brief The difference, to the larger precision, ties to even. \param[in] x,y The terms. \return `x − y`.
    [[nodiscard]] friend constexpr bigfloat operator-(const bigfloat& x,
                                                      const bigfloat& y)
    {
      return add(x, -y, std::max(x.precision_, y.precision_));
    }

    //! \brief The product, to the larger precision, ties to even. \param[in] x,y The factors. \return `x · y`.
    [[nodiscard]] friend constexpr bigfloat operator*(const bigfloat& x,
                                                      const bigfloat& y)
    {
      return mul(x, y, std::max(x.precision_, y.precision_));
    }

    //! \brief The quotient, to the larger precision, ties to even. \param[in] x,y The operands. \return `x / y`.
    [[nodiscard]] friend constexpr bigfloat operator/(const bigfloat& x,
                                                      const bigfloat& y)
    {
      return div(x, y, std::max(x.precision_, y.precision_));
    }

    /*!
     * \brief The correctly rounded sum.
     * \param[in] x,y The terms. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return `x + y`.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] friend constexpr bigfloat add(const bigfloat& x,
                                                const bigfloat& y,
                                                std::size_t     precision,
                                                rounding_mode   mode = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      if (x.is_nan() || y.is_nan() || (x.is_infinite() && y.is_infinite() && x.negative_ != y.negative_)) {
        out.kind_ = detail::kind::nan;
      }
      else if (x.is_infinite() || y.is_infinite()) {
        out.kind_     = detail::kind::infinite;
        out.negative_ = x.is_infinite() ? x.negative_ : y.negative_;
      }
      else if (x.is_zero() && y.is_zero()) {
        // +0 + −0 is +0, but −0 toward −∞; −0 + −0 is −0.
        out.negative_ = x.negative_ == y.negative_ ? x.negative_ : mode == rounding_mode::toward_negative;
      }
      // No reference chosen by `?:` between the operands: MSVC evaluates it wrongly during compilation.
      else if (x.is_zero()) {
        out.assign(y.negative_, y.scaled(), mode);
      }
      else if (y.is_zero()) {
        out.assign(x.negative_, x.scaled(), mode);
      }
      else if (detail::top(x.scaled()) >= detail::top(y.scaled())) {
        out.add_finite(x, y, mode);
      }
      else {
        out.add_finite(y, x, mode);
      }
      return out;
    }

    /*!
     * \brief The correctly rounded difference.
     * \param[in] x,y The terms. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return `x − y`.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] friend constexpr bigfloat sub(const bigfloat& x,
                                                const bigfloat& y,
                                                std::size_t     precision,
                                                rounding_mode   mode = rounding_mode::nearest_even)
    {
      return add(x, -y, precision, mode);
    }

    /*!
     * \brief The correctly rounded product.
     * \param[in] x,y The factors. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return `x · y`.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] friend constexpr bigfloat mul(const bigfloat& x,
                                                const bigfloat& y,
                                                std::size_t     precision,
                                                rounding_mode   mode = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      out.negative_ = x.negative_ != y.negative_;
      if (x.is_nan() || y.is_nan() || (x.is_infinite() && y.is_zero()) || (x.is_zero() && y.is_infinite())) {
        out.kind_ = detail::kind::nan;
      }
      else if (x.is_infinite() || y.is_infinite()) {
        out.kind_ = detail::kind::infinite;
      }
      else if (!x.is_zero() && !y.is_zero()) {
        out.assign(out.negative_,
                   detail::scaled {.magnitude = x.magnitude_ * y.magnitude_, .exponent = x.exponent_ + y.exponent_},
                   mode);
      }
      return out;
    }

    /*!
     * \brief The correctly rounded quotient.
     * \param[in] x,y The operands. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return `x / y`: an infinity for a nonzero `x` over a zero `y`, NaN for 0/0 and ∞/∞.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    [[nodiscard]] friend constexpr bigfloat div(const bigfloat& x,
                                                const bigfloat& y,
                                                std::size_t     precision,
                                                rounding_mode   mode = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      out.negative_ = x.negative_ != y.negative_;
      if (x.is_nan() || y.is_nan() || (x.is_infinite() && y.is_infinite()) || (x.is_zero() && y.is_zero())) {
        out.kind_ = detail::kind::nan;
      }
      else if (x.is_infinite() || y.is_zero()) {
        out.kind_ = detail::kind::infinite;
      }
      else if (!x.is_zero() && !y.is_infinite()) {
        out.assign(out.negative_, quotient(x.scaled(), y.scaled(), out.precision_), mode);
      }
      return out;
    }

    /*!
     * \brief The correctly rounded square root.
     * \param[in] x The operand. \param[in] precision The result's precision. \param[in] mode The rounding.
     * \return `√x`: NaN below zero, −0 for −0, +∞ for +∞.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr bigfloat sqrt(const bigfloat& x,
                                                 std::size_t     precision,
                                                 rounding_mode   mode = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      out.negative_ = x.negative_;
      if (x.is_nan() || (x.negative_ && !x.is_zero())) {
        out.kind_     = detail::kind::nan;
        out.negative_ = false;
      }
      else if (x.is_infinite()) {
        out.kind_ = detail::kind::infinite;
      }
      else if (!x.is_zero()) {
        // m · 2^e with e even, then m · 4^j with a root of at least precision + 1 bits.
        integer      m {x.magnitude_};
        std::int64_t e {x.exponent_};
        if ((e % 2) != 0) { // odd, of either sign
          m <<= 1U;
          --e;
        }
        const std::int64_t   wanted {(2 * detail::signed_bits(out.precision_)) + 2};
        const std::int64_t   j      {std::max<std::int64_t>(0, (wanted - detail::signed_bits(m.bit_length()) + 1) / 2)};
        const root_remainder root   {isqrt_rem(m << algebraical::detail::checked_size(2 * j))};
        out.assign(false,
                   detail::scaled {.magnitude = (root.root << 1U) + integer {root.remainder.is_zero() ? 0 : 1},
                                   .exponent  = ((e / 2) - j) - 1},
                   mode);
      }
      return out;
    }

    /*!
     * \brief The value rounded to another precision.
     * \param[in] x The value. \param[in] precision The precision. \param[in] mode The rounding.
     * \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] friend constexpr bigfloat round(const bigfloat& x,
                                                  std::size_t     precision,
                                                  rounding_mode   mode = rounding_mode::nearest_even)
    {
      bigfloat out {integer {}, precision};
      out.kind_     = x.kind_;
      out.negative_ = x.negative_;
      if (x.kind_ == detail::kind::finite) {
        out.assign(x.negative_, x.scaled(), mode);
      }
      return out;
    }

    //! \brief Equality of values: ±0 are equal, NaN equals nothing. \param[in] x,y The values. \return `x == y`.
    [[nodiscard]] friend constexpr bool operator==(const bigfloat& x,
                                                   const bigfloat& y) noexcept
    {
      return (x <=> y) == std::partial_ordering::equivalent;
    }

    //! \brief The order of values, unordered with NaN. \param[in] x,y The values. \return Their order.
    [[nodiscard]] friend constexpr std::partial_ordering operator<=>(const bigfloat& x,
                                                                     const bigfloat& y) noexcept
    {
      if (x.is_nan() || y.is_nan()) {
        return std::partial_ordering::unordered;
      }
      const int sx {x.sign()};
      const int sy {y.sign()};
      if (sx != sy || sx == 0) {
        return sx <=> sy;
      }
      // Of one sign: the larger magnitude is the larger value when positive.
      const std::strong_ordering magnitudes {compare_magnitudes(x, y)};
      return sx > 0 ? std::partial_ordering {magnitudes} : std::partial_ordering {0 <=> magnitudes};
    }

  private:

    integer       magnitude_;                      // m, odd, for a finite nonzero value; zero otherwise
    std::int64_t  exponent_  {0};                  // e
    std::size_t   precision_ {default_precision};  // bits
    detail::kind  kind_      {detail::kind::zero}; // the class
    bool          negative_  {false};              // the sign bit

    [[nodiscard]] static constexpr bigfloat special(detail::kind kind,
                                                    bool         negative,
                                                    std::size_t  precision)
    {
      bigfloat out {integer {}, precision};
      out.kind_     = kind;
      out.negative_ = negative;
      return out;
    }

    [[nodiscard]] constexpr detail::scaled scaled() const
    {
      return detail::scaled {.magnitude = magnitude_, .exponent = exponent_};
    }

    // −1, 0 or 1, ±∞ as ±1.
    [[nodiscard]] constexpr int sign() const noexcept
    {
      if (kind_ == detail::kind::zero) {
        return 0;
      }
      return negative_ ? -1 : 1;
    }

    // |x| against |y|, both nonzero, not NaN.
    [[nodiscard]] static constexpr std::strong_ordering compare_magnitudes(const bigfloat& x,
                                                                           const bigfloat& y) noexcept
    {
      if (x.is_infinite() || y.is_infinite()) {
        return static_cast<int>(x.is_infinite()) <=> static_cast<int>(y.is_infinite());
      }
      const std::int64_t tx {detail::top(x.scaled())};
      const std::int64_t ty {detail::top(y.scaled())};
      if (tx != ty) {
        return tx <=> ty;
      }
      // Equal leading positions: the mantissas aligned at the lower exponent.
      const std::int64_t low {std::min(x.exponent_, y.exponent_)};
      return (x.magnitude_ << algebraical::detail::checked_size(x.exponent_ - low)) <=>
             (y.magnitude_ << algebraical::detail::checked_size(y.exponent_ - low));
    }

    // NaN or ±∞ refused.
    constexpr void require_finite() const
    {
      if (!is_finite()) {
        throw std::domain_error {"bigfloat: not a finite value"};
      }
    }

    // 2^exponent as a double, exact for an exponent from −1074 to 1023.
    [[nodiscard]] static constexpr double power_of_two(std::int64_t exponent) noexcept
    {
      double        base {exponent < 0 ? 0.5 : 2.0};
      std::uint64_t n    {static_cast<std::uint64_t>(exponent < 0 ? -exponent : exponent)};
      double        out  {1.0};
      while (n != 0) {
        if ((n & 1U) != 0) {
          out *= base;
        }
        base *= base;
        n   >>= 1U;
      }
      return out;
    }

    /*!
     * \brief `a / b` to at least `precision + 1` bits, a nonzero remainder as a sticky last bit: exact enough to
     *        round to `precision` bits in any mode.
     * \param[in] a,b The magnitudes, positive. \param[in] precision The target precision.
     * \return The magnitude.
     */
    [[nodiscard]] static constexpr detail::scaled quotient(const detail::scaled& a,
                                                           const detail::scaled& b,
                                                           std::size_t           precision)
    {
      // a · 2^k / b has at least bits(a) + k − bits(b) bits: k makes them precision + 1.
      const std::int64_t k {std::max<std::int64_t>(0, detail::signed_bits(precision) + 1 +
                                                   detail::signed_bits(b.magnitude.bit_length()) -
                                                   detail::signed_bits(a.magnitude.bit_length()))};
      const quotient_remainder parts {div_rem(a.magnitude << algebraical::detail::checked_size(k), b.magnitude)};
      return detail::scaled {.magnitude = (parts.quotient << 1U) + integer {parts.remainder.is_zero() ? 0 : 1},
                             .exponent  = ((a.exponent - b.exponent) - k) - 1};
    }

    /*!
     * \brief `±value` rounded to this precision and stored, canonical: a zero, or an odd mantissa.
     * \param[in] negative The sign. \param[in] value The exact magnitude, positive. \param[in] mode The rounding.
     * \throws std::range_error when the result's leading bit lies beyond ±2^61.
     */
    constexpr void assign(bool                  negative,
                          const detail::scaled& value,
                          rounding_mode         mode)
    {
      const std::int64_t lowest  {detail::top(value) - detail::signed_bits(precision_) + 1};
      detail::scaled     rounded {detail::round_at(value, negative, lowest, mode)};
      const std::size_t  zeros   {rounded.magnitude.trailing_zeros()};
      rounded.magnitude        >>= zeros;
      rounded.exponent          += detail::signed_bits(zeros);
      const std::int64_t lead    {detail::top(rounded)};
      if (lead > exponent_limit || lead < -exponent_limit) {
        throw std::range_error {"bigfloat: the exponent leaves the range of 2^61"};
      }
      kind_      = detail::kind::finite;
      negative_  = negative;
      magnitude_ = std::move(rounded.magnitude);
      exponent_  = rounded.exponent;
    }

    // 10^n bounded below or above at w bits (mode toward −∞ or +∞), by squaring.
    [[nodiscard]] static constexpr bigfloat power_of_ten(std::uint64_t n,
                                                         std::size_t   w,
                                                         rounding_mode mode)
    {
      bigfloat out  {integer {1}, w};
      bigfloat base {integer {10}, w};
      while (n != 0) {
        if ((n & 1U) != 0) {
          out = mul(out, base, w, mode);
        }
        n >>= 1U;
        if (n != 0) {
          base = mul(base, base, w, mode);
        }
      }
      return out;
    }

    // A positive integer N scaled by 10^k, as bounds at w bits: below with `down`, above otherwise.
    [[nodiscard]] static constexpr bigfloat scaled_bound(const integer& n,
                                                         std::int64_t   k,
                                                         std::size_t    w,
                                                         bool           down)
    {
      const rounding_mode inward  {down ? rounding_mode::toward_negative : rounding_mode::toward_positive};
      const rounding_mode outward {down ? rounding_mode::toward_positive : rounding_mode::toward_negative};
      const auto          count   {static_cast<std::uint64_t>(k < 0 ? -k : k)};
      const bigfloat      base    {n, w, inward};
      return k >= 0 ? mul(base, power_of_ten(count, w, inward), w, inward)
                    : div(base, power_of_ten(count, w, outward), w, inward);
    }

    // |x| · 10^s rounded to an integer in `mode` (with x's sign), as a magnitude.
    [[nodiscard]] constexpr integer decimal_digits(std::int64_t  s,
                                                   rounding_mode mode) const
    {
      // Exact while the numbers stay as long as a few times the precision and the digits.
      const std::int64_t lead  {detail::top(scaled())};
      const std::int64_t bound {(16 * detail::signed_bits(precision_)) + 4096};
      integer            out   {};
      if (lead <= bound && lead >= -bound) {
        integer num {magnitude_};
        integer den {1};
        if (s >= 0) {
          num *= pow(integer {10}, static_cast<std::uint64_t>(s));
        }
        else {
          den = pow(integer {10}, static_cast<std::uint64_t>(-s));
        }
        if (exponent_ >= 0) {
          num <<= algebraical::detail::checked_size(exponent_);
        }
        else {
          den <<= algebraical::detail::checked_size(-exponent_);
        }
        const quotient_remainder parts {div_rem(num, den)};
        const auto               order {(parts.remainder << 1U) <=> den};
        out                            = parts.quotient;
        if (detail::carries(mode, negative_, out.is_odd(), order > 0, order == 0, !parts.remainder.is_zero())) {
          ++out;
        }
      }
      else {
        // Ziv's loop: the bounds of |x| · 10^s rounded alike decide the digits (no exact tie that far out).
        bool        found {false};
        std::size_t w     {precision_ + 64};
        while (!found) {
          const bigfloat lo {scaled_bound(magnitude_, s, w, true) * from_parts(integer {1}, exponent_, 1)};
          const bigfloat hi {scaled_bound(magnitude_, s, w, false) * from_parts(integer {1}, exponent_, 1)};
          const integer  a  {abs((negative_ ? -lo : lo).to_integer(mode))};
          const integer  b  {abs((negative_ ? -hi : hi).to_integer(mode))};
          found             = a == b;
          out               = a;
          w                *= 2;
        }
      }
      return out;
    }

    // a + b rounded to this precision, both finite and nonzero, a's leading bit at or above b's.
    constexpr void add_finite(const bigfloat& a,
                              const bigfloat& b,
                              rounding_mode   mode)
    {
      // Below `cut`, three bits under the result's last place, b's bits only matter as a sticky bit, provided that
      // b's leading bit lies two places below a's: then |a ± b| > |a| / 2, so that the sum loses at most one leading
      // bit to cancellation. Otherwise (b's leading bit next to a's, with a long mantissa) the sum is exact.
      const std::int64_t below {detail::top(a.scaled()) - detail::signed_bits(precision_) - 3};
      const std::int64_t cut   {std::min(a.exponent_, below)};
      std::int64_t       low   {cut - 1};
      integer            mb    {1};
      if (b.exponent_ >= cut || detail::top(b.scaled()) + 2 > detail::top(a.scaled())) {
        low = std::min(a.exponent_, b.exponent_);
        mb  = b.magnitude_ << algebraical::detail::checked_size(b.exponent_ - low);
      }
      else {
        // b truncated at cut, its odd mantissa losing at least its last bit: plus half a unit there.
        const std::int64_t shift {cut - b.exponent_};
        if (shift < detail::signed_bits(b.magnitude_.bit_length())) {
          mb += (b.magnitude_ >> static_cast<std::size_t>(shift)) << 1U;
        }
      }
      integer sum {a.magnitude_ << algebraical::detail::checked_size(a.exponent_ - low)};
      if (a.negative_ == b.negative_) {
        sum += mb;
      }
      else {
        sum -= mb;
      }
      if (sum.is_zero()) { // exact cancellation: +0, but −0 toward −∞
        negative_ = mode == rounding_mode::toward_negative;
      }
      else {
        assign(a.negative_ != sum.is_negative(), detail::scaled {.magnitude = abs(sum), .exponent = low}, mode);
      }
    }
  };

  constexpr std::string bigfloat::to_string(std::size_t   digits,
                                            rounding_mode mode) const
  {
    std::string out {negative_ ? "-" : ""};
    if (kind_ == detail::kind::nan) {
      return "nan";
    }
    if (kind_ == detail::kind::infinite) {
      return out + "inf";
    }
    if (kind_ == detail::kind::zero) {
      return out + "0";
    }
    // ⌈precision · log10 2⌉ + 1 digits read back as the same value (1234 / 4096 > log10 2).
    const std::size_t count {digits != 0 ? digits : (((precision_ * 1234) + 4095) / 4096) + 1};
    const integer     lower {pow(integer {10}, static_cast<std::uint64_t>(count - 1))};
    const integer     upper {lower * integer {10}};
    // k, the decimal exponent of the leading digit: ⌊(lead + 1/2) · log10 2⌋ estimated (|x| lies in [2^lead,
    // 2^(lead + 1))), then corrected by one either way.
    const integer      lead    {(2 * detail::top(scaled())) + 1};
    const integer      product {lead * integer {std::uint64_t {3010299956639811952U}}};
    std::int64_t       k       {detail::small(div_rem(product, pow(integer {10}, 19) * integer {2}, rounding::floor).quotient)};
    // Truncated, the digits lie in [10^(count − 1), 10^count) exactly for the leading digit's k.
    integer            value   {decimal_digits(detail::signed_bits(count) - 1 - k, rounding_mode::toward_zero)};
    while (value >= upper || value < lower) {
      k     += value >= upper ? 1 : -1;
      value  = decimal_digits(detail::signed_bits(count) - 1 - k, rounding_mode::toward_zero);
    }
    value = decimal_digits(detail::signed_bits(count) - 1 - k, mode);
    if (value == upper) { // 9.99… rounded up to 10.0…
      value = lower;
      ++k;
    }
    std::string text {value.to_string()};
    while (text.size() > 1 && text.back() == '0') {
      text.pop_back();
    }
    out += text.front();
    if (text.size() > 1) {
      out += '.';
      out.append(text, 1);
    }
    return out + "e" + integer {k}.to_string();
  }

  constexpr bigfloat bigfloat::from_string(std::string_view text,
                                           std::size_t      precision,
                                           rounding_mode    mode)
  {
    const auto  fail     {[] { throw std::invalid_argument {"bigfloat: not a decimal number"}; }};
    std::size_t at       {0};
    bool        negative {false};
    if (at < text.size() && (text[at] == '+' || text[at] == '-')) {
      negative = text[at] == '-';
      ++at;
    }
    std::string word {};
    for (std::size_t i {at}; i < text.size(); ++i) {
      const char c {text[i]};
      word += (c >= 'A' && c <= 'Z') ? static_cast<char>(c - 'A' + 'a') : c;
    }
    if (word == "inf" || word == "infinity") {
      return infinity(negative, precision);
    }
    if (word == "nan") {
      return nan(precision);
    }
    std::string  digits   {};
    std::int64_t fraction {0};
    bool         point    {false};
    while (at < text.size() && ((text[at] >= '0' && text[at] <= '9') || (text[at] == '.' && !point))) {
      if (text[at] == '.') {
        point = true;
      }
      else {
        digits   += text[at];
        fraction += point ? 1 : 0;
      }
      ++at;
    }
    if (digits.empty()) {
      fail();
    }
    std::int64_t exponent {0};
    if (at < text.size() && (text[at] == 'e' || text[at] == 'E')) {
      ++at;
      bool down {false};
      if (at < text.size() && (text[at] == '+' || text[at] == '-')) {
        down = text[at] == '-';
        ++at;
      }
      const std::size_t first           {at};
      // Saturated far past any exponent in range, so that it cannot wrap.
      constexpr std::int64_t saturation {static_cast<std::int64_t>(std::uint64_t {1} << 62U)};
      while (at < text.size() && text[at] >= '0' && text[at] <= '9') {
        exponent = exponent >= saturation / 10 ? saturation : (exponent * 10) + (text[at] - '0');
        ++at;
      }
      if (at == first) {
        fail();
      }
      exponent = down ? -exponent : exponent;
    }
    if (at != text.size()) {
      fail();
    }
    const integer      n   {digits};
    const std::int64_t k   {exponent - fraction};
    bigfloat           out {zero(negative, precision)};
    if (!n.is_zero()) {
      const std::int64_t bound {(4 * (detail::signed_bits(out.precision_) + detail::signed_bits(n.bit_length()))) + 64};
      if (k <= bound && k >= -bound) {
        if (k >= 0) {
          out.assign(negative, detail::scaled {.magnitude = n * pow(integer {10}, static_cast<std::uint64_t>(k)), .exponent = 0},
                     mode);
        }
        else {
          out.assign(negative,
                     quotient(detail::scaled {.magnitude = n, .exponent = 0},
                              detail::scaled {.magnitude = pow(integer {10}, static_cast<std::uint64_t>(-k)), .exponent = 0},
                              out.precision_),
                     mode);
        }
      }
      else {
        // Ziv's loop: n · 10^k bounded at w bits, w doubled until both bounds round alike (never a tie that far).
        bool        found {false};
        std::size_t w     {out.precision_ + 64};
        while (!found) {
          const bigfloat lo {scaled_bound(n, k, w, true)};
          const bigfloat hi {scaled_bound(n, k, w, false)};
          const bigfloat a  {round(negative ? -lo : lo, out.precision_, mode)};
          const bigfloat b  {round(negative ? -hi : hi, out.precision_, mode)};
          found             = a == b;
          out               = a;
          w                *= 2;
        }
      }
    }
    return out;
  }
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_VALUE_HPP
