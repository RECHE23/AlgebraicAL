/*!
 * \file algebraical/field/zmod.hpp
 * \brief \ref algebraical::zmod, a residue modulo `n`: an element of the ring `Z/nZ`, a field when `n` is prime. Its
 *        construction from an integer or a rational, its ring operators, division by a unit, the inverse and powers.
 *
 *        Its one key idea: a `zmod` carries its modulus, so it reads as a number (`x * y + 1`, `x / y`, `pow(x, e)`)
 *        and an operation on residues of two moduli is an error, not a silent reduction. Its value is always in
 *        `[0, n)`, so equality is equality of the representation. Modulo one limb, a product is reduced by a
 *        multiplication by the modulus's reciprocal (Möller and Granlund's division), prepared with the modulus; a
 *        longer modulus divides; powers run in Montgomery's form, through \ref algebraical::pow_mod.
 */
#ifndef ALGEBRAICAL_FIELD_ZMOD_HPP
#define ALGEBRAICAL_FIELD_ZMOD_HPP

#include <bit>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include "../core/limb.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"

namespace algebraical {

  /*!
   * \brief A residue modulo a positive `n`, its value in `[0, n)`.
   *
   *        The operators take two residues of one modulus, or a residue and an integer (reduced modulo the residue's
   *        modulus); residues of two moduli throw `std::domain_error`, as does division by a non-unit. Modulo 1 the
   *        ring has one element, 0, which is also 1 and a unit.
   */
  class zmod
  {
  public:

    //! \brief Zero modulo 1.
    constexpr zmod() = default;

    //! \brief A copy. \param[in] other The residue.
    constexpr zmod(const zmod& other) = default;

    //! \brief The residue of `other`, which is left zero modulo 1. \param[in,out] other The residue.
    constexpr zmod(zmod&& other) noexcept
      : modulus_ {std::exchange(other.modulus_, integer {1})}
        , word_ {std::exchange(other.word_, unit_word())}
        , value_ {std::move(other.value_)}
    {}

    //! \brief Copy assignment. \param[in] other The residue. \return This residue.
    constexpr zmod& operator=(const zmod& other) = default;

    //! \brief Move assignment; `other` is left zero modulo 1, unless it is this residue. \param[in,out] other The residue.
    //! \return This residue.
    constexpr zmod& operator=(zmod&& other) noexcept
    {
      zmod taken {std::move(other)};
      std::swap(modulus_, taken.modulus_);
      std::swap(word_, taken.word_);
      std::swap(value_, taken.value_);
      return *this;
    }

    //! \brief Destroys the residue.
    constexpr ~zmod() = default;

    /*!
     * \brief The residue of an integer.
     * \param[in] value   The value, any integer.
     * \param[in] modulus The modulus, positive.
     * \throws std::domain_error when `modulus` is not positive.
     */
    constexpr zmod(const integer& value,
                   integer        modulus)
      : modulus_ {checked(std::move(modulus))}
        , word_ {prepare(modulus_)}
        , value_ {reduce_value(value)}
    {}

    /*!
     * \brief The residue of a built-in integer.
     * \param[in] value   The value, any integer.
     * \param[in] modulus The modulus, positive.
     * \throws std::domain_error when `modulus` is not positive.
     */
    template <builtin_integer T>
    constexpr zmod(T       value,
                   integer modulus)
      : zmod {integer {value}, std::move(modulus)}
    {}

    /*!
     * \brief The residue of a rational: its numerator times the inverse of its denominator.
     * \param[in] value   The value, its denominator coprime to `modulus`.
     * \param[in] modulus The modulus, positive.
     * \throws std::domain_error when `modulus` is not positive or the denominator shares a factor with it.
     */
    constexpr zmod(const rational& value,
                   integer         modulus)
      : zmod {value.numerator(), std::move(modulus)}
    {
      *this *= inverse(zmod {value.denominator(), modulus_});
    }

    //! \brief The value. \return It, in `[0, n)`.
    [[nodiscard]] constexpr const integer& value() const noexcept
    {
      return value_;
    }

    //! \brief The modulus. \return `n`.
    [[nodiscard]] constexpr const integer& modulus() const noexcept
    {
      return modulus_;
    }

    //! \brief Whether the residue is zero. \return Whether it is.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return value_.is_zero();
    }

    //! \brief Whether the residue is a unit, coprime to the modulus. \return Whether it is.
    [[nodiscard]] constexpr bool is_unit() const
    {
      return gcd(value_, modulus_) == 1;
    }

    /*!
     * \brief The residue in text, `value (mod n)`.
     * \param[in] base The base, in `[2, 36]`.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      return value_.to_string(base) + " (mod " + modulus_.to_string(base) + ")";
    }

    //! \brief The residue itself. \return A copy.
    [[nodiscard]] constexpr zmod operator+() const
    {
      return *this;
    }

    //! \brief The opposite. \return `−x`.
    [[nodiscard]] constexpr zmod operator-() const
    {
      zmod result {*this};
      if (!result.value_.is_zero()) {
        result.value_ = modulus_ - value_;
      }
      return result;
    }

    //! \brief `x += y`. \param[in] other `y`. \return `x`. \throws std::domain_error when the moduli differ.
    constexpr zmod& operator+=(const zmod& other)
    {
      same_modulus(other);
      if (word_.divisor != 0) {
        const limb a   {low_word(value_)};
        const limb sum {a + low_word(other.value_)};
        const limb n   {low_word(modulus_)};
        // A carry past 2^64 or a sum at or past n: one subtraction (wrapping) brings it into [0, n).
        if (sum < a || sum >= n) {
          value_ = integer {sum - n};
        }
        else {
          value_ = integer {sum};
        }
        return *this;
      }
      value_ += other.value_;
      if (value_ >= modulus_) {
        value_ -= modulus_;
      }
      return *this;
    }

    //! \brief `x −= y`. \param[in] other `y`. \return `x`. \throws std::domain_error when the moduli differ.
    constexpr zmod& operator-=(const zmod& other)
    {
      same_modulus(other);
      if (word_.divisor != 0) {
        const limb a {low_word(value_)};
        const limb b {low_word(other.value_)};
        // Below zero, adding n (wrapping) brings it into [0, n).
        if (a < b) {
          value_ = integer {a - b + low_word(modulus_)};
        }
        else {
          value_ = integer {a - b};
        }
        return *this;
      }
      value_ -= other.value_;
      if (value_.is_negative()) {
        value_ += modulus_;
      }
      return *this;
    }

    //! \brief `x *= y`. \param[in] other `y`. \return `x`. \throws std::domain_error when the moduli differ.
    constexpr zmod& operator*=(const zmod& other)
    {
      same_modulus(other);
      if (word_.divisor != 0) {
        const double_limb product {mul_wide(low_word(value_), low_word(other.value_))};
        value_ = integer {word_remainder(product.high, product.low)};
        return *this;
      }
      value_ = (value_ * other.value_) % modulus_;
      return *this;
    }

    /*!
     * \brief `x /= y`, `x` times the inverse of `y`.
     * \param[in] other `y`, a unit.
     * \return `x`.
     * \throws std::domain_error when the moduli differ or `y` is not a unit.
     */
    constexpr zmod& operator/=(const zmod& other)
    {
      same_modulus(other);
      return *this *= inverse(other);
    }

    //! \brief `x += y`. \param[in] other `y`, reduced. \return `x`.
    constexpr zmod& operator+=(const integer& other)
    {
      return *this += zmod {other, modulus_};
    }

    //! \brief `x −= y`. \param[in] other `y`, reduced. \return `x`.
    constexpr zmod& operator-=(const integer& other)
    {
      return *this -= zmod {other, modulus_};
    }

    //! \brief `x *= y`. \param[in] other `y`, reduced. \return `x`.
    constexpr zmod& operator*=(const integer& other)
    {
      return *this *= zmod {other, modulus_};
    }

    //! \brief `x /= y`. \param[in] other `y`, a unit once reduced. \return `x`. \throws std::domain_error when not.
    constexpr zmod& operator/=(const integer& other)
    {
      return *this /= zmod {other, modulus_};
    }

    //! \brief `a + b`. \param[in] a,b The addends, of one modulus. \return The sum. \throws std::domain_error if not.
    [[nodiscard]] friend constexpr zmod operator+(zmod        a,
                                                  const zmod& b)
    {
      a += b;
      return a;
    }

    //! \brief `a − b`. \param[in] a,b The operands, of one modulus. \return The difference. \throws std::domain_error
    //!        if not.
    [[nodiscard]] friend constexpr zmod operator-(zmod        a,
                                                  const zmod& b)
    {
      a -= b;
      return a;
    }

    //! \brief `a · b`. \param[in] a,b The factors, of one modulus. \return The product. \throws std::domain_error if
    //!        not.
    [[nodiscard]] friend constexpr zmod operator*(zmod        a,
                                                  const zmod& b)
    {
      a *= b;
      return a;
    }

    //! \brief `a / b`. \param[in] a,b The operands, of one modulus, `b` a unit. \return The quotient.
    //! \throws std::domain_error when the moduli differ or `b` is not a unit.
    [[nodiscard]] friend constexpr zmod operator/(zmod        a,
                                                  const zmod& b)
    {
      a /= b;
      return a;
    }

    //! \brief `a + b`. \param[in] a The residue. \param[in] b The integer, reduced. \return The sum.
    [[nodiscard]] friend constexpr zmod operator+(zmod           a,
                                                  const integer& b)
    {
      a += b;
      return a;
    }

    //! \brief `a − b`. \param[in] a The residue. \param[in] b The integer, reduced. \return The difference.
    [[nodiscard]] friend constexpr zmod operator-(zmod           a,
                                                  const integer& b)
    {
      a -= b;
      return a;
    }

    //! \brief `a · b`. \param[in] a The residue. \param[in] b The integer, reduced. \return The product.
    [[nodiscard]] friend constexpr zmod operator*(zmod           a,
                                                  const integer& b)
    {
      a *= b;
      return a;
    }

    //! \brief `a / b`. \param[in] a The residue. \param[in] b The integer, a unit once reduced. \return The quotient.
    //! \throws std::domain_error when `b` is not a unit.
    [[nodiscard]] friend constexpr zmod operator/(zmod           a,
                                                  const integer& b)
    {
      a /= b;
      return a;
    }

    //! \brief `a + b`. \param[in] a The integer, reduced. \param[in] b The residue. \return The sum.
    [[nodiscard]] friend constexpr zmod operator+(const integer& a,
                                                  const zmod&    b)
    {
      return zmod {a, b.modulus_} + b;
    }

    //! \brief `a − b`. \param[in] a The integer, reduced. \param[in] b The residue. \return The difference.
    [[nodiscard]] friend constexpr zmod operator-(const integer& a,
                                                  const zmod&    b)
    {
      return zmod {a, b.modulus_} - b;
    }

    //! \brief `a · b`. \param[in] a The integer, reduced. \param[in] b The residue. \return The product.
    [[nodiscard]] friend constexpr zmod operator*(const integer& a,
                                                  const zmod&    b)
    {
      return zmod {a, b.modulus_} *b;
    }

    //! \brief `a / b`. \param[in] a The integer, reduced. \param[in] b The residue, a unit. \return The quotient.
    //! \throws std::domain_error when `b` is not a unit.
    [[nodiscard]] friend constexpr zmod operator/(const integer& a,
                                                  const zmod&    b)
    {
      return zmod {a, b.modulus_} / b;
    }

    //! \brief Equality: one modulus and one value. \param[in] a,b The residues. \return Whether they are equal.
    [[nodiscard]] friend constexpr bool operator==(const zmod& a,
                                                   const zmod& b) = default;

    //! \brief Congruence with an integer. \param[in] a The residue. \param[in] b The integer. \return Whether `b ≡
    //!        a (mod n)`.
    [[nodiscard]] friend constexpr bool operator==(const zmod&    a,
                                                   const integer& b)
    {
      return a.value_ == reduce(b, a.modulus_);
    }

    /*!
     * \brief The inverse of a unit.
     * \param[in] x The residue, a unit.
     * \return `x⁻¹`.
     * \throws algebraical::division_by_zero when `x` is zero, the modulus above 1.
     * \throws std::domain_error when `x` is another non-unit.
     */
    [[nodiscard]] friend constexpr zmod inverse(const zmod& x)
    {
      const std::optional<integer> found {mod_inverse(x.value_, x.modulus_)};
      if (!found.has_value() && x.value_.is_zero()) { // zero is a unit modulo 1
        throw division_by_zero {"zmod: inverse of zero"};
      }
      if (!found.has_value()) {
        throw std::domain_error {"zmod: not a unit"};
      }
      return zmod {canonical_tag {}, *found, x.modulus_};
    }

    /*!
     * \brief `x^e`, in Montgomery's form for an odd modulus; a negative exponent powers the inverse.
     * \param[in] x The base; a unit when `e` is negative.
     * \param[in] e The exponent; `x^0` is 1.
     * \return The power.
     * \throws std::domain_error when `e` is negative and `x` not a unit.
     */
    [[nodiscard]] friend constexpr zmod pow(const zmod&    x,
                                            const integer& e)
    {
      if (e.is_negative()) {
        return pow(inverse(x), -e);
      }
      return zmod {canonical_tag {}, pow_mod(x.value_, e, x.modulus_), x.modulus_};
    }

  private:

    //! \brief Selects the constructor that takes a value already in `[0, n)`.
    struct canonical_tag
    {};

    //! \brief A residue from a value already reduced. \param[in] value The value. \param[in] modulus The modulus.
    constexpr zmod(canonical_tag /* tag */,
                   integer value,
                   integer modulus)
      : modulus_ {std::move(modulus)}
        , word_ {prepare(modulus_)}
        , value_ {std::move(value)}
    {}

    /*!
     * \brief A one-limb modulus `n` made ready for division by products (Möller and Granlund): `n` shifted up until
     *        its top bit is set, and that divisor's reciprocal. All zero for a longer modulus.
     */
    struct word_modulus
    {
      limb     divisor;    //!< `n · 2^shift`, its top bit set; 0 when `n` has more than one limb.
      limb     reciprocal; //!< `reciprocal_2by1(divisor)`.
      unsigned shift;      //!< The shift, in [0, 63].

      //! \brief Equality of the members. \return Whether they are equal.
      [[nodiscard]] constexpr bool operator==(const word_modulus& other) const noexcept = default;
    };

    //! \brief The word form of the modulus 1. \return It.
    [[nodiscard]] static constexpr word_modulus unit_word() noexcept
    {
      constexpr limb top {limb {1} << 63U};
      return {.divisor = top, .reciprocal = reciprocal_2by1(top), .shift = 63};
    }

    //! \brief The word form of a modulus. \param[in] modulus The modulus, positive. \return It; zero when the
    //!        modulus has more than one limb.
    [[nodiscard]] static constexpr word_modulus prepare(const integer& modulus)
    {
      if (modulus.limbs().size() != 1) {
        return {.divisor = 0, .reciprocal = 0, .shift = 0};
      }
      const limb     n     {modulus.limbs()[0]};
      const auto     shift {static_cast<unsigned>(std::countl_zero(n))};
      const limb     d     {n << shift};
      return {.divisor = d, .reciprocal = reciprocal_2by1(d), .shift = shift};
    }

    //! \brief The lowest limb of a value, 0 for zero. \param[in] x The value. \return The limb.
    [[nodiscard]] static constexpr limb low_word(const integer& x) noexcept
    {
      const natural::const_limbs digits {x.limbs()};
      return digits.empty() ? limb {0} : digits[0];
    }

    //! \brief `(high · 2^64 + low) mod n` for a one-limb `n`, `high < n`. \param[in] high,low The dividend.
    //! \return The remainder.
    [[nodiscard]] constexpr limb word_remainder(limb high,
                                                limb low) const noexcept
    {
      // Shifted by `shift` the dividend stays below divisor · 2^64; `(low >> 1) >> (63 − shift)` is `low >> (64 −
      // shift)` without the undefined shift by 64 when `shift` is 0.
      const unsigned s     {word_.shift};
      const limb     upper {(high << s) | ((low >> 1U) >> (63U - s))};
      return div_2by1(upper, low << s, word_.divisor, word_.reciprocal).remainder >> s;
    }

    //! \brief A value reduced modulo this residue's modulus, through the word form when both fit one limb.
    //! \param[in] x The value. \return `x mod n`, in `[0, n)`.
    [[nodiscard]] constexpr integer reduce_value(const integer& x) const
    {
      if (word_.divisor != 0 && x.limbs().size() <= 1) {
        const limb r {word_remainder(0, low_word(x))};
        if (x.is_negative() && r != 0) {
          return integer {low_word(modulus_) - r};
        }
        return integer {r};
      }
      return reduce(x, modulus_);
    }

    //! \brief The modulus, checked. \param[in] modulus The modulus. \return It. \throws std::domain_error when it is
    //!        not positive.
    [[nodiscard]] static constexpr integer checked(integer modulus)
    {
      if (modulus.sign() <= 0) {
        throw std::domain_error {"zmod: the modulus must be positive"};
      }
      return modulus;
    }

    //! \brief `x mod n`, in `[0, n)`. \param[in] x The value. \param[in] n The modulus. \return The residue.
    [[nodiscard]] static constexpr integer reduce(const integer& x,
                                                  const integer& n)
    {
      return div_rem(x, n, rounding::euclidean).remainder;
    }

    //! \brief Checks that two residues share their modulus. \param[in] other The other residue.
    //! \throws std::domain_error when they do not.
    constexpr void same_modulus(const zmod& other) const
    {
      // A one-limb modulus is its word form (a longer one has none): comparing those spares comparing the integers.
      if (word_.divisor != 0) {
        if (word_ != other.word_) {
          throw std::domain_error {"zmod: residues of different moduli"};
        }
        return;
      }
      if (modulus_ != other.modulus_) {
        throw std::domain_error {"zmod: residues of different moduli"};
      }
    }

    integer      modulus_ {1};                    //!< `n`, positive.
    word_modulus word_    {unit_word()};          //!< `n` made ready for division by products, when it fits one limb.
    integer      value_;                          //!< The value, in `[0, n)`.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_ZMOD_HPP
