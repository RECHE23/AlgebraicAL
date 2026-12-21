/*!
 * \file zmod.hpp
 * \brief \ref algebraical::zmod, a residue modulo `n`: an element of the ring `Z/nZ`, a field when `n` is prime. Its
 *        construction from an integer or a rational, its ring operators, division by a unit, the inverse and powers.
 *
 *        Its one key idea: a `zmod` carries its modulus, so it reads as a number (`x * y + 1`, `x / y`, `pow(x, e)`)
 *        and an operation on residues of two moduli is an error, not a silent reduction. Its value is always in
 *        `[0, n)`, so equality is equality of the representation. A single product is a product and a division;
 *        powers run in Montgomery's form, through \ref algebraical::pow_mod.
 */
#ifndef ALGEBRAICAL_FIELD_ZMOD_HPP
#define ALGEBRAICAL_FIELD_ZMOD_HPP

#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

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

    /*!
     * \brief The residue of an integer.
     * \param[in] value   The value, any integer.
     * \param[in] modulus The modulus, positive.
     * \throws std::domain_error when `modulus` is not positive.
     */
    constexpr zmod(const integer& value,
                   integer        modulus)
      : modulus_ {checked(std::move(modulus))}
        , value_ {reduce(value, modulus_)}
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
     * \throws std::domain_error when `x` is not a unit.
     */
    [[nodiscard]] friend constexpr zmod inverse(const zmod& x)
    {
      const std::optional<integer> found {mod_inverse(x.value_, x.modulus_)};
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
        , value_ {std::move(value)}
    {}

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
      if (modulus_ != other.modulus_) {
        throw std::domain_error {"zmod: residues of different moduli"};
      }
    }

    integer modulus_ {1}; //!< `n`, positive.
    integer value_;       //!< The value, in `[0, n)`.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_ZMOD_HPP
