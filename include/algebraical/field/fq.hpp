/*!
 * \file algebraical/field/fq.hpp
 * \brief \ref algebraical::fq, an element of a finite field `GF(p^k) = GF(p)[a] / (f(a))` chosen at run time, and
 *        \ref algebraical::fq_field, that field: a prime `p` below 2^64 and a monic irreducible `f` of degree `k`.
 *
 *        Where \ref algebraical::gfq "gfq<P, K>" fixes its field at compile time, an `fq` carries its field as a
 *        \ref algebraical::zmod carries its modulus: the degree can follow the data, as when an algorithm over a
 *        small prime field needs more points than the field has and moves to an extension large enough. The
 *        arithmetic is \ref algebraical::gfq "gfq"'s (schoolbook products reduced by `f`, the inverse by the extended
 *        Euclidean algorithm over `GF(p)`, the Frobenius map `x ↦ x^p` for the trace and the norm); `f` defaults to
 *        the least monic irreducible polynomial of degree `k`, as there, and a given one is checked by Rabin's test.
 */
#ifndef ALGEBRAICAL_FIELD_FQ_HPP
#define ALGEBRAICAL_FIELD_FQ_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../integer/value.hpp"
#include "../ntheory/primes.hpp"
#include "extension.hpp"
#include "ring.hpp"
#include "zmod.hpp"

namespace algebraical {

  namespace detail {

    //! \brief The one coefficient 0: the modulus `x` below its leading 1, and zero, of `GF(2)`, which a moved-from
    //!        field and element are (their storage taken, nothing allocated).
    inline constexpr std::array<limb, 1> fq_zero_digit {0};

    //! \brief A modulus or coefficients as stored, an empty (moved-from) one read as \ref fq_zero_digit.
    //! \param[in] digits The storage. \return Its words.
    [[nodiscard]] constexpr std::span<const limb> fq_digits(const std::vector<limb>& digits) noexcept
    {
      if (digits.empty()) {
        return fq_zero_digit;
      }
      return digits;
    }

    //! \brief A characteristic as a word. \param[in] p The characteristic. \return It.
    //! \throws std::domain_error when it is not a prime below 2^64.
    [[nodiscard]] constexpr limb fq_characteristic(const integer& p)
    {
      if (p < integer {2} || p.bit_length() > limb_bits || !ntheory::is_prime(p)) {
        throw std::domain_error {"fq: the characteristic must be a prime below 2^64"};
      }
      return p.to<limb>();
    }
  } // namespace detail

  /*!
   * \brief A finite field `GF(p^k)`: its characteristic `p`, a prime below 2^64, and its modulus, a monic irreducible
   *        polynomial of degree `k >= 1` over `GF(p)`. Equal when both are; the default is `GF(2)`, its modulus `x`,
   *        and so is a field moved from (its modulus taken, without allocating: an empty one reads as `x`).
   */
  class fq_field
  {
  public:

    //! \brief `GF(2)`.
    constexpr fq_field() = default;

    //! \brief A copy. \param[in] other The field.
    constexpr fq_field(const fq_field& other) = default;

    //! \brief Takes `other`'s modulus, leaving it `GF(2)`, without allocating. \param[in,out] other The field.
    constexpr fq_field(fq_field&& other) noexcept
      : arithmetic_ {std::exchange(other.arithmetic_, detail::word_modulus {2})}
        , modulus_ {std::exchange(other.modulus_, {})}
    {}

    //! \brief A copy. \param[in] other The field. \return This field.
    constexpr fq_field& operator=(const fq_field& other) = default;

    //! \brief Takes `other`'s modulus, leaving it `GF(2)` (as the move constructor does). \param[in,out] other The field.
    //! \return This field.
    constexpr fq_field& operator=(fq_field&& other) noexcept
    {
      if (this != &other) {
        arithmetic_ = std::exchange(other.arithmetic_, detail::word_modulus {2});
        modulus_    = std::exchange(other.modulus_, {});
      }
      return *this;
    }

    constexpr ~fq_field() = default;

    /*!
     * \brief `GF(p^k)`, its modulus the least monic irreducible polynomial of degree `k` (its coefficients below the
     *        leading 1 read as the digits of a number in base `p`, the constant first).
     * \param[in] p The characteristic. \param[in] k The degree.
     * \throws std::domain_error when `p` is not a prime below 2^64.
     * \throws std::invalid_argument when `k` is 0.
     */
    constexpr fq_field(const integer& p,
                       std::size_t    k) :
      arithmetic_ {detail::fq_characteristic(p)}
    {
      if (k == 0) {
        throw std::invalid_argument {"fq: the degree must be positive"};
      }
      modulus_ = detail::least_irreducible(arithmetic_.value, k);
    }

    /*!
     * \brief `GF(p)[a] / (f(a))` for a given monic `f`.
     * \param[in] p The characteristic.
     * \param[in] modulus The coefficients of `f` below its leading 1, the constant first, each reduced modulo `p`;
     *            their count is the degree.
     * \throws std::domain_error when `p` is not a prime below 2^64, or `f` is reducible.
     * \throws std::invalid_argument when there is no coefficient.
     */
    constexpr fq_field(const integer&           p,
                       std::span<const integer> modulus) :
      arithmetic_ {detail::fq_characteristic(p)}
    {
      if (modulus.empty()) {
        throw std::invalid_argument {"fq: the degree must be positive"};
      }
      modulus_.clear();
      for (const integer& c : modulus) {
        modulus_.push_back(detail::gf_reduce(c, arithmetic_.value));
      }
      if (!detail::ext_is_irreducible(modulus_, arithmetic_)) {
        throw std::domain_error {"fq: the modulus must be irreducible"};
      }
    }

    //! \brief The characteristic. \return `p`.
    [[nodiscard]] constexpr integer characteristic() const
    {
      return integer {arithmetic_.value};
    }

    //! \brief The degree over `GF(p)`. \return `k`.
    [[nodiscard]] constexpr std::size_t degree() const noexcept
    {
      return modulus().size();
    }

    //! \brief The number of elements. \return `p^k`.
    [[nodiscard]] constexpr integer order() const
    {
      return pow(characteristic(), degree());
    }

    //! \brief The modulus below its leading 1, the constant first. \return Its `k` coefficients.
    [[nodiscard]] constexpr std::span<const limb> modulus() const noexcept
    {
      return detail::fq_digits(modulus_);
    }

    //! \brief The characteristic, ready for products. \return It.
    [[nodiscard]] constexpr const detail::word_modulus& arithmetic() const noexcept
    {
      return arithmetic_;
    }

    //! \brief Equality: the same characteristic and modulus. \param[in] a,b The fields. \return Whether equal.
    [[nodiscard]] friend constexpr bool operator==(const fq_field& a,
                                                   const fq_field& b) noexcept
    {
      return a.arithmetic_.value == b.arithmetic_.value &&
             std::ranges::equal(detail::fq_digits(a.modulus_), detail::fq_digits(b.modulus_));
    }

  private:

    detail::word_modulus arithmetic_ {2};                    //!< The characteristic, ready for products.
    std::vector<limb>    modulus_    {std::vector<limb>(1)}; //!< The modulus below its leading 1; empty (`x`) when moved from.
  };

  /*!
   * \brief An element of a finite field \ref fq_field chosen at run time: `k` coefficients in `GF(p)`, low first, in
   *        the basis `1, a, …, a^(k − 1)`, `a` the class of the variable.
   *
   *        The ring operators and `/` on two elements of one field (two fields throw `std::domain_error`; division by
   *        zero throws `algebraical::division_by_zero`), `inverse`, `pow`, `frobenius` (`x^p`), `trace` and `norm`
   *        into `GF(p)` (as \ref zmod), and the text, a polynomial in `a`. Made from an integer (its image in `GF(p)`),
   *        from coefficients, or from \ref generator. The default is zero in `GF(2)`, and so is an element moved from
   *        (its coefficients taken, without allocating: none read as zero).
   *
   *        Each element holds its field by value, so that making, copying or returning one allocates twice, its
   *        coefficients and its field's modulus; where that matters, use `gfq<P, K>` (no allocation) or keep the
   *        coefficients as words beside one \ref fq_field.
   */
  class fq
  {
  public:

    //! \brief Zero in `GF(2)`.
    constexpr fq() = default;

    //! \brief A copy. \param[in] other The element.
    constexpr fq(const fq& other) = default;

    //! \brief Takes `other`'s value, leaving it zero in `GF(2)`, without allocating. \param[in,out] other The element.
    constexpr fq(fq&& other) noexcept
      : field_ {std::move(other.field_)}
        , coefficients_ {std::exchange(other.coefficients_, {})}
    {}

    //! \brief A copy. \param[in] other The element. \return This element.
    constexpr fq& operator=(const fq& other) = default;

    //! \brief Takes `other`'s value, leaving it zero in `GF(2)` (as the move constructor does).
    //! \param[in,out] other The element. \return This element.
    constexpr fq& operator=(fq&& other) noexcept
    {
      if (this != &other) {
        field_        = std::move(other.field_);
        coefficients_ = std::exchange(other.coefficients_, {});
      }
      return *this;
    }

    constexpr ~fq() = default;

    //! \brief The image of an integer, in `GF(p)`. \param[in] value The integer. \param[in] field The field.
    constexpr fq(const integer& value,
                 fq_field       field) :
      field_ {std::move(field)},
      coefficients_(field_.degree(), 0)
    {
      coefficients_[0] = detail::gf_reduce(value, field_.arithmetic().value);
    }

    /*!
     * \brief The element of given coefficients, low first, each reduced modulo `p`; missing ones are zero.
     * \param[in] coefficients At most `k` coefficients. \param[in] field The field.
     * \return The element.
     * \throws std::invalid_argument when there are more than `k`.
     */
    [[nodiscard]] static constexpr fq from_coefficients(std::span<const integer> coefficients,
                                                        const fq_field&          field)
    {
      detail::require_coefficient_count(coefficients.size(), field.degree());
      fq out {integer {}, field};
      for (std::size_t i {0}; i < coefficients.size(); ++i) {
        out.coefficients_[i] = detail::gf_reduce(coefficients[i], field.arithmetic().value);
      }
      return out;
    }

    //! \brief `a`, the class of the variable (`a = 0 − f(0)` when `k` is 1). \param[in] field The field.
    //! \return It.
    [[nodiscard]] static constexpr fq generator(const fq_field& field)
    {
      fq out {integer {}, field};
      if (field.degree() == 1) {
        out.coefficients_[0] = detail::gf_sub(0, field.modulus()[0], field.arithmetic().value);
      }
      else {
        out.coefficients_[1] = 1;
      }
      return out;
    }

    //! \brief The field. \return It.
    [[nodiscard]] constexpr const fq_field& field() const noexcept
    {
      return field_;
    }

    //! \brief The coefficients, low first, each in `[0, p)`. \return Them, `k` of them.
    [[nodiscard]] constexpr std::span<const limb> coefficients() const noexcept
    {
      return detail::fq_digits(coefficients_);
    }

    //! \brief Whether the element is zero. \return Whether it is.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return std::ranges::all_of(coefficients(), [](limb c) { return c == 0; });
    }

    /*!
     * \brief The element in text: a polynomial in `a`, from the top (`2*a^2 + a + 3`); `0` for zero.
     * \param[in] base The base, in `[2, 36]`.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      return detail::ext_text(coefficients(), base);
    }

    //! \brief The element itself. \return A copy.
    [[nodiscard]] constexpr fq operator+() const
    {
      return *this;
    }

    //! \brief The negation. \return `−x`.
    [[nodiscard]] constexpr fq operator-() const
    {
      fq out {integer {}, field_};
      detail::ext_sub(out.coefficients_, coefficients(), field_.arithmetic());
      return out;
    }

    //! \brief `x += y`. \param[in] other `y`, of the same field. \return `x`.
    //! \throws std::domain_error when the fields differ.
    constexpr fq& operator+=(const fq& other)
    {
      same_field(other);
      restore();
      detail::ext_add(coefficients_, other.coefficients(), field_.arithmetic());
      return *this;
    }

    //! \brief `x −= y`. \param[in] other `y`, of the same field. \return `x`.
    //! \throws std::domain_error when the fields differ.
    constexpr fq& operator-=(const fq& other)
    {
      same_field(other);
      restore();
      detail::ext_sub(coefficients_, other.coefficients(), field_.arithmetic());
      return *this;
    }

    //! \brief `x ·= y`. \param[in] other `y`, of the same field. \return `x`.
    //! \throws std::domain_error when the fields differ.
    constexpr fq& operator*=(const fq& other)
    {
      same_field(other);
      restore();
      std::vector<limb> scratch((2 * field_.degree()) - 1, 0);
      detail::ext_mul(coefficients_, other.coefficients(), field_.modulus(), scratch, field_.arithmetic());
      return *this;
    }

    /*!
     * \brief `x /= y`, `x` times the inverse of `y`.
     * \param[in] other `y`, nonzero, of the same field.
     * \return `x`.
     * \throws algebraical::division_by_zero when `y` is zero.
     * \throws std::domain_error when the fields differ.
     */
    constexpr fq& operator/=(const fq& other)
    {
      return *this *= inverse(other);
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`. \throws std::domain_error when the fields differ.
    [[nodiscard]] friend constexpr fq operator+(fq        a,
                                                const fq& b)
    {
      a += b;
      return a;
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a − b`.
    //! \throws std::domain_error when the fields differ.
    [[nodiscard]] friend constexpr fq operator-(fq        a,
                                                const fq& b)
    {
      a -= b;
      return a;
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    //! \throws std::domain_error when the fields differ.
    [[nodiscard]] friend constexpr fq operator*(fq        a,
                                                const fq& b)
    {
      a *= b;
      return a;
    }

    //! \brief The quotient. \param[in] a,b The operands, `b` nonzero. \return `a / b`.
    //! \throws algebraical::division_by_zero when `b` is zero. \throws std::domain_error when the fields differ.
    [[nodiscard]] friend constexpr fq operator/(fq        a,
                                                const fq& b)
    {
      a /= b;
      return a;
    }

    //! \brief Equality: the same field and coefficients. \param[in] a,b The operands. \return Whether `a == b`.
    [[nodiscard]] friend constexpr bool operator==(const fq& a,
                                                   const fq& b) noexcept
    {
      return a.field_ == b.field_ && std::ranges::equal(detail::fq_digits(a.coefficients_), detail::fq_digits(b.coefficients_));
    }

    /*!
     * \brief The inverse, by the extended Euclidean algorithm over `GF(p)`.
     * \param[in] x The element, nonzero.
     * \return `x⁻¹`.
     * \throws algebraical::division_by_zero when `x` is zero.
     */
    [[nodiscard]] friend constexpr fq inverse(const fq& x)
    {
      fq out {x};
      out.coefficients_ = detail::ext_inverse(x.coefficients(), x.field_.modulus(), x.field_.arithmetic());
      return out;
    }

    /*!
     * \brief `x^e`; a negative exponent powers the inverse.
     * \param[in] x The base; nonzero when `e` is negative.
     * \param[in] e The exponent; `x^0` is 1.
     * \return The power.
     * \throws algebraical::division_by_zero when `e` is negative and `x` is zero.
     */
    [[nodiscard]] friend constexpr fq pow(const fq&      x,
                                          const integer& e)
    {
      fq out {x};
      out.restore();
      detail::ext_power(out.coefficients_, e, x.field_.modulus(), x.field_.arithmetic());
      return out;
    }

    //! \brief The Frobenius map, `x^p`, the field's automorphism over `GF(p)`. \param[in] x The element.
    //! \return `x^p`.
    [[nodiscard]] friend constexpr fq frobenius(const fq& x)
    {
      return pow(x, x.field_.characteristic());
    }

    //! \brief The trace into `GF(p)`, `x + x^p + … + x^(p^(k − 1))`. \param[in] x The element. \return The trace.
    [[nodiscard]] friend constexpr zmod trace(const fq& x)
    {
      return zmod {integer {detail::ext_trace_or_norm(x.coefficients(), x.field_.modulus(), x.field_.arithmetic(), false)},
                   x.field_.characteristic()};
    }

    //! \brief The norm into `GF(p)`, `x · x^p ⋯ x^(p^(k − 1))`. \param[in] x The element. \return The norm.
    [[nodiscard]] friend constexpr zmod norm(const fq& x)
    {
      return zmod {integer {detail::ext_trace_or_norm(x.coefficients(), x.field_.modulus(), x.field_.arithmetic(), true)},
                   x.field_.characteristic()};
    }

  private:

    //! \brief Gives a moved-from element its one coefficient back, zero, before it is written.
    constexpr void restore()
    {
      if (coefficients_.empty()) {
        coefficients_.assign(1, 0);
      }
    }

    //! \brief Throws unless `other` is of this field. \param[in] other The other operand.
    //! \throws std::domain_error when the fields differ.
    constexpr void same_field(const fq& other) const
    {
      if (field_ != other.field_) {
        throw std::domain_error {"fq: elements of two fields"};
      }
    }

    fq_field          field_;                               //!< The field.
    std::vector<limb> coefficients_ {std::vector<limb>(1)}; //!< The coefficients, low first, each in `[0, p)`; none when moved from.
  };

  //! \brief A finite field chosen at run time, its context the field.
  template <>
  struct ring_traits<fq>
  {
    using context_type = fq_field;         //!< The field.

    static constexpr bool is_field {true}; //!< The modulus is irreducible.

    //! \brief The field of an element, without a copy. \param[in] x The element. \return Its field.
    [[nodiscard]] static constexpr const context_type& context(const fq& x) noexcept
    {
      return x.field();
    }

    //! \brief The image of an integer. \param[in] value The integer. \param[in] field The field.
    //! \return Its image in `GF(p)`.
    [[nodiscard]] static constexpr fq from_integer(const integer&      value,
                                                   const context_type& field)
    {
      return fq {value, field};
    }
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_FQ_HPP
