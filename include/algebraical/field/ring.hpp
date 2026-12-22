/*!
 * \file algebraical/field/ring.hpp
 * \brief The rings the upper layers are written against: \ref algebraical::ring_traits says of a coefficient type
 *        what its elements share (nothing for the integers and the rationals, the modulus for a residue) and how an
 *        integer maps into it; the concepts \ref algebraical::ring and \ref algebraical::field name the types that
 *        have them.
 *
 *        A polynomial or a matrix over residues must make its zero and its one before it holds a single coefficient,
 *        so it keeps the ring's context beside its coefficients; over the integers that context is empty.
 */
#ifndef ALGEBRAICAL_FIELD_RING_HPP
#define ALGEBRAICAL_FIELD_RING_HPP

#include <concepts>
#include <string>

#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "zmod.hpp"

namespace algebraical {

  /*!
   * \brief What the upper layers need to know of a ring beyond its operators: specialised for \ref integer,
   *        \ref rational, \ref zmod and `gf<P>`.
   *
   *        A specialisation gives `context_type`, what its elements share and an algorithm needs to make new ones;
   *        `context(x)`, an element's; `from_integer(v, c)`, the image of an integer in the ring of context `c`; and
   *        `is_field`, whether the ring divides by every nonzero element.
   * \tparam R The ring's element type.
   */
  template <class R>
  struct ring_traits;

  //! \brief The context of a ring that is one ring only, as the integers are: it holds nothing.
  struct no_context
  {
    //! \brief Equality: there is one context. \return true.
    [[nodiscard]] constexpr bool operator==(const no_context& /* other */) const noexcept = default;
  };

  //! \brief The ring of the integers: one ring, not a field.
  template <>
  struct ring_traits<integer>
  {
    using context_type = no_context;        //!< The integers are one ring.

    static constexpr bool is_field {false}; //!< Division is not closed.

    //! \brief The context of an integer. \return The empty context.
    [[nodiscard]] static constexpr context_type context(const integer& /* x */) noexcept
    {
      return {};
    }

    //! \brief An integer as itself. \param[in] value The integer. \return `value`.
    [[nodiscard]] static constexpr integer from_integer(const integer& value,
                                                        const context_type& /* context */)
    {
      return value;
    }
  };

  //! \brief The field of the rationals: one field.
  template <>
  struct ring_traits<rational>
  {
    using context_type = no_context;       //!< The rationals are one field.

    static constexpr bool is_field {true}; //!< Every nonzero rational is a unit.

    //! \brief The context of a rational. \return The empty context.
    [[nodiscard]] static constexpr context_type context(const rational& /* x */) noexcept
    {
      return {};
    }

    //! \brief An integer as a rational. \param[in] value The integer. \return `value / 1`.
    [[nodiscard]] static constexpr rational from_integer(const integer& value,
                                                         const context_type& /* context */)
    {
      return rational {value};
    }
  };

  /*!
   * \brief The ring `Z/nZ`, its context the modulus `n`. It is taken as a field: an algorithm that divides throws
   *        `std::domain_error` from \ref zmod when it meets a divisor that is not a unit, so a composite modulus
   *        serves until it meets a zero divisor.
   */
  template <>
  struct ring_traits<zmod>
  {
    using context_type = integer;          //!< The modulus.

    static constexpr bool is_field {true}; //!< Division by a unit; a non-unit throws.

    //! \brief The modulus of a residue, without a copy. \param[in] x The residue. \return Its modulus.
    [[nodiscard]] static constexpr const context_type& context(const zmod& x) noexcept
    {
      return x.modulus();
    }

    //! \brief The residue of an integer. \param[in] value The integer. \param[in] modulus The modulus, positive.
    //! \return `value mod modulus`. \throws std::domain_error when the modulus is not positive.
    [[nodiscard]] static constexpr zmod from_integer(const integer&      value,
                                                     const context_type& modulus)
    {
      return zmod {value, modulus};
    }

    //! \brief The modulus of a context. \param[in] context The context. \return The modulus, the context itself.
    [[nodiscard]] static constexpr integer modulus(const context_type& context)
    {
      return context;
    }
  };

  /*!
   * \brief A commutative ring with one, as the upper layers use it: a regular type with the ring operators and their
   *        compound forms, a test for zero, a text form and \ref algebraical::ring_traits.
   * \tparam R The element type.
   */
  template <class R>
  concept ring = std::regular<R> && std::regular<typename ring_traits<R>::context_type> &&
                 requires (const R& a,
                           const R& b,
                           const integer& value,
                           const typename ring_traits<R>::context_type& context)
  {
    { ring_traits<R>::context(a) } -> std::convertible_to<typename ring_traits<R>::context_type>;
    { ring_traits<R>::from_integer(value, context) } -> std::same_as<R>;
    { a + b } -> std::same_as<R>;
    { a - b } -> std::same_as<R>;
    { a * b } -> std::same_as<R>;
    { -a } -> std::same_as<R>;
    { a.is_zero() } -> std::same_as<bool>;
    { a.to_string() } -> std::convertible_to<std::string>;
  } && requires (R & a,
                 const R& b)
  {
    { a += b } -> std::same_as<R&>;
    { a -= b } -> std::same_as<R&>;
    { a *= b } -> std::same_as<R&>;
  };

  /*!
   * \brief A ring whose \ref algebraical::ring_traits say it divides by its nonzero elements (by its units, for
   *        `Z/nZ`).
   * \tparam R The element type.
   */
  template <class R>
  concept field = ring<R> && ring_traits<R>::is_field && requires (const R& a,
                                                                   const R& b)
  {
    { a / b } -> std::same_as<R>;
  };

  /*!
   * \brief A ring of residues modulo an integer (\ref algebraical::zmod, \ref algebraical::gf): each element has a
   *        representative, `value()`, and the context gives the modulus; polynomials and matrices write their
   *        elements by their representatives and the modulus once.
   * \tparam R The element type.
   */
  template <class R>
  concept residue_ring = ring<R> && requires (const R& x,
                                              const typename ring_traits<R>::context_type& context)
  {
    { x.value() } -> std::convertible_to<integer>;
    { ring_traits<R>::modulus(context) } -> std::convertible_to<integer>;
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_RING_HPP
