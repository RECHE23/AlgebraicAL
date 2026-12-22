/*!
 * \file algebraical/field/gf.hpp
 * \brief \ref algebraical::gf "gf<P>", the prime field `GF(P)` for a prime `P` below 2^64 fixed at compile time: a
 *        residue held in one word, its arithmetic by Möller and Granlund's division of the double-word product by the
 *        reciprocal of the normalised `P`, computed once for the type.
 *
 *        Where \ref algebraical::zmod carries its modulus, an arbitrary-precision integer, in every residue, a `gf<P>`
 *        is one word and its ring has an empty context: a polynomial or a matrix over it stores no modulus, copies
 *        none, compares none, and every product is a few word instructions. `P` is checked prime during compilation
 *        (Miller–Rabin on Sinclair's bases, exact below 2^64), so division by every nonzero element is defined.
 */
#ifndef ALGEBRAICAL_FIELD_GF_HPP
#define ALGEBRAICAL_FIELD_GF_HPP

#include <cstdint>
#include <stdexcept>
#include <string>

#include "../core/error.hpp"
#include "../core/limb.hpp"
#include "../integer/functions.hpp"
#include "../integer/natural.hpp"
#include "../integer/value.hpp"
#include "../ntheory/primes.hpp"
#include "../rational/value.hpp"
#include "ring.hpp"

namespace algebraical {

  namespace detail {

    //! \brief A built-in integer reduced modulo `p`. \param[in] negative Whether it is negative.
    //! \param[in] bits Its two's complement on 64 bits. \param[in] p The modulus. \return It, in `[0, p)`.
    [[nodiscard]] constexpr limb gf_reduce_word(bool negative,
                                                limb bits,
                                                limb p) noexcept
    {
      const limb absolute {negative ? limb {0} - bits : bits};
      const limb r        {absolute % p};
      return negative && r != 0 ? p - r : r;
    }

    //! \brief An integer reduced modulo `p`. \param[in] x The integer. \param[in] p The modulus.
    //! \return It, in `[0, p)`.
    [[nodiscard]] constexpr limb gf_reduce(const integer& x,
                                           limb           p) noexcept
    {
      const limb r {x.is_zero() ? limb {0} : natural::mod_1(x.limbs(), p)};
      return x.is_negative() && r != 0 ? p - r : r;
    }

    //! \brief `a − b mod p`. \param[in] a,b The operands, in `[0, p)`. \param[in] p The modulus. \return It.
    [[nodiscard]] constexpr limb gf_sub(limb a,
                                        limb b,
                                        limb p) noexcept
    {
      return a >= b ? a - b : a + (p - b);
    }

    //! \brief `a⁻¹ mod p`, `a^(p − 2)`. \param[in] m The prime `p`, ready for products. \param[in] a The element.
    //! \return The inverse. \throws algebraical::division_by_zero when `a` is zero.
    [[nodiscard]] constexpr limb gf_inverse(const ntheory::detail::modulus64& m,
                                            limb                              a)
    {
      if (a == 0) {
        throw division_by_zero {"gf: division by zero"};
      }
      return m.pow(a, m.value - 2);
    }

    /*!
     * \brief `a^e mod p`, the exponent reduced modulo `p − 1`; a negative exponent powers the inverse.
     * \param[in] m The prime `p`, ready for products.
     * \param[in] a The base, in `[0, p)`; nonzero when `e` is negative.
     * \param[in] e The exponent.
     * \return The power; `a^0` is 1.
     * \throws algebraical::division_by_zero when `e` is negative and `a` is zero.
     */
    [[nodiscard]] constexpr limb gf_pow(const ntheory::detail::modulus64& m,
                                        limb                              a,
                                        const integer&                    e)
    {
      const limb base {e.is_negative() ? gf_inverse(m, a) : a};
      if (base == 0) {
        return e.is_zero() ? 1 : 0;
      }
      const integer reduced {abs(e) % integer {m.value - 1}};
      return m.pow(base, reduced.is_zero() ? 0 : reduced.limbs()[0]);
    }
  } // namespace detail

  /*!
   * \brief An element of the prime field `GF(P)`, held as its representative in `[0, P)` on one word.
   *
   *        The arithmetic is that of \ref algebraical::zmod modulo `P`, without its modulus: `+`, `−`, `·` and `/`
   *        (division by zero throws `algebraical::division_by_zero`, a `std::domain_error`), `inverse`, `pow` and the text `value (mod P)`.
   * \tparam P The characteristic, a prime below 2^64.
   */
  template <std::uint64_t P>
  class gf
  {
    static_assert(P >= 2 && ntheory::is_prime(integer {P}), "gf<P>: P must be a prime");

  public:

    //! \brief Zero.
    constexpr gf() noexcept = default;

    //! \brief The residue of a built-in integer. \param[in] value The value, any integer.
    template <builtin_integer T>
    constexpr explicit gf(T value) noexcept
      : value_ {detail::gf_reduce_word(value < T {0}, static_cast<limb>(value), P)}
    {}

    //! \brief The residue of an integer. \param[in] value The value, any integer.
    constexpr explicit gf(const integer& value) noexcept
      : value_ {detail::gf_reduce(value, P)}
    {}

    /*!
     * \brief The residue of a rational, its numerator times the inverse of its denominator.
     * \param[in] value The rational, its denominator not a multiple of `P`.
     * \throws std::domain_error when `P` divides the denominator.
     */
    constexpr explicit gf(const rational& value)
      : value_ {detail::gf_reduce(value.numerator(), P)}
    {
      *this /= gf {value.denominator()};
    }

    //! \brief The characteristic. \return `P`, as an integer.
    [[nodiscard]] static constexpr integer modulus()
    {
      return integer {P};
    }

    //! \brief The value. \return It, in `[0, P)`.
    [[nodiscard]] constexpr integer value() const
    {
      return integer {value_};
    }

    //! \brief The value as a word. \return It, in `[0, P)`.
    [[nodiscard]] constexpr std::uint64_t word() const noexcept
    {
      return value_;
    }

    //! \brief Whether the element is zero. \return Whether it is.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return value_ == 0;
    }

    /*!
     * \brief The element in text, `value (mod P)`.
     * \param[in] base The base, in `[2, 36]`.
     * \return The text.
     * \throws std::invalid_argument when the base is outside [2, 36].
     */
    [[nodiscard]] constexpr std::string to_string(unsigned base = 10) const
    {
      return value().to_string(base) + " (mod " + modulus().to_string(base) + ")";
    }

    //! \brief The element itself. \return A copy.
    [[nodiscard]] constexpr gf operator+() const noexcept
    {
      return *this;
    }

    //! \brief The negation. \return `−x`.
    [[nodiscard]] constexpr gf operator-() const noexcept
    {
      return from_word(detail::gf_sub(0, value_, P));
    }

    //! \brief `x += y`. \param[in] other `y`. \return `x`.
    constexpr gf& operator+=(const gf& other) noexcept
    {
      value_ = arithmetic_.add(value_, other.value_);
      return *this;
    }

    //! \brief `x −= y`. \param[in] other `y`. \return `x`.
    constexpr gf& operator-=(const gf& other) noexcept
    {
      value_ = detail::gf_sub(value_, other.value_, P);
      return *this;
    }

    //! \brief `x ·= y`. \param[in] other `y`. \return `x`.
    constexpr gf& operator*=(const gf& other) noexcept
    {
      value_ = arithmetic_.mul(value_, other.value_);
      return *this;
    }

    /*!
     * \brief `x /= y`, `x` times the inverse of `y`.
     * \param[in] other `y`, nonzero.
     * \return `x`.
     * \throws algebraical::division_by_zero when `y` is zero.
     */
    constexpr gf& operator/=(const gf& other)
    {
      return *this *= inverse(other);
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr gf operator+(gf        a,
                                                const gf& b) noexcept
    {
      a += b;
      return a;
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a − b`.
    [[nodiscard]] friend constexpr gf operator-(gf        a,
                                                const gf& b) noexcept
    {
      a -= b;
      return a;
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr gf operator*(gf        a,
                                                const gf& b) noexcept
    {
      a *= b;
      return a;
    }

    //! \brief The quotient. \param[in] a,b The operands, `b` nonzero. \return `a / b`.
    //! \throws algebraical::division_by_zero when `b` is zero.
    [[nodiscard]] friend constexpr gf operator/(gf        a,
                                                const gf& b)
    {
      a /= b;
      return a;
    }

    //! \brief Equality. \param[in] a,b The operands. \return Whether `a == b`.
    [[nodiscard]] friend constexpr bool operator==(const gf& a,
                                                   const gf& b) noexcept = default;

    /*!
     * \brief The inverse, `x^(P − 2)` by Fermat's little theorem.
     * \param[in] x The element, nonzero.
     * \return `x⁻¹`.
     * \throws algebraical::division_by_zero when `x` is zero.
     */
    [[nodiscard]] friend constexpr gf inverse(const gf& x)
    {
      return from_word(detail::gf_inverse(arithmetic_, x.value_));
    }

    /*!
     * \brief `x^e`; a negative exponent powers the inverse. The exponent is reduced modulo `P − 1` (Fermat's).
     * \param[in] x The base; nonzero when `e` is negative.
     * \param[in] e The exponent; `x^0` is 1.
     * \return The power.
     * \throws algebraical::division_by_zero when `e` is negative and `x` is zero.
     */
    [[nodiscard]] friend constexpr gf pow(const gf&      x,
                                          const integer& e)
    {
      return from_word(detail::gf_pow(arithmetic_, x.value_, e));
    }

  private:

    //! \brief The modulus made ready for products: normalised, with its reciprocal.
    static constexpr ntheory::detail::modulus64 arithmetic_ {P};

    //! \brief The element of a representative already in `[0, P)`. \param[in] value It. \return The element.
    [[nodiscard]] static constexpr gf from_word(limb value) noexcept
    {
      gf out {};
      out.value_ = value;
      return out;
    }

    limb value_ {0}; //!< The representative, in `[0, P)`.
  };

  //! \brief The field `GF(P)`: one field, its context empty, since `P` is the type's.
  //! \tparam P The characteristic.
  template <std::uint64_t P>
  struct ring_traits<gf<P>>
  {
    using context_type = no_context;       //!< `P` is in the type.

    static constexpr bool is_field {true}; //!< `P` is prime.

    //! \brief The context of an element. \return The empty context.
    [[nodiscard]] static constexpr context_type context(const gf<P>& /* x */) noexcept
    {
      return {};
    }

    //! \brief The residue of an integer. \param[in] value The integer. \return `value mod P`.
    [[nodiscard]] static constexpr gf<P> from_integer(const integer& value,
                                                      const context_type& /* context */) noexcept
    {
      return gf<P> {value};
    }

    //! \brief The characteristic. \return `P`.
    [[nodiscard]] static constexpr integer modulus(const context_type& /* context */)
    {
      return integer {P};
    }
  };
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_GF_HPP
