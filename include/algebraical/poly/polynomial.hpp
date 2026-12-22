/*!
 * \file algebraical/poly/polynomial.hpp
 * \brief \ref algebraical::polynomial, a dense univariate polynomial over a \ref algebraical::ring (the integers, the
 *        rationals, the residues modulo `n`): its construction, its coefficients, evaluation, the ring operators and
 *        Kronecker's substitution, which multiplies two polynomials as two integers.
 *
 *        Its one key idea: the polynomial keeps its coefficients from the constant up, the last nonzero, and the
 *        ring's context (the modulus, for residues) beside them, so even the zero polynomial knows its ring.
 */
#ifndef ALGEBRAICAL_POLY_POLYNOMIAL_HPP
#define ALGEBRAICAL_POLY_POLYNOMIAL_HPP

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/size.hpp"
#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/natural.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"

namespace algebraical {

  namespace detail {

    /*!
     * \brief The shortest factor, in coefficients, from which \ref polynomial multiplies over the residues by
     *        Kronecker's substitution instead of the schoolbook product (each of whose products is reduced); over the
     *        integers, this plus the limb count of the largest coefficient.
     */
    inline constexpr std::size_t kronecker_threshold {4};

    //! \brief The coefficient count from which Kronecker's substitution beats the schoolbook product over residues
    //!        held in one word (`gf<P>`), whose products are a few word instructions.
    inline constexpr std::size_t kronecker_word_threshold {112};

    //! \brief The threshold of Kronecker's substitution over residues of a context: the word threshold when the
    //!        context is empty (`gf<P>`). \tparam C The context type.
    template <class C>
    inline constexpr std::size_t residue_kronecker_threshold {std::is_empty_v<C> ? kronecker_word_threshold
                                                                                 : kronecker_threshold};

    //! \brief ORs a magnitude into a limb array at a bit offset. \param[in,out] out The array, wide enough.
    //! \param[in] offset The bit offset. \param[in] digits The magnitude's limbs, least significant first.
    constexpr void kronecker_deposit(std::vector<limb>&   out,
                                     std::size_t          offset,
                                     natural::const_limbs digits) noexcept
    {
      const std::size_t word  {offset / limb_bits};
      const auto        shift {static_cast<unsigned>(offset % limb_bits)};
      for (std::size_t j {0}; j < digits.size(); ++j) {
        out[word + j] |= digits[j] << shift;
        if (shift != 0U) {
          out[word + j + 1] |= digits[j] >> (limb_bits - shift);
        }
      }
    }

    /*!
     * \brief Reads a field of bits out of a magnitude, bits past its end read as zero.
     * \param[out] field  The field's limbs, `⌈width / 64⌉` of them.
     * \param[in]  number The magnitude.
     * \param[in]  offset The field's first bit.
     * \param[in]  width  Its bit count, positive.
     */
    constexpr void kronecker_extract(std::vector<limb>&   field,
                                     natural::const_limbs number,
                                     std::size_t          offset,
                                     std::size_t          width) noexcept
    {
      const std::size_t word  {offset / limb_bits};
      const auto        shift {static_cast<unsigned>(offset % limb_bits)};
      for (std::size_t j {0}; j < field.size(); ++j) {
        const std::size_t at    {word + j};
        limb              value {0};
        if (at < number.size()) {
          value = number[at] >> shift;
          if (shift != 0U && at + 1 < number.size()) {
            value |= number[at + 1] << (limb_bits - shift);
          }
        }
        field[j] = value;
      }
      const std::size_t top {width % limb_bits};
      if (top != 0) {
        field.back() &= (limb {1} << top) - 1;
      }
    }

    /*!
     * \brief `Σ values[i] · 2^(i · width)`, the values' magnitudes placed at their offsets, the negative ones
     *        subtracted.
     * \param[in] values The values, each of magnitude below `2^width`.
     * \param[in] width  The bit width of a place.
     * \return The packed integer.
     */
    [[nodiscard]] constexpr integer kronecker_pack(std::span<const integer> values,
                                                   std::size_t              width)
    {
      const std::size_t words {(detail::checked_product(values.size(), width) / limb_bits) + 2};
      std::vector<limb> plus(words, 0);
      std::vector<limb> minus(words, 0);
      for (std::size_t i {0}; i < values.size(); ++i) {
        if (values[i].is_negative()) {
          kronecker_deposit(minus, i * width, values[i].limbs());
        }
        else {
          kronecker_deposit(plus, i * width, values[i].limbs());
        }
      }
      return integer::from_limbs(plus) - integer::from_limbs(minus);
    }

    /*!
     * \brief The balanced digits of a packed integer: `count` values `c[i]`, each with `|c[i]| < 2^(width − 1)`,
     *        with `Σ c[i] · 2^(i · width)` the integer.
     * \param[in] packed The integer.
     * \param[in] count  The digit count.
     * \param[in] width  The bit width of a place.
     * \return The digits, the lowest first.
     */
    [[nodiscard]] constexpr std::vector<integer> kronecker_unpack(const integer& packed,
                                                                  std::size_t    count,
                                                                  std::size_t    width)
    {
      const integer        half {integer {1} << (width - 1)};
      const integer        full {integer {1} << width};
      std::vector<limb>    field((width + limb_bits - 1) / limb_bits, 0);
      std::vector<integer> out;
      static_cast<void>(checked_product(count, width)); // every bit index below fits a size
      out.reserve(count);
      bool carry {false};
      for (std::size_t i {0}; i < count; ++i) {
        kronecker_extract(field, packed.limbs(), i * width, width);
        integer digit {integer::from_limbs(field)};
        if (carry) {
          ++digit;
        }
        carry = digit >= half;
        if (carry) {
          digit -= full;
        }
        if (packed.is_negative()) {
          digit = -digit;
        }
        out.push_back(std::move(digit));
      }
      return out;
    }

    /*!
     * \brief Appends one nonzero term of a polynomial to its text: its sign (as ` + ` or ` - ` after the first), its
     *        coefficient (left out when it is 1 or −1 and the power is not 0) and its power.
     * \param[in,out] out      The text.
     * \param[in]     text     The coefficient in text, nonzero.
     * \param[in]     power    The power.
     * \param[in]     variable The variable's name.
     */
    constexpr void append_term(std::string&     out,
                               std::string      text,
                               std::size_t      power,
                               std::string_view variable)
    {
      const bool negative {text.front() == '-'};
      if (negative) {
        text.erase(0, 1);
      }
      if (text.find(' ') != std::string::npos) { // a coefficient that is itself a sum, of an extension field
        text.insert(text.begin(), '(');
        text.push_back(')');
      }
      if (out.empty()) {
        out = negative ? "-" : "";
      }
      else {
        out += negative ? " - " : " + ";
      }
      if (power == 0) {
        out += text;
        return;
      }
      if (text != "1") {
        out += text + "*";
      }
      out += variable;
      if (power > 1) {
        out += "^" + integer {power}.to_string();
      }
    }

    /*!
     * \brief The product of two integer polynomials by Kronecker's substitution: each is evaluated at `2^w`, wide
     *        enough that no coefficient of the product reaches `2^(w − 1)`, the two integers are multiplied (by the
     *        integer layer's Toom–Cook and FFT), and the product's balanced digits are its coefficients.
     * \param[in] a,b The coefficients, the constant first, neither empty nor with a zero last coefficient.
     * \return The product's `a.size() + b.size() − 1` coefficients.
     */
    [[nodiscard]] constexpr std::vector<integer> kronecker_multiply(std::span<const integer> a,
                                                                    std::span<const integer> b)
    {
      std::size_t a_bits {0};
      for (const integer& c : a) {
        a_bits = std::max(a_bits, c.bit_length());
      }
      std::size_t b_bits {0};
      for (const integer& c : b) {
        b_bits = std::max(b_bits, c.bit_length());
      }
      const auto        shortest {static_cast<std::size_t>(std::bit_width(std::min(a.size(), b.size())))};
      const std::size_t width    {a_bits + b_bits + shortest + 1};
      return kronecker_unpack(kronecker_pack(a, width) * kronecker_pack(b, width), a.size() + b.size() - 1, width);
    }
  } // namespace detail

  /*!
   * \brief A dense polynomial in one variable over a ring: the integers, the rationals, the residues modulo `n`.
   *
   *        Its coefficients run from the constant up, the last one nonzero; the zero polynomial has none and degree
   *        −1. The polynomial keeps its ring's context (the modulus of its residues): every operation on two
   *        polynomials, or on a polynomial and a coefficient, of two contexts throws `std::domain_error`.
   * \tparam R The coefficient ring.
   */
  template <ring R>
  class polynomial
  {
  public:

    using coefficient_type = R;                                     //!< The coefficient ring.
    using context_type     = typename ring_traits<R>::context_type; //!< What the coefficients share.

    //! \brief The zero polynomial, over the ring of the default coefficient (modulo 1, for residues).
    constexpr polynomial() = default;

    //! \brief A copy. \param[in] other The polynomial.
    constexpr polynomial(const polynomial& other) = default;

    //! \brief The polynomial of `other`, which is left zero over the default coefficient's ring (modulo 1, for
    //!        residues). \param[in,out] other The polynomial.
    constexpr polynomial(polynomial&& other) noexcept
      : context_ {std::exchange(other.context_, default_context())}
        , coefficients_ {std::move(other.coefficients_)}
    {}

    //! \brief Copy assignment. \param[in] other The polynomial. \return This polynomial.
    constexpr polynomial& operator=(const polynomial& other) = default;

    //! \brief Move assignment; `other` is left zero over the default ring, unless it is this one.
    //! \param[in,out] other The polynomial. \return This polynomial.
    constexpr polynomial& operator=(polynomial&& other) noexcept
    {
      polynomial taken {std::move(other)};
      std::swap(context_, taken.context_);
      std::swap(coefficients_, taken.coefficients_);
      return *this;
    }

    //! \brief Destroys the polynomial.
    constexpr ~polynomial() = default;

    /*!
     * \brief The polynomial of the given coefficients, over their ring.
     * \param[in] coefficients The coefficients, the constant first, of one context; trailing zeros are dropped.
     * \throws std::domain_error when two coefficients have different contexts.
     */
    constexpr polynomial(std::initializer_list<R> coefficients)
      : polynomial {std::vector<R>(coefficients)}
    {}

    /*!
     * \brief The polynomial of the given built-in integer coefficients, over a ring that is one ring (the integers,
     *        the rationals): `polynomial<integer> {1, -2, 3}` is 3x² − 2x + 1. A list of built-in integers has no class
     *        temporaries, which GCC cannot destroy in a constant expression outside a function.
     * \tparam T The built-in integer type.
     * \param[in] coefficients The coefficients, the constant first; trailing zeros are dropped.
     */
    template <builtin_integer T>
    requires std::is_empty_v<context_type>
    constexpr polynomial(std::initializer_list<T> coefficients)
    {
      coefficients_.reserve(coefficients.size());
      for (const T c : coefficients) {
        coefficients_.push_back(ring_traits<R>::from_integer(integer {c}, context_));
      }
      trim();
    }

    /*!
     * \brief The polynomial of the given coefficients, over their ring (the default coefficient's, when there are
     *        none).
     * \param[in] coefficients The coefficients, the constant first, of one context; trailing zeros are dropped.
     * \throws std::domain_error when two coefficients have different contexts.
     */
    constexpr explicit polynomial(std::vector<R> coefficients)
      : context_ {context_of(coefficients)}
        , coefficients_ {std::move(coefficients)}
    {
      check_coefficients();
      trim();
    }

    /*!
     * \brief The polynomial of the given coefficients over the ring of the given context.
     * \param[in] coefficients The coefficients, the constant first, each of the context `context`.
     * \param[in] context      The ring's context.
     * \throws std::domain_error when a coefficient's context is not `context`.
     */
    constexpr polynomial(std::vector<R> coefficients,
                         context_type   context)
      : context_ {std::move(context)}
        , coefficients_ {std::move(coefficients)}
    {
      check_coefficients();
      trim();
    }

    /*!
     * \brief The polynomial whose coefficients are the images of integers in the ring of the given context.
     * \param[in] values  The integers, the constant first.
     * \param[in] context The ring's context (the modulus, for residues).
     * \return The polynomial.
     * \throws std::domain_error when the context is not valid (a modulus that is not positive).
     */
    [[nodiscard]] static constexpr polynomial from_integers(const std::vector<integer>& values,
                                                            const context_type&         context)
    {
      std::vector<R> coefficients;
      coefficients.reserve(values.size());
      for (const integer& value : values) {
        coefficients.push_back(ring_traits<R>::from_integer(value, context));
      }
      return polynomial {std::move(coefficients), context};
    }

    /*!
     * \brief The monomial `c · x^k`.
     * \param[in] coefficient `c`; a zero `c` gives the zero polynomial over its ring.
     * \param[in] degree      `k`.
     * \return The monomial.
     * \throws std::length_error when `k + 1` coefficients cannot be counted.
     */
    [[nodiscard]] static constexpr polynomial monomial(const R&    coefficient,
                                                       std::size_t degree)
    {
      if (coefficient.is_zero()) { // nothing to allocate for the zeros that would all be trimmed
        return polynomial {std::vector<R> {}, ring_traits<R>::context(coefficient)};
      }
      std::vector<R> coefficients(detail::checked_sum(degree, 1), zero_of(ring_traits<R>::context(coefficient)));
      coefficients.back() = coefficient;
      return polynomial {std::move(coefficients), ring_traits<R>::context(coefficient)};
    }

    //! \brief The degree. \return It, −1 for the zero polynomial.
    [[nodiscard]] constexpr std::int64_t degree() const noexcept
    {
      return static_cast<std::int64_t>(coefficients_.size()) - 1;
    }

    //! \brief Whether the polynomial is zero. \return Whether it is.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return coefficients_.empty();
    }

    //! \brief The coefficients. \return Them, the constant first, the last nonzero (none for zero).
    [[nodiscard]] constexpr const std::vector<R>& coefficients() const noexcept
    {
      return coefficients_;
    }

    //! \brief The coefficient of `x^k`. \param[in] k The power. \return It, zero past the degree.
    [[nodiscard]] constexpr R coefficient(std::size_t k) const
    {
      if (k < coefficients_.size()) {
        return coefficients_[k];
      }
      return zero();
    }

    //! \brief The leading coefficient. \return It, zero for the zero polynomial.
    [[nodiscard]] constexpr R leading() const
    {
      if (coefficients_.empty()) {
        return zero();
      }
      return coefficients_.back();
    }

    //! \brief The ring's context. \return It (the modulus, for residues).
    [[nodiscard]] constexpr const context_type& context() const noexcept
    {
      return context_;
    }

    //! \brief The ring's zero. \return It.
    [[nodiscard]] constexpr R zero() const
    {
      return zero_of(context_);
    }

    //! \brief The ring's one. \return It.
    [[nodiscard]] constexpr R one() const
    {
      return ring_traits<R>::from_integer(integer {1}, context_);
    }

    /*!
     * \brief The value at a point, by Horner's rule.
     * \param[in] x The point, of the polynomial's ring.
     * \return `p(x)`.
     * \throws std::domain_error when `x`'s context is not the polynomial's.
     */
    [[nodiscard]] constexpr R operator()(const R& x) const
    {
      same_ring(x);
      R value {zero()};
      for (std::size_t k {coefficients_.size()}; k > 0; --k) {
        value = (value * x) + coefficients_[k - 1];
      }
      return value;
    }

    /*!
     * \brief The polynomial in text, the highest power first: `3*x^2 - x + 1`, over the residues with
     *        ` (mod n)` after it; `0` for zero.
     * \param[in] variable The variable's name.
     * \return The text.
     */
    [[nodiscard]] constexpr std::string to_string(std::string_view variable = "x") const
    {
      std::string out;
      for (std::size_t k {coefficients_.size()}; k > 0; --k) {
        const std::size_t power {k - 1};
        if (!coefficients_[power].is_zero()) {
          detail::append_term(out, coefficient_text(coefficients_[power]), power, variable);
        }
      }
      if (out.empty()) {
        out = "0";
      }
      if constexpr (residue_ring<R>) {
        out += " (mod " + integer {ring_traits<R>::modulus(context_)}.to_string() + ")";
      }
      return out;
    }

    //! \brief The polynomial itself. \return A copy.
    [[nodiscard]] constexpr polynomial operator+() const
    {
      return *this;
    }

    //! \brief The opposite. \return `−p`.
    [[nodiscard]] constexpr polynomial operator-() const
    {
      polynomial result {*this};
      for (R& c : result.coefficients_) {
        c = -c;
      }
      return result;
    }

    //! \brief `p += q`. \param[in] other `q`. \return `p`. \throws std::domain_error when the rings differ.
    constexpr polynomial& operator+=(const polynomial& other)
    {
      same_ring(other);
      if (coefficients_.size() < other.coefficients_.size()) {
        coefficients_.resize(other.coefficients_.size(), zero());
      }
      for (std::size_t k {0}; k < other.coefficients_.size(); ++k) {
        coefficients_[k] += other.coefficients_[k];
      }
      trim();
      return *this;
    }

    //! \brief `p −= q`. \param[in] other `q`. \return `p`. \throws std::domain_error when the rings differ.
    constexpr polynomial& operator-=(const polynomial& other)
    {
      same_ring(other);
      if (coefficients_.size() < other.coefficients_.size()) {
        coefficients_.resize(other.coefficients_.size(), zero());
      }
      for (std::size_t k {0}; k < other.coefficients_.size(); ++k) {
        coefficients_[k] -= other.coefficients_[k];
      }
      trim();
      return *this;
    }

    //! \brief `p *= q`. \param[in] other `q`. \return `p`. \throws std::domain_error when the rings differ.
    constexpr polynomial& operator*=(const polynomial& other)
    {
      *this = *this * other;
      return *this;
    }

    //! \brief `p *= c`. \param[in] scalar `c`. \return `p`. \throws std::domain_error when the rings differ.
    constexpr polynomial& operator*=(const R& scalar)
    {
      same_ring(scalar);
      // NOLINTNEXTLINE(performance-unnecessary-copy-initialization): `scalar` may be a coefficient of this one
      const R factor {scalar};
      for (R& c : coefficients_) {
        c *= factor;
      }
      trim();
      return *this;
    }

    //! \brief `p + q`. \param[in] a,b The addends, over one ring. \return The sum. \throws std::domain_error if not.
    [[nodiscard]] friend constexpr polynomial operator+(polynomial        a,
                                                        const polynomial& b)
    {
      a += b;
      return a;
    }

    //! \brief `p − q`. \param[in] a,b The operands, over one ring. \return The difference.
    //! \throws std::domain_error when the rings differ.
    [[nodiscard]] friend constexpr polynomial operator-(polynomial        a,
                                                        const polynomial& b)
    {
      a -= b;
      return a;
    }

    /*!
     * \brief `p · q`: the schoolbook product, or Kronecker's substitution over the integers and the residues once
     *        both factors have \ref detail::kronecker_threshold coefficients (\ref detail::kronecker_word_threshold
     *        over `gf<P>`).
     * \param[in] a,b The factors, over one ring.
     * \return The product.
     * \throws std::domain_error when the rings differ.
     */
    [[nodiscard]] friend constexpr polynomial operator*(const polynomial& a,
                                                        const polynomial& b)
    {
      a.same_ring(b);
      if (a.is_zero() || b.is_zero()) {
        return polynomial {std::vector<R> {}, a.context_};
      }
      const std::size_t shorter {std::min(a.coefficients_.size(), b.coefficients_.size())};
      if constexpr (std::same_as<R, integer>) {
        // The schoolbook products of large coefficients are already fast: the crossover grows with their size.
        if (shorter >= detail::kronecker_threshold + std::max(a.limb_count(), b.limb_count())) {
          return kronecker(a, b);
        }
      }
      else if constexpr (residue_ring<R>) {
        if (shorter >= detail::residue_kronecker_threshold<context_type>) {
          return kronecker(a, b);
        }
      }
      std::vector<R> product(a.coefficients_.size() + b.coefficients_.size() - 1, a.zero());
      for (std::size_t i {0}; i < a.coefficients_.size(); ++i) {
        for (std::size_t j {0}; j < b.coefficients_.size(); ++j) {
          product[i + j] += a.coefficients_[i] * b.coefficients_[j];
        }
      }
      return polynomial {std::move(product), a.context_};
    }

    //! \brief `c · p`. \param[in] scalar `c`. \param[in] p The polynomial. \return The product.
    //! \throws std::domain_error when the rings differ.
    [[nodiscard]] friend constexpr polynomial operator*(const R&   scalar,
                                                        polynomial p)
    {
      p *= scalar;
      return p;
    }

    //! \brief `p · c`. \param[in] p The polynomial. \param[in] scalar `c`. \return The product.
    //! \throws std::domain_error when the rings differ.
    [[nodiscard]] friend constexpr polynomial operator*(polynomial p,
                                                        const R&   scalar)
    {
      p *= scalar;
      return p;
    }

    //! \brief Equality: one ring and the same coefficients. \param[in] a,b The polynomials. \return Whether they are
    //!        equal.
    [[nodiscard]] friend constexpr bool operator==(const polynomial& a,
                                                   const polynomial& b) = default;

    /*!
     * \brief Throws unless a coefficient belongs to the polynomial's ring.
     * \param[in] x The coefficient.
     * \throws std::domain_error when its context is not the polynomial's.
     */
    constexpr void same_ring(const R& x) const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(ring_traits<R>::context(x) == context_)) {
          throw std::domain_error {"polynomial: coefficients of different rings"};
        }
      }
    }

    /*!
     * \brief Throws unless two polynomials have one ring.
     * \param[in] other The other polynomial.
     * \throws std::domain_error when their contexts differ.
     */
    constexpr void same_ring(const polynomial& other) const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(other.context_ == context_)) {
          throw std::domain_error {"polynomial: coefficients of different rings"};
        }
      }
    }

  private:

    //! \brief The zero of a ring. \param[in] context Its context. \return Zero.
    [[nodiscard]] static constexpr R zero_of(const context_type& context)
    {
      return ring_traits<R>::from_integer(integer {}, context);
    }

    //! \brief The context of a list of coefficients: its first's, the default coefficient's for none.
    //! \param[in] coefficients The coefficients. \return The context.
    [[nodiscard]] static constexpr context_type context_of(const std::vector<R>& coefficients)
    {
      if (coefficients.empty()) {
        return ring_traits<R>::context(R {});
      }
      return ring_traits<R>::context(coefficients.front());
    }

    //! \brief Checks the context (a positive modulus) and every coefficient's. \throws std::domain_error when the
    //!        context is not valid or a coefficient's differs.
    constexpr void check_coefficients() const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        static_cast<void>(zero_of(context_));
        for (const R& c : coefficients_) {
          same_ring(c);
        }
      }
    }

    //! \brief Drops the zero coefficients at the top.
    constexpr void trim()
    {
      while (!coefficients_.empty() && coefficients_.back().is_zero()) {
        coefficients_.pop_back();
      }
    }

    //! \brief A coefficient in text: its value, the representative in `[0, n)` for a residue.
    //! \param[in] c The coefficient. \return The text.
    [[nodiscard]] static constexpr std::string coefficient_text(const R& c)
    {
      if constexpr (residue_ring<R>) {
        return c.value().to_string();
      }
      else {
        return c.to_string();
      }
    }

    //! \brief The limb count of the largest coefficient, over the integers. \return It.
    [[nodiscard]] constexpr std::size_t limb_count() const noexcept
    {
      std::size_t count {0};
      for (const R& c : coefficients_) {
        count = std::max(count, c.limbs().size());
      }
      return count;
    }

    /*!
     * \brief The product by Kronecker's substitution, on the coefficients as integers (the representatives in
     *        `[0, n)` for residues, reduced afterwards).
     * \param[in] a,b The factors, over one ring, neither zero.
     * \return The product.
     */
    [[nodiscard]] static constexpr polynomial kronecker(const polynomial& a,
                                                        const polynomial& b)
    {
      if constexpr (std::same_as<R, integer>) {
        return polynomial {detail::kronecker_multiply(a.coefficients_, b.coefficients_), a.context_};
      }
      else {
        std::vector<integer> as;
        as.reserve(a.coefficients_.size());
        for (const R& c : a.coefficients_) {
          as.push_back(c.value());
        }
        std::vector<integer> bs;
        bs.reserve(b.coefficients_.size());
        for (const R& c : b.coefficients_) {
          bs.push_back(c.value());
        }
        return from_integers(detail::kronecker_multiply(as, bs), a.context_);
      }
    }

    //! \brief The context of the default coefficient's ring (modulo 1, for residues). \return It.
    [[nodiscard]] static constexpr context_type default_context() noexcept
    {
      return ring_traits<R>::context(R {});
    }

    context_type   context_ {default_context()}; //!< The ring's context.
    std::vector<R> coefficients_;                //!< The constant first, the last nonzero.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_POLYNOMIAL_HPP
