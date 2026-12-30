/*!
 * \file algebraical/poly/multivariate.hpp
 * \brief \ref algebraical::mpolynomial, a sparse polynomial in several variables over a \ref algebraical::ring (the
 *        integers, the rationals, the residues modulo `n`): its construction, its terms, evaluation and substitution,
 *        derivatives, the ring operators and powers, and its view as a polynomial in one variable over the others.
 *
 *        Its one key idea: the terms are kept sorted, the greatest first, in a monomial order the polynomial carries
 *        (lexicographic, graded, or graded reverse lexicographic), their exponents in one flat array; so two
 *        polynomials add by merging, and multiply by Johnson's heap (as Monagan and Pearce use it), which yields the
 *        product's terms in order with one pending product per term of the shorter factor, no product list to sort.
 */
#ifndef ALGEBRAICAL_POLY_MULTIVARIATE_HPP
#define ALGEBRAICAL_POLY_MULTIVARIATE_HPP

#include <algorithm>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "../core/error.hpp"
#include "../core/size.hpp"
#include "../core/stop.hpp"
#include "../field/ring.hpp"
#include "../integer/value.hpp"
#include "polynomial.hpp"

namespace algebraical {

  /*!
   * \brief A monomial order: how the terms of a \ref algebraical::mpolynomial are ranked, the greatest first.
   *
   *        `lex` compares the exponents of the first variable, then of the second, and so on; `grlex` compares the
   *        total degrees first, then as `lex`; `grevlex` compares the total degrees first, then ranks higher the
   *        monomial whose exponent is smaller at the last variable where they differ.
   */
  enum class monomial_order : std::uint8_t
  {
    lex,    //!< Lexicographic.
    grlex,  //!< Graded lexicographic.
    grevlex //!< Graded reverse lexicographic.
  };

  //! \brief A term given to \ref algebraical::mpolynomial::from_terms "mpolynomial::from_terms": its exponents, one per variable, and its coefficient.
  //! \tparam R The coefficient ring.
  template <class R>
  struct monomial_term
  {
    std::vector<std::uint64_t> exponents;   //!< One per variable.
    R                          coefficient; //!< The coefficient.
  };

  namespace detail {

    //! \brief Puts a coefficient's text in parentheses when it is a sum, of an extension field (`(a + 1)` before a
    //!        monomial); one function for every ring. \param[in,out] text The text.
    constexpr void parenthesize_sum(std::string& text)
    {
      if (text.find(' ') != std::string::npos) {
        text.insert(text.begin(), '(');
        text.push_back(')');
      }
    }

    //! \brief The greatest exponent or total degree of a \ref mpolynomial, so that degrees read as `std::int64_t`.
    inline constexpr std::uint64_t max_exponent {static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())};

    //! \brief The sum of exponents, checked. \param[in] a An exponent or degree, at most \ref max_exponent (a sum
    //!        checked already, or a polynomial's). \param[in] b Another, any. \return `a + b`.
    //! \throws std::overflow_error when it passes \ref max_exponent.
    [[nodiscard]] constexpr std::uint64_t exponent_sum(std::uint64_t a,
                                                       std::uint64_t b)
    {
      if (b > max_exponent - a) {
        throw std::overflow_error {"mpolynomial: an exponent or degree past 2^63 - 1"};
      }
      return a + b;
    }

    //! \brief The total degree of a monomial, checked. \param[in] e Its exponents. \return Their sum.
    //! \throws std::overflow_error when it passes \ref max_exponent.
    [[nodiscard]] constexpr std::uint64_t total_degree_of(std::span<const std::uint64_t> e)
    {
      std::uint64_t sum {0};
      for (const std::uint64_t x : e) {
        sum = exponent_sum(sum, x);
      }
      return sum;
    }

    /*!
     * \brief Two monomials compared in an order, their total degrees given.
     * \param[in] order The order. \param[in] x,y The exponents, of one length. \param[in] dx,dy Their total degrees.
     * \return The ordering of `x` against `y`.
     */
    [[nodiscard]] constexpr std::strong_ordering compare_monomials(monomial_order                 order,
                                                                   std::span<const std::uint64_t> x,
                                                                   std::uint64_t                  dx,
                                                                   std::span<const std::uint64_t> y,
                                                                   std::uint64_t                  dy) noexcept
    {
      if (order != monomial_order::lex && dx != dy) {
        return dx <=> dy;
      }
      if (order == monomial_order::grevlex) {
        for (std::size_t v {x.size()}; v > 0; --v) {
          if (x[v - 1] != y[v - 1]) {
            return y[v - 1] <=> x[v - 1];
          }
        }
        return std::strong_ordering::equal;
      }
      for (std::size_t v {0}; v < x.size(); ++v) {
        if (x[v] != y[v]) {
          return x[v] <=> y[v];
        }
      }
      return std::strong_ordering::equal;
    }

    /*!
     * \brief The number of fields of a monomial's packed form in an order: the exponents in `lex`; the total degree
     *        and the exponents in `grlex`; the total degree and the partial sums `x_0 + … + x_k`, `k` from `n − 2`
     *        down, in `grevlex`.
     * \param[in] order The order. \param[in] variables `n`. \return The count.
     */
    [[nodiscard]] constexpr std::size_t field_count(monomial_order order,
                                                    std::size_t    variables) noexcept
    {
      if (order == monomial_order::lex) {
        return variables;
      }
      if (order == monomial_order::grlex) {
        return variables + 1;
      }
      return std::max<std::size_t>(variables, 1);
    }

    /*!
     * \brief A monomial's fields (\ref field_count): linear in the exponents, so a product's are the sums of its
     *        factors', and compared from the first, greater wins, exactly as the order compares the monomials (in
     *        `grevlex`, between equal degrees, the monomial whose last differing exponent is smaller has the larger
     *        partial sum before it).
     * \param[in] order The order. \param[in] e The exponents. \param[in] degree Their sum. \param[out] fields The fields.
     */
    constexpr void monomial_fields(monomial_order                 order,
                                   std::span<const std::uint64_t> e,
                                   std::uint64_t                  degree,
                                   std::span<std::uint64_t>       fields) noexcept
    {
      const std::size_t n {e.size()};
      if (order == monomial_order::lex) {
        std::ranges::copy(e, fields.begin());
        return;
      }
      fields[0] = degree;
      if (order == monomial_order::grlex) {
        std::ranges::copy(e, fields.begin() + 1);
        return;
      }
      std::uint64_t partial {0};
      for (std::size_t k {0}; k + 1 < n; ++k) {
        partial           += e[k];
        fields[n - 1 - k]  = partial;
      }
    }

    /*!
     * \brief The exponents of a monomial from its fields (\ref monomial_fields).
     * \param[in] order The order. \param[in] fields The fields. \param[out] e The exponents.
     */
    constexpr void monomial_exponents(monomial_order                 order,
                                      std::span<const std::uint64_t> fields,
                                      std::span<std::uint64_t>       e) noexcept
    {
      const std::size_t n {e.size()};
      if (order == monomial_order::lex) {
        std::ranges::copy(fields, e.begin());
        return;
      }
      if (order == monomial_order::grlex) {
        std::ranges::copy(fields.subspan(1), e.begin());
        return;
      }
      // x_k is the difference of consecutive partial sums, the last one the total degree.
      std::uint64_t previous {0};
      for (std::size_t k {0}; k < n; ++k) {
        std::uint64_t partial {fields[0]};
        if (k + 1 < n) {
          partial = fields[n - 1 - k];
        }
        e[k]     = partial - previous;
        previous = partial;
      }
    }
  } // namespace detail

  /*!
   * \brief A sparse polynomial in a fixed number of variables over a ring: the integers, the rationals, the residues
   *        modulo `n`.
   *
   *        Its terms are sorted in its monomial order, the greatest first, each with a nonzero coefficient; the zero
   *        polynomial has none. It keeps its ring's context (the modulus of its residues), its number of variables
   *        and its order: every operation on two polynomials of two contexts, two numbers of variables or two orders
   *        throws `std::domain_error`.
   * \tparam R The coefficient ring.
   */
  template <ring R>
  class mpolynomial
  {
  public:

    using coefficient_type = R;                                     //!< The coefficient ring.
    using context_type     = typename ring_traits<R>::context_type; //!< What the coefficients share.

    //! \brief The zero polynomial in no variable, over the default coefficient's ring (modulo 1, for residues).
    constexpr mpolynomial() = default;

    //! \brief A copy. \param[in] other The polynomial.
    constexpr mpolynomial(const mpolynomial& other) = default;

    //! \brief The polynomial of `other`, which is left zero in no variable over the default coefficient's ring.
    //! \param[in,out] other The polynomial.
    constexpr mpolynomial(mpolynomial&& other) noexcept
      : context_ {std::exchange(other.context_, default_context())}
        , variables_ {std::exchange(other.variables_, 0)}
        , order_ {std::exchange(other.order_, monomial_order::lex)}
        , exponents_ {std::move(other.exponents_)}
        , coefficients_ {std::move(other.coefficients_)}
    {
      other.exponents_.clear();
      other.coefficients_.clear();
    }

    //! \brief Copy assignment. \param[in] other The polynomial. \return This polynomial.
    constexpr mpolynomial& operator=(const mpolynomial& other) = default;

    //! \brief Move assignment; `other` is left zero in no variable, unless it is this one.
    //! \param[in,out] other The polynomial. \return This polynomial.
    constexpr mpolynomial& operator=(mpolynomial&& other) noexcept
    {
      mpolynomial taken {std::move(other)};
      swap(taken);
      return *this;
    }

    //! \brief Destroys the polynomial.
    constexpr ~mpolynomial() = default;

    /*!
     * \brief The zero polynomial in `variables` variables.
     * \param[in] variables The number of variables. \param[in] context The ring's context.
     * \param[in] order The monomial order.
     * \throws std::domain_error when the context is not valid (a modulus that is not positive).
     */
    constexpr explicit mpolynomial(std::size_t    variables,
                                   context_type   context = default_context(),
                                   monomial_order order   = monomial_order::lex)
      : context_ {std::move(context)}
        , variables_ {variables}
        , order_ {order}
    {
      static_cast<void>(zero());
    }

    /*!
     * \brief The polynomial of the given terms: like monomials added, zero terms dropped, the rest sorted.
     * \param[in] variables The number of variables. \param[in] terms The terms, each with `variables` exponents.
     * \param[in] context The ring's context. \param[in] order The monomial order.
     * \return The polynomial.
     * \throws std::invalid_argument when a term has not `variables` exponents. \throws std::domain_error when a
     *         coefficient's context is not `context`. \throws std::overflow_error when an exponent or a total degree
     *         passes `2^63 − 1`.
     */
    [[nodiscard]] static constexpr mpolynomial from_terms(std::size_t                          variables,
                                                          const std::vector<monomial_term<R>>& terms,
                                                          context_type                         context = default_context(),
                                                          monomial_order                       order   = monomial_order::lex)
    {
      mpolynomial out {variables, std::move(context), order};
      out.exponents_.reserve(detail::checked_product(terms.size(), variables));
      out.coefficients_.reserve(terms.size());
      for (const monomial_term<R>& t : terms) {
        if (t.exponents.size() != variables) {
          throw std::invalid_argument {"mpolynomial: a term's exponents are not one per variable"};
        }
        out.same_ring(t.coefficient);
        out.exponents_.insert(out.exponents_.end(), t.exponents.begin(), t.exponents.end());
        out.coefficients_.push_back(t.coefficient);
      }
      out.normalize();
      return out;
    }

    /*!
     * \brief The polynomial of the given terms with built-in or `integer` coefficients, their images in the ring.
     * \param[in] variables The number of variables. \param[in] terms The terms. \param[in] context The ring's
     *            context. \param[in] order The monomial order. \return The polynomial.
     * \throws std::invalid_argument when a term has not `variables` exponents. \throws std::overflow_error when an
     *         exponent or a total degree passes `2^63 − 1`.
     */
    [[nodiscard]] static constexpr mpolynomial from_integers(std::size_t                                variables,
                                                             const std::vector<monomial_term<integer>>& terms,
                                                             const context_type&                        context = default_context(),
                                                             monomial_order                             order   = monomial_order::lex)
    {
      std::vector<monomial_term<R>> images;
      images.reserve(terms.size());
      for (const monomial_term<integer>& t : terms) {
        images.push_back({.exponents = t.exponents, .coefficient = ring_traits<R>::from_integer(t.coefficient, context)});
      }
      return from_terms(variables, images, context, order);
    }

    /*!
     * \brief A constant.
     * \param[in] c The constant. \param[in] variables The number of variables. \param[in] order The monomial order.
     * \return `c`, over its ring.
     */
    [[nodiscard]] static constexpr mpolynomial constant(const R&       c,
                                                        std::size_t    variables,
                                                        monomial_order order = monomial_order::lex)
    {
      mpolynomial out {variables, ring_traits<R>::context(c), order};
      if (!c.is_zero()) {
        out.exponents_.assign(variables, 0);
        out.coefficients_.push_back(c);
      }
      return out;
    }

    /*!
     * \brief A variable.
     * \param[in] index The variable, from 0. \param[in] variables The number of variables. \param[in] context The
     *            ring's context. \param[in] order The monomial order. \return `x_index`.
     * \throws std::invalid_argument when `index` is not below `variables`.
     */
    [[nodiscard]] static constexpr mpolynomial variable(std::size_t         index,
                                                        std::size_t         variables,
                                                        const context_type& context = default_context(),
                                                        monomial_order      order   = monomial_order::lex)
    {
      check_index(index, variables);
      mpolynomial out {variables, context, order};
      out.exponents_.assign(variables, 0);
      out.exponents_[index] = 1;
      out.coefficients_.push_back(out.one());
      out.normalize_zeros(); // 1 = 0 modulo 1
      return out;
    }

    /*!
     * \brief A univariate polynomial as one in `variables` variables, in the variable `index`.
     * \param[in] p The polynomial. \param[in] index The variable. \param[in] variables The number of variables.
     * \param[in] order The monomial order. \return It.
     * \throws std::invalid_argument when `index` is not below `variables`.
     */
    [[nodiscard]] static constexpr mpolynomial from_univariate(const polynomial<R>& p,
                                                               std::size_t          index,
                                                               std::size_t          variables,
                                                               monomial_order       order = monomial_order::lex)
    {
      check_index(index, variables);
      mpolynomial           out {variables, p.context(), order};
      const std::vector<R>& c   {p.coefficients()};
      for (std::size_t k {c.size()}; k > 0; --k) {
        if (!c[k - 1].is_zero()) {
          out.exponents_.resize(out.exponents_.size() + variables, 0);
          out.exponents_[out.exponents_.size() - variables + index] = k - 1;
          out.coefficients_.push_back(c[k - 1]);
        }
      }
      return out; // the powers of one variable decrease in every order
    }

    //! \brief The number of variables. \return It.
    [[nodiscard]] constexpr std::size_t variables() const noexcept
    {
      return variables_;
    }

    //! \brief The monomial order. \return It.
    [[nodiscard]] constexpr monomial_order order() const noexcept
    {
      return order_;
    }

    //! \brief The ring's context. \return It (the modulus, for residues).
    [[nodiscard]] constexpr const context_type& context() const noexcept
    {
      return context_;
    }

    //! \brief The number of terms. \return It, 0 for the zero polynomial.
    [[nodiscard]] constexpr std::size_t term_count() const noexcept
    {
      return coefficients_.size();
    }

    //! \brief Whether the polynomial is zero. \return Whether.
    [[nodiscard]] constexpr bool is_zero() const noexcept
    {
      return coefficients_.empty();
    }

    //! \brief Whether the polynomial is a constant (zero included). \return Whether.
    [[nodiscard]] constexpr bool is_constant() const noexcept
    {
      return is_zero() ||
             (term_count() == 1 && std::ranges::all_of(exponents_, [](std::uint64_t e) { return e == 0; }));
    }

    //! \brief A term's exponents. \param[in] k The term, from the greatest. \return Them, one per variable.
    //! \throws std::out_of_range when there is no term `k`.
    [[nodiscard]] constexpr std::span<const std::uint64_t> exponents(std::size_t k) const
    {
      check_term(k);
      return std::span<const std::uint64_t> {exponents_}.subspan(k * variables_, variables_);
    }

    //! \brief A term's coefficient. \param[in] k The term, from the greatest. \return It, nonzero.
    //! \throws std::out_of_range when there is no term `k`.
    [[nodiscard]] constexpr const R& coefficient(std::size_t k) const
    {
      check_term(k);
      return coefficients_[k];
    }

    /*!
     * \brief The coefficient of a monomial, found by bisection in the order.
     * \param[in] e The monomial's exponents, one per variable. \return Its coefficient, zero when absent.
     * \throws std::invalid_argument when `e` has not one exponent per variable.
     */
    [[nodiscard]] constexpr R coefficient_of(std::span<const std::uint64_t> e) const
    {
      if (e.size() != variables_) {
        throw std::invalid_argument {"mpolynomial: a monomial's exponents are not one per variable"};
      }
      const std::uint64_t degree {detail::total_degree_of(e)};
      std::size_t         low    {0};
      std::size_t         high   {term_count()};
      while (low < high) {
        const std::size_t          middle {low + ((high - low) / 2)};
        const std::strong_ordering rank   {compare_with(middle, e, degree)};
        if (rank == std::strong_ordering::equal) {
          return coefficients_[middle];
        }
        if (rank == std::strong_ordering::greater) {
          low = middle + 1;
        }
        else {
          high = middle;
        }
      }
      return zero();
    }

    //! \brief The leading coefficient, the greatest term's. \return It.
    //! \throws std::domain_error when the polynomial is zero.
    [[nodiscard]] constexpr const R& leading_coefficient() const
    {
      require_nonzero();
      return coefficients_.front();
    }

    //! \brief The leading monomial's exponents. \return Them. \throws std::domain_error when the polynomial is zero.
    [[nodiscard]] constexpr std::span<const std::uint64_t> leading_exponents() const
    {
      require_nonzero();
      return exponents(0);
    }

    //! \brief The total degree: the greatest over the terms of their exponents' sum. \return It, −1 for zero.
    [[nodiscard]] constexpr std::int64_t total_degree() const
    {
      std::int64_t out {-1};
      for (std::size_t k {0}; k < term_count(); ++k) {
        out = std::max(out, static_cast<std::int64_t>(detail::total_degree_of(exponents(k))));
      }
      return out;
    }

    //! \brief The degree in a variable. \param[in] index The variable. \return It, −1 for zero.
    //! \throws std::invalid_argument when there is no such variable.
    [[nodiscard]] constexpr std::int64_t degree(std::size_t index) const
    {
      check_index(index, variables_);
      std::int64_t out {-1};
      for (std::size_t k {0}; k < term_count(); ++k) {
        out = std::max(out, static_cast<std::int64_t>(exponents_[(k * variables_) + index]));
      }
      return out;
    }

    //! \brief The ring's zero. \return It.
    [[nodiscard]] constexpr R zero() const
    {
      return ring_traits<R>::from_integer(integer {}, context_);
    }

    //! \brief The ring's one. \return It.
    [[nodiscard]] constexpr R one() const
    {
      return ring_traits<R>::from_integer(integer {1}, context_);
    }

    /*!
     * \brief The value at a point.
     * \param[in] point One value per variable, of the polynomial's ring. \return `p(point)`.
     * \throws std::invalid_argument when `point` has not one value per variable. \throws std::domain_error when a
     *         value's context is not the polynomial's.
     */
    [[nodiscard]] constexpr R operator()(std::span<const R> point) const
    {
      check_point(point.size());
      for (const R& x : point) {
        same_ring(x);
      }
      R value {zero()};
      for (std::size_t k {0}; k < term_count(); ++k) {
        R product {coefficients_[k]};
        for (std::size_t v {0}; v < variables_; ++v) {
          product *= power(point[v], exponents_[(k * variables_) + v]);
        }
        value += product;
      }
      return value;
    }

    /*!
     * \brief The polynomial with a value put for one variable, which then no longer occurs (the number of
     *        variables kept).
     * \param[in] index The variable. \param[in] x The value. \return The polynomial.
     * \throws std::invalid_argument when there is no such variable. \throws std::domain_error when `x`'s context is
     *         not the polynomial's.
     */
    [[nodiscard]] constexpr mpolynomial substitute(std::size_t index,
                                                   const R&    x) const
    {
      check_index(index, variables_);
      same_ring(x);
      mpolynomial out {*this};
      for (std::size_t k {0}; k < term_count(); ++k) {
        std::uint64_t& e {out.exponents_[(k * variables_) + index]};
        out.coefficients_[k] *= power(x, e);
        e                     = 0;
      }
      out.normalize();
      return out;
    }

    /*!
     * \brief The derivative in a variable.
     * \param[in] index The variable. \return `∂p/∂x_index`.
     * \throws std::invalid_argument when there is no such variable.
     */
    [[nodiscard]] constexpr mpolynomial derivative(std::size_t index) const
    {
      check_index(index, variables_);
      mpolynomial out {variables_, context_, order_};
      for (std::size_t k {0}; k < term_count(); ++k) {
        const std::uint64_t e {exponents_[(k * variables_) + index]};
        if (e != 0) {
          const std::span<const std::uint64_t> source {exponents(k)};
          out.exponents_.insert(out.exponents_.end(), source.begin(), source.end());
          out.exponents_[out.exponents_.size() - variables_ + index] = e - 1;
          out.coefficients_.push_back(coefficients_[k] * ring_traits<R>::from_integer(integer {e}, context_));
        }
      }
      // Every monomial moves by the same vector, which keeps their order in each of the three orders; a coefficient
      // may vanish modulo n.
      out.normalize_zeros();
      return out;
    }

    /*!
     * \brief The polynomial with its terms ranked in another order.
     * \param[in] order The order. \return It.
     */
    [[nodiscard]] constexpr mpolynomial with_order(monomial_order order) const
    {
      mpolynomial out {*this};
      out.order_ = order;
      out.normalize();
      return out;
    }

    /*!
     * \brief The coefficients in one variable: `p = Σ c_k x^k`, each `c_k` free of `x` (in the same variables).
     * \param[in] index The variable `x`. \return The `c_k`, `k` from 0 to the degree in `x`; none for zero.
     * \throws std::invalid_argument when there is no such variable.
     * \throws std::length_error when the degree is past what a vector holds (one entry per power, present or not).
     */
    [[nodiscard]] constexpr std::vector<mpolynomial> coefficients_in(std::size_t index) const
    {
      const std::int64_t       top {degree(index)};
      std::vector<mpolynomial> out;
      if (top < 0) {
        return out;
      }
      const std::uint64_t count {static_cast<std::uint64_t>(top) + 1U};
      if (count > out.max_size()) {
        throw std::length_error {"mpolynomial: too many coefficients in one variable"};
      }
      out.assign(static_cast<std::size_t>(count), mpolynomial {variables_, context_, order_});
      for (std::size_t k {0}; k < term_count(); ++k) {
        const std::span<const std::uint64_t> source {exponents(k)};
        mpolynomial&                         target {out[static_cast<std::size_t>(source[index])]};
        target.exponents_.insert(target.exponents_.end(), source.begin(), source.end());
        target.exponents_[target.exponents_.size() - variables_ + index] = 0;
        target.coefficients_.push_back(coefficients_[k]);
      }
      // The terms of one c_k move by the same vector, which keeps their order.
      return out;
    }

    /*!
     * \brief The polynomial in text, the greatest term first: `3*x1^2*x2 - x3 + 1`, over the residues with
     *        ` (mod n)` after it; `0` for zero.
     * \param[in] names The variables' names, one per variable; `x1`, `x2`… when empty.
     * \return The text.
     * \throws std::invalid_argument when `names` is neither empty nor one per variable.
     */
    [[nodiscard]] constexpr std::string to_string(std::span<const std::string_view> names = {}) const
    {
      if (!names.empty()) {
        check_point(names.size());
      }
      std::string out;
      for (std::size_t k {0}; k < term_count(); ++k) {
        std::string monomial;
        for (std::size_t v {0}; v < variables_; ++v) {
          const std::uint64_t e {exponents_[(k * variables_) + v]};
          if (e != 0) {
            if (!monomial.empty()) {
              monomial += "*";
            }
            if (names.empty()) {
              monomial += 'x';
              monomial += std::to_string(v + 1);
            }
            else {
              monomial += names[v];
            }
            if (e != 1) {
              monomial += "^" + std::to_string(e);
            }
          }
        }
        std::string text {coefficient_text(coefficients_[k])};
        out += separator(out.empty(), text);
        if (monomial.empty()) {
          out += text;
        }
        else if (text == "1") {
          out += monomial;
        }
        else {
          detail::parenthesize_sum(text);
          out += text;
          out += '*';
          out += monomial;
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
    [[nodiscard]] constexpr mpolynomial operator+() const
    {
      return *this;
    }

    //! \brief The opposite. \return `−p`.
    [[nodiscard]] constexpr mpolynomial operator-() const
    {
      mpolynomial result {*this};
      for (R& c : result.coefficients_) {
        c = -c;
      }
      return result;
    }

    //! \brief Adds a polynomial. \param[in] other The term, of the same ring, variables and order.
    //! \return This polynomial. \throws std::domain_error when they differ.
    constexpr mpolynomial& operator+=(const mpolynomial& other)
    {
      *this = merge(*this, other, false);
      return *this;
    }

    //! \brief Subtracts a polynomial. \param[in] other The term, of the same ring, variables and order.
    //! \return This polynomial. \throws std::domain_error when they differ.
    constexpr mpolynomial& operator-=(const mpolynomial& other)
    {
      *this = merge(*this, other, true);
      return *this;
    }

    /*!
     * \brief Subtracts `c · x^shift · g` by one merge: a monomial order is compatible with products, so the moved
     *        terms of `g` stay sorted (the step of a reduction, `O(len + len g)`).
     * \param[in] c The coefficient, of the same ring. \param[in] shift The monomial, one exponent per variable.
     * \param[in] g The polynomial, of the same ring, variables and order. \return This polynomial.
     * \throws std::invalid_argument when `shift` has not one exponent per variable. \throws std::domain_error when
     *         they differ. \throws std::overflow_error when an exponent or a total degree passes `2^63 − 1`.
     */
    constexpr mpolynomial& subtract_multiple(const R&                       c,
                                             std::span<const std::uint64_t> shift,
                                             const mpolynomial&             g)
    {
      same_shape(g);
      same_ring(c);
      check_point(shift.size());
      mpolynomial                moved {variables_, context_, order_};
      std::vector<std::uint64_t> e(variables_);
      for (std::size_t k {0}; k < g.term_count(); ++k) {
        const std::span<const std::uint64_t> x {g.exponents(k)};
        for (std::size_t v {0}; v < variables_; ++v) {
          e[v] = detail::exponent_sum(x[v], shift[v]);
        }
        static_cast<void>(detail::exponent_sum(detail::total_degree_of(x), detail::total_degree_of(shift)));
        moved.push_term(e, c * g.coefficients_[k]);
      }
      moved.normalize_zeros(); // a product of residues may vanish
      *this = merge(*this, moved, true);
      return *this;
    }

    /*!
     * \brief Removes the leading term and returns it.
     * \return The term. \throws std::domain_error when the polynomial is zero.
     */
    constexpr monomial_term<R> take_leading()
    {
      require_nonzero();
      monomial_term<R> out {.exponents   = std::vector<std::uint64_t>(exponents_.begin(),
                                                                      exponents_.begin() +
                                                                      static_cast<std::ptrdiff_t>(variables_)),
                            .coefficient = std::move(coefficients_.front())};
      exponents_.erase(exponents_.begin(), exponents_.begin() + static_cast<std::ptrdiff_t>(variables_));
      coefficients_.erase(coefficients_.begin());
      return out;
    }

    /*!
     * \brief Moves the leading terms to the end of a list, all in one pass over the others (taking them one at a time
     *        costs a pass each).
     * \param[in] count How many, at most the number of terms. \param[in,out] out The list.
     * \throws std::out_of_range when `count` passes the number of terms.
     */
    constexpr void move_leading(std::size_t                    count,
                                std::vector<monomial_term<R>>& out)
    {
      if (count > coefficients_.size()) {
        throw std::out_of_range {"mpolynomial: more leading terms than terms"};
      }
      for (std::size_t k {0}; k < count; ++k) {
        const auto first {exponents_.begin() + static_cast<std::ptrdiff_t>(k * variables_)};
        out.push_back({.exponents   = std::vector<std::uint64_t>(first, first + static_cast<std::ptrdiff_t>(variables_)),
                       .coefficient = std::move(coefficients_[k])});
      }
      exponents_.erase(exponents_.begin(), exponents_.begin() + static_cast<std::ptrdiff_t>(count * variables_));
      coefficients_.erase(coefficients_.begin(), coefficients_.begin() + static_cast<std::ptrdiff_t>(count));
    }

    //! \brief Multiplies by a polynomial. \param[in] other The factor, of the same ring, variables and order.
    //! \return This polynomial. \throws std::domain_error when they differ.
    constexpr mpolynomial& operator*=(const mpolynomial& other)
    {
      *this = *this * other;
      return *this;
    }

    //! \brief Multiplies by a coefficient. \param[in] scalar The coefficient, of the same ring.
    //! \return This polynomial. \throws std::domain_error when its ring differs.
    constexpr mpolynomial& operator*=(const R& scalar)
    {
      same_ring(scalar);
      // NOLINTNEXTLINE(performance-unnecessary-copy-initialization): `scalar` may be a coefficient of this one
      const R factor {scalar};
      for (R& c : coefficients_) {
        c *= factor;
      }
      normalize_zeros();
      return *this;
    }

    //! \brief The sum. \param[in] a,b The terms. \return `a + b`. \throws std::domain_error when they differ.
    [[nodiscard]] friend constexpr mpolynomial operator+(const mpolynomial& a,
                                                         const mpolynomial& b)
    {
      return merge(a, b, false);
    }

    //! \brief The difference. \param[in] a,b The terms. \return `a − b`. \throws std::domain_error when they differ.
    [[nodiscard]] friend constexpr mpolynomial operator-(const mpolynomial& a,
                                                         const mpolynomial& b)
    {
      return merge(a, b, true);
    }

    /*!
     * \brief The product, by Johnson's heap: one pending product per term of the shorter factor, popped greatest
     *        first, like monomials summed as they come.
     * \param[in] a,b The factors. \return `a · b`.
     * \throws std::domain_error when they differ. \throws std::overflow_error when an exponent passes 2^63 − 1.
     */
    [[nodiscard]] friend constexpr mpolynomial operator*(const mpolynomial& a,
                                                         const mpolynomial& b)
    {
      return product(a, b, nullptr);
    }

    /*!
     * \brief The product, as `a * b` computes it, stoppable.
     * \param[in] a,b The factors. \param[in] stop Polled at each term of the shorter factor (densely) or of the
     *            product. \return `a · b`.
     * \throws std::domain_error when they differ. \throws std::overflow_error when an exponent passes 2^63 − 1.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr mpolynomial product(const mpolynomial& a,
                                                       const mpolynomial& b,
                                                       stop_flag          stop)
    {
      a.same_shape(b);
      if (a.term_count() < b.term_count()) {
        return heap_product(a, b, stop);
      }
      return heap_product(b, a, stop);
    }

    //! \brief The product by a coefficient. \param[in] p The polynomial. \param[in] scalar The coefficient.
    //! \return `scalar · p`. \throws std::domain_error when its ring differs.
    [[nodiscard]] friend constexpr mpolynomial operator*(mpolynomial p,
                                                         const R&    scalar)
    {
      p *= scalar;
      return p;
    }

    //! \brief The product by a coefficient. \param[in] scalar The coefficient. \param[in] p The polynomial.
    //! \return `scalar · p`. \throws std::domain_error when its ring differs.
    [[nodiscard]] friend constexpr mpolynomial operator*(const R&    scalar,
                                                         mpolynomial p)
    {
      p *= scalar;
      return p;
    }

    /*!
     * \brief A power, by repeated squaring.
     * \param[in] p The base. \param[in] e The exponent. \param[in] stop Polled in each product, as \ref product
     *            polls it; none by default. \return `p^e` (1 for `e = 0`).
     * \throws std::overflow_error when an exponent passes 2^63 − 1. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr mpolynomial pow(const mpolynomial& p,
                                                   std::uint64_t      e,
                                                   stop_flag          stop = nullptr)
    {
      mpolynomial result {constant(p.one(), p.variables_, p.order_)};
      mpolynomial base   {p};
      while (e != 0) {
        if ((e & 1U) != 0) {
          result = product(result, base, stop);
        }
        e >>= 1U;
        if (e != 0) {
          base = product(base, base, stop);
        }
      }
      return result;
    }

    /*!
     * \brief The quotient when it is exact, by Monagan and Pearce's heap division: the quotient's terms come in order,
     *        each the current term (the dividend's next, less the pending products `b_i q_j`, which the heap holds,
     *        one per quotient term) divided by `b`'s leading term. The remainder of a division by one polynomial is
     *        unique, so the division is exact only when no current term is left over: it stops at the first that
     *        `b`'s leading monomial or coefficient does not divide.
     * \param[in] a The dividend. \param[in] b The divisor, of the same ring, variables and order.
     * \param[in] stop Polled at each term of the dividend or of the pending products.
     * \return `a / b` when `b` divides `a`, nothing otherwise.
     * \throws algebraical::division_by_zero when `b` is zero. \throws std::domain_error when they differ, or over
     *         `Z/nZ` when `b`'s leading coefficient is not a unit. \throws std::overflow_error over `Z/nZ` only, when
     *         a pending product's exponent passes `2^63 − 1` (over an integral domain, a quotient term too high in a
     *         variable shows first that `b` does not divide).
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr std::optional<mpolynomial> divide_if_exact(const mpolynomial& a,
                                                                              const mpolynomial& b,
                                                                              stop_flag          stop = nullptr)
    requires std::same_as<R, integer> || field<R>
    {
      a.same_shape(b);
      if (b.is_zero()) {
        throw division_by_zero {"mpolynomial: division by zero"};
      }
      const std::size_t                    n    {a.variables_};
      const std::span<const std::uint64_t> lead {b.exponents(0)};
      mpolynomial                          q    {n, a.context_, a.order_};
      // Column j holds the pending product b_row[j] · q_j, its monomial and total degree.
      std::vector<std::size_t>   row;
      std::vector<std::uint64_t> pending;
      std::vector<std::uint64_t> pending_degree;
      std::vector<std::uint64_t> b_degree;
      b_degree.reserve(b.term_count());
      for (std::size_t i {0}; i < b.term_count(); ++i) {
        b_degree.push_back(detail::total_degree_of(b.exponents(i)));
      }
      const auto column_monomial = [&](std::size_t j) {
                                     return std::span<const std::uint64_t> {pending}.subspan(j * n, n);
                                   };
      const auto place = [&](std::size_t j) {
                           const std::span<const std::uint64_t> x {b.exponents(row[j])};
                           const std::span<const std::uint64_t> y {q.exponents(j)};
                           for (std::size_t v {0}; v < n; ++v) {
                             pending[(j * n) + v] = x[v] + y[v];
                           }
                           pending_degree[j] = detail::exponent_sum(b_degree[row[j]], detail::total_degree_of(y));
                         };
      const auto below = [&](std::size_t i, std::size_t j) {
                           return detail::compare_monomials(a.order_, column_monomial(i), pending_degree[i], column_monomial(j),
                                                            pending_degree[j]) == std::strong_ordering::less;
                         };
      std::vector<std::uint64_t> a_reach(n, 0); // each variable's greatest exponent
      std::vector<std::uint64_t> b_reach(n, 0);
      for (std::size_t v {0}; v < n; ++v) {
        a_reach[v] = static_cast<std::uint64_t>(std::max<std::int64_t>(a.degree(v), 0));
        b_reach[v] = static_cast<std::uint64_t>(b.degree(v));
      }
      std::vector<std::size_t>   heap;
      std::vector<std::uint64_t> current(n, 0);
      std::size_t                next {0}; // the dividend's next term
      while (next < a.term_count() || !heap.empty()) {
        detail::throw_if_stopped(stop);
        // The current monomial: the greater of the dividend's next and the heap's top.
        bool from_a {heap.empty()};
        if (!from_a && next < a.term_count()) {
          const std::span<const std::uint64_t> y   {a.exponents(next)};
          const std::size_t                    top {heap.front()};
          from_a = detail::compare_monomials(a.order_, y, detail::total_degree_of(y), column_monomial(top),
                                             pending_degree[top]) != std::strong_ordering::less;
        }
        R c {a.zero()};
        if (from_a) {
          std::ranges::copy(a.exponents(next), current.begin());
          c = a.coefficients_[next];
          ++next;
        }
        else {
          std::ranges::copy(column_monomial(heap.front()), current.begin());
        }
        const std::uint64_t degree {detail::total_degree_of(current)};
        while (!heap.empty() && pending_degree[heap.front()] == degree &&
               std::ranges::equal(column_monomial(heap.front()), current)) {
          std::ranges::pop_heap(heap, below);
          const std::size_t j {heap.back()};
          heap.pop_back();
          c -= b.coefficients_[row[j]] * q.coefficients_[j];
          ++row[j];
          if (row[j] < b.term_count()) {
            place(j);
            heap.push_back(j);
            std::ranges::push_heap(heap, below);
          }
        }
        if (c.is_zero()) {
          continue;
        }
        // A term left over: the division is not exact unless b's leading term divides it.
        std::vector<std::uint64_t> e(n, 0);
        for (std::size_t v {0}; v < n; ++v) {
          if (current[v] < lead[v]) {
            return std::nullopt;
          }
          e[v] = current[v] - lead[v];
        }
        if constexpr (!residue_ring<R>) {
          // Over an integral domain degrees add: a quotient term too high in some variable shows that b does not divide
          // a, before a pending product passes the exponents' limit. (A current term is the dividend's or a product
          // b_i q_j, each q_j having passed this test, so e ≤ current ≤ a's degree.)
          for (std::size_t v {0}; v < n; ++v) {
            if (a_reach[v] - e[v] < b_reach[v]) {
              return std::nullopt;
            }
          }
        }
        std::optional<R> quotient {coefficient_quotient(c, b.coefficients_.front())};
        if (!quotient.has_value()) {
          return std::nullopt;
        }
        q.push_term(e, std::move(*quotient));
        row.push_back(1);
        pending.resize(pending.size() + n, 0);
        pending_degree.push_back(0);
        if (b.term_count() > 1) {
          const std::size_t j {q.term_count() - 1};
          place(j);
          heap.push_back(j);
          std::ranges::push_heap(heap, below);
        }
      }
      return q;
    }

    //! \brief Equality of variables, order, ring and terms. \param[in] a,b The polynomials. \return Whether equal.
    [[nodiscard]] friend constexpr bool operator==(const mpolynomial& a,
                                                   const mpolynomial& b)
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(a.context_ == b.context_)) {
          return false;
        }
      }
      return a.variables_ == b.variables_ && a.order_ == b.order_ && a.exponents_ == b.exponents_ &&
             a.coefficients_ == b.coefficients_;
    }

    //! \brief Swaps two polynomials. \param[in,out] other The other polynomial.
    constexpr void swap(mpolynomial& other) noexcept
    {
      std::swap(context_, other.context_);
      std::swap(variables_, other.variables_);
      std::swap(order_, other.order_);
      std::swap(exponents_, other.exponents_);
      std::swap(coefficients_, other.coefficients_);
    }

  private:

    //! \brief The context of the default coefficient's ring (modulo 1, for residues). \return It.
    [[nodiscard]] static constexpr context_type default_context() noexcept
    {
      return ring_traits<R>::context(R {});
    }

    //! \brief Throws unless a variable exists. \param[in] index It. \param[in] variables Their number.
    //! \throws std::invalid_argument when `index` is not below `variables`.
    static constexpr void check_index(std::size_t index,
                                      std::size_t variables)
    {
      if (index >= variables) {
        throw std::invalid_argument {"mpolynomial: no such variable"};
      }
    }

    //! \brief Throws unless a list has one entry per variable. \param[in] size Its size.
    //! \throws std::invalid_argument otherwise.
    constexpr void check_point(std::size_t size) const
    {
      if (size != variables_) {
        throw std::invalid_argument {"mpolynomial: not one value per variable"};
      }
    }

    //! \brief Throws unless a term exists. \param[in] k It. \throws std::out_of_range otherwise.
    constexpr void check_term(std::size_t k) const
    {
      if (k >= term_count()) {
        throw std::out_of_range {"mpolynomial: no such term"};
      }
    }

    //! \brief Throws when the polynomial is zero. \throws std::domain_error then.
    constexpr void require_nonzero() const
    {
      if (is_zero()) {
        throw std::domain_error {"mpolynomial: the zero polynomial has no leading term"};
      }
    }

    //! \brief Throws unless a coefficient belongs to the polynomial's ring. \param[in] x The coefficient.
    //! \throws std::domain_error when its context is not the polynomial's.
    constexpr void same_ring(const R& x) const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(ring_traits<R>::context(x) == context_)) {
          throw std::domain_error {"mpolynomial: coefficients of different rings"};
        }
      }
    }

    //! \brief Throws unless two polynomials share ring, variables and order. \param[in] other The other.
    //! \throws std::domain_error when they differ.
    constexpr void same_shape(const mpolynomial& other) const
    {
      if (other.variables_ != variables_ || other.order_ != order_) {
        throw std::domain_error {"mpolynomial: polynomials of different variables or orders"};
      }
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(other.context_ == context_)) {
          throw std::domain_error {"mpolynomial: coefficients of different rings"};
        }
      }
    }

    //! \brief A term's monomial compared with another's. \param[in] k The term. \param[in] e The other's exponents.
    //! \param[in] degree Their total degree. \return The ordering of term `k` against `e`.
    [[nodiscard]] constexpr std::strong_ordering compare_with(std::size_t                    k,
                                                              std::span<const std::uint64_t> e,
                                                              std::uint64_t                  degree) const
    {
      const std::span<const std::uint64_t> x {exponents(k)};
      return detail::compare_monomials(order_, x, detail::total_degree_of(x), e, degree);
    }

    //! \brief `x^e` in the ring, by repeated squaring. \param[in] x The base. \param[in] e The exponent.
    //! \return It.
    [[nodiscard]] constexpr R power(const R&      x,
                                    std::uint64_t e) const
    {
      R result {one()};
      R base   {x};
      while (e != 0) {
        if ((e & 1U) != 0) {
          result *= base;
        }
        e >>= 1U;
        if (e != 0) {
          base *= base;
        }
      }
      return result;
    }

    //! \brief Drops the terms whose coefficient is zero, the order kept.
    constexpr void normalize_zeros()
    {
      std::size_t kept {0};
      for (std::size_t k {0}; k < term_count(); ++k) {
        if (!coefficients_[k].is_zero()) {
          if (kept != k) {
            coefficients_[kept] = std::move(coefficients_[k]);
            std::copy_n(exponents_.begin() + static_cast<std::ptrdiff_t>(k * variables_), variables_,
                        exponents_.begin() + static_cast<std::ptrdiff_t>(kept * variables_));
          }
          ++kept;
        }
      }
      coefficients_.resize(kept);
      exponents_.resize(kept * variables_);
    }

    //! \brief Sorts the terms in the order, the greatest first, adds like monomials and drops zeros.
    constexpr void normalize()
    {
      const std::size_t        count {term_count()};
      std::vector<std::size_t> rank(count);
      std::iota(rank.begin(), rank.end(), std::size_t {0});
      std::vector<std::uint64_t> degrees;
      degrees.reserve(count);
      for (std::size_t k {0}; k < count; ++k) {
        degrees.push_back(detail::total_degree_of(exponents(k)));
      }
      std::ranges::sort(rank, [&](std::size_t i, std::size_t j) {
                          return detail::compare_monomials(order_, exponents(i), degrees[i], exponents(j), degrees[j]) ==
                                 std::strong_ordering::greater;
                        });
      std::vector<std::uint64_t> sorted_exponents;
      std::vector<R>             sorted_coefficients;
      sorted_exponents.reserve(exponents_.size());
      sorted_coefficients.reserve(count);
      for (const std::size_t k : rank) {
        const std::span<const std::uint64_t> e {exponents(k)};
        if (!sorted_coefficients.empty() &&
            std::equal(e.begin(), e.end(), sorted_exponents.end() - static_cast<std::ptrdiff_t>(variables_))) {
          sorted_coefficients.back() += coefficients_[k];
        }
        else {
          sorted_exponents.insert(sorted_exponents.end(), e.begin(), e.end());
          sorted_coefficients.push_back(coefficients_[k]);
        }
      }
      exponents_    = std::move(sorted_exponents);
      coefficients_ = std::move(sorted_coefficients);
      normalize_zeros();
    }

    //! \brief The sum or difference of two polynomials, by merging their sorted terms.
    //! \param[in] a,b The terms. \param[in] subtract Whether `b` is subtracted. \return `a ± b`.
    //! \throws std::domain_error when they differ in ring, variables or order.
    [[nodiscard]] static constexpr mpolynomial merge(const mpolynomial& a,
                                                     const mpolynomial& b,
                                                     bool               subtract)
    {
      a.same_shape(b);
      mpolynomial out {a.variables_, a.context_, a.order_};
      out.exponents_.reserve(a.exponents_.size() + b.exponents_.size());
      out.coefficients_.reserve(a.term_count() + b.term_count());
      std::size_t i {0};
      std::size_t j {0};
      while (i < a.term_count() || j < b.term_count()) {
        std::strong_ordering rank {std::strong_ordering::less};
        if (j == b.term_count()) {
          rank = std::strong_ordering::greater;
        }
        else if (i < a.term_count()) {
          const std::span<const std::uint64_t> y {b.exponents(j)};
          rank = a.compare_with(i, y, detail::total_degree_of(y));
        }
        if (rank == std::strong_ordering::greater) {
          out.push_term(a.exponents(i), a.coefficients_[i]);
          ++i;
        }
        else {
          R c {b.coefficients_[j]};
          if (subtract) {
            c = -c;
          }
          if (rank == std::strong_ordering::equal) {
            c += a.coefficients_[i];
            ++i;
          }
          if (!c.is_zero()) {
            out.push_term(b.exponents(j), std::move(c));
          }
          ++j;
        }
      }
      return out;
    }

    //! \brief Appends a term, its monomial below every one held. \param[in] e Its exponents. \param[in] c Its
    //!        coefficient, nonzero.
    constexpr void push_term(std::span<const std::uint64_t> e,
                             R                              c)
    {
      exponents_.insert(exponents_.end(), e.begin(), e.end());
      coefficients_.push_back(std::move(c));
    }

    /*!
     * \brief The product by Johnson's heap. Row `i` pairs the `i`-th term of `a` with the terms of `b` in turn; it
     *        has at most one pending product, `a_i b_j`, whose monomial it keeps, and a row enters the heap when the
     *        row above pops its first product. The heap holds rows, the greatest monomial on top.
     * \param[in] a The shorter factor. \param[in] b The other. \param[in] stop Polled as \ref product polls it.
     * \return `a · b`. \throws std::overflow_error when an exponent passes 2^63 − 1.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr mpolynomial heap_product(const mpolynomial& a,
                                                            const mpolynomial& b,
                                                            stop_flag          stop)
    {
      const std::size_t n   {a.variables_};
      mpolynomial       out {n, a.context_, a.order_};
      if (a.is_zero()) { // the shorter factor, zero when either is
        return out;
      }
      // Each variable's greatest exponents and the total degrees, summed once: no sum below can then overflow.
      for (std::size_t v {0}; v < n; ++v) {
        static_cast<void>(detail::exponent_sum(static_cast<std::uint64_t>(a.degree(v)),
                                               static_cast<std::uint64_t>(b.degree(v))));
      }
      static_cast<void>(detail::exponent_sum(static_cast<std::uint64_t>(a.total_degree()),
                                             static_cast<std::uint64_t>(b.total_degree())));
      if (dense_product(a, b, out, stop) || packed_product(a, b, out, stop)) {
        return out;
      }
      const std::size_t          rows {a.term_count()};
      std::vector<std::size_t>   column(rows, 0);
      std::vector<std::uint64_t> pending(detail::checked_product(rows, n), 0);
      std::vector<std::uint64_t> pending_degree(rows, 0);
      std::vector<std::uint64_t> b_degree;
      b_degree.reserve(b.term_count());
      for (std::size_t j {0}; j < b.term_count(); ++j) {
        b_degree.push_back(detail::total_degree_of(b.exponents(j)));
      }
      const auto place = [&](std::size_t i) {
                           const std::span<const std::uint64_t> x {a.exponents(i)};
                           const std::span<const std::uint64_t> y {b.exponents(column[i])};
                           for (std::size_t v {0}; v < n; ++v) {
                             pending[(i * n) + v] = x[v] + y[v];
                           }
                           pending_degree[i] = detail::total_degree_of(x) + b_degree[column[i]];
                         };
      const auto row_monomial = [&](std::size_t i) {
                                  return std::span<const std::uint64_t> {pending}.subspan(i * n, n);
                                };
      // A max-heap of rows by their pending monomial: `below(i, j)` when row i's is less than row j's.
      const auto below = [&](std::size_t i, std::size_t j) {
                           return detail::compare_monomials(a.order_, row_monomial(i), pending_degree[i], row_monomial(j),
                                                            pending_degree[j]) ==
                                  std::strong_ordering::less;
                         };
      std::vector<std::size_t> heap;
      heap.reserve(rows);
      place(0);
      heap.push_back(0);
      std::vector<std::uint64_t> current(n, 0);
      while (!heap.empty()) {
        detail::throw_if_stopped(stop);
        const std::size_t top              {heap.front()};
        std::copy_n(row_monomial(top).begin(), n, current.begin());
        const std::uint64_t current_degree {pending_degree[top]};
        R                   sum            {out.zero()};
        // Pop every row whose pending monomial is the current one, and advance it.
        while (!heap.empty() && pending_degree[heap.front()] == current_degree &&
               std::ranges::equal(row_monomial(heap.front()), current)) {
          std::ranges::pop_heap(heap, below);
          const std::size_t i {heap.back()};
          heap.pop_back();
          sum += a.coefficients_[i] * b.coefficients_[column[i]];
          if (column[i] == 0 && i + 1 < rows) {
            place(i + 1);
            heap.push_back(i + 1);
            std::ranges::push_heap(heap, below);
          }
          ++column[i];
          if (column[i] < b.term_count()) {
            place(i);
            heap.push_back(i);
            std::ranges::push_heap(heap, below);
          }
        }
        if (!sum.is_zero()) {
          out.push_term(current, std::move(sum));
        }
      }
      return out;
    }

    /*!
     * \brief The product in a dense array, when the box of the product's exponents (each variable from 0 to the sum
     *        of the factors' degrees) holds at most \ref dense_limit cells and at most four per pair of terms: each
     *        pair adds its product into the cell of its monomial, numbered in mixed radix with `x_0` the most
     *        significant, so the cells run in `lex` order (the other orders sort the result). Over the residues the
     *        cells hold the representatives' products as integers, reduced once.
     * \param[in] a,b The factors, nonzero. \param[in,out] out The product, empty on entry.
     * \param[in] stop Polled at each term of `a`. \return Whether it was computed (false when the box is too large).
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr bool dense_product(const mpolynomial& a,
                                                      const mpolynomial& b,
                                                      mpolynomial&       out,
                                                      stop_flag          stop)
    {
      const std::size_t        n     {a.variables_};
      const std::size_t        work  {detail::checked_product(a.term_count(), b.term_count())};
      const std::size_t        bound {std::min(dense_limit, detail::checked_product(work, 4))};
      std::vector<std::size_t> stride(n, 1);
      std::size_t              cells {1};
      for (std::size_t v {n}; v > 0; --v) {
        const auto side {static_cast<std::uint64_t>(a.degree(v - 1)) + static_cast<std::uint64_t>(b.degree(v - 1)) + 1};
        if (side > bound / cells) {
          return false;
        }
        stride[v - 1]  = cells;
        cells         *= static_cast<std::size_t>(side);
      }
      const auto cell_of = [&](const mpolynomial& p, std::size_t k) {
                             std::size_t index {0};
                             for (std::size_t v {0}; v < n; ++v) {
                               index += static_cast<std::size_t>(p.exponents_[(k * n) + v]) * stride[v];
                             }
                             return index;
                           };
      std::vector<std::size_t> b_cells;
      b_cells.reserve(b.term_count());
      for (std::size_t j {0}; j < b.term_count(); ++j) {
        b_cells.push_back(cell_of(b, j));
      }
      using accumulator = std::conditional_t<residue_ring<R>, integer, R>;
      // Residues add up as integers, whose zero has no context; other rings start from their own zero.
      const accumulator start {[&] {
                                 if constexpr (residue_ring<R>) {
                                   return accumulator {};
                                 }
                                 else {
                                   return a.zero();
                                 }
                               }()};
      std::vector<accumulator> sums(cells, start);
      for (std::size_t i {0}; i < a.term_count(); ++i) {
        detail::throw_if_stopped(stop);
        const std::size_t base {cell_of(a, i)};
        for (std::size_t j {0}; j < b.term_count(); ++j) {
          if constexpr (residue_ring<R>) {
            sums[base + b_cells[j]] += a.coefficients_[i].value() * b.coefficients_[j].value();
          }
          else {
            sums[base + b_cells[j]] += a.coefficients_[i] * b.coefficients_[j];
          }
        }
      }
      const auto take = [&](std::size_t c) {
                          if constexpr (residue_ring<R>) {
                            return ring_traits<R>::from_integer(sums[c], out.context_);
                          }
                          else {
                            return std::move(sums[c]);
                          }
                        };
      for (std::size_t c {cells}; c > 0; --c) {
        R sum {take(c - 1)};
        if (!sum.is_zero()) {
          std::size_t rest {c - 1};
          for (std::size_t v {0}; v < n; ++v) {
            out.exponents_.push_back(rest / stride[v]);
            rest %= stride[v];
          }
          out.coefficients_.push_back(std::move(sum));
        }
      }
      if (out.order_ != monomial_order::lex) {
        out.normalize();
      }
      return true;
    }

    //! \brief The most cells of \ref dense_product's array.
    static constexpr std::size_t dense_limit {std::size_t {1} << 22U};

    /*!
     * \brief The quotient of two coefficients when it is exact: over the integers when the remainder is zero, over a
     *        field always.
     * \param[in] c The dividend. \param[in] d The divisor, nonzero. \return `c / d`, or nothing.
     * \throws std::domain_error over `Z/nZ` when `d` is not a unit.
     */
    [[nodiscard]] static constexpr std::optional<R> coefficient_quotient(const R& c,
                                                                         const R& d)
    {
      if constexpr (std::same_as<R, integer>) {
        quotient_remainder step {div_rem(c, d, rounding::toward_zero)};
        if (!step.remainder.is_zero()) {
          return std::nullopt;
        }
        return std::move(step.quotient);
      }
      else {
        return c / d;
      }
    }

    //! \brief A packed monomial pending in Johnson's heap: its key and its row.
    struct packed_entry
    {
      std::uint64_t key; //!< The monomial packed in one word, ordered as the monomials.
      std::size_t   row; //!< The row, the index of the shorter factor's term.
    };

    /*!
     * \brief The monomials of a polynomial packed one per word: the fields (\ref detail::monomial_fields) of `bits`
     *        bits each, the first highest, so that the words compare as the monomials and add as they multiply.
     * \param[in] p The polynomial. \param[in] bits The bits per field. \return The words, one per term.
     */
    [[nodiscard]] static constexpr std::vector<std::uint64_t> packed_keys(const mpolynomial& p,
                                                                          std::size_t        bits)
    {
      const std::size_t          fields {detail::field_count(p.order_, p.variables_)};
      std::vector<std::uint64_t> field(fields, 0);
      std::vector<std::uint64_t> out;
      out.reserve(p.term_count());
      for (std::size_t k {0}; k < p.term_count(); ++k) {
        const std::span<const std::uint64_t> e {p.exponents(k)};
        detail::monomial_fields(p.order_, e, detail::total_degree_of(e), field);
        std::uint64_t key                      {0};
        for (const std::uint64_t f : field) {
          key = (key << bits) | f;
        }
        out.push_back(key);
      }
      return out;
    }

    /*!
     * \brief The product by Johnson's heap on packed monomials, when every field of the product fits the bits that
     *        share one word: the heap then compares and adds words. Each field's greatest value in the product is
     *        at most the sum of its greatest in the factors.
     * \param[in] a The shorter factor, nonzero. \param[in] b The other, nonzero. \param[in,out] out The product,
     *            empty on entry. \param[in] stop Polled at each term of the product.
     * \return Whether it was computed (false when the fields do not fit one word).
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr bool packed_product(const mpolynomial& a,
                                                       const mpolynomial& b,
                                                       mpolynomial&       out,
                                                       stop_flag          stop)
    {
      const std::size_t          n      {a.variables_};
      const std::size_t          fields {detail::field_count(a.order_, n)};
      std::vector<std::uint64_t> field(fields, 0);
      std::vector<std::uint64_t> top(fields, 0);
      for (const mpolynomial* p : {&a, &b}) {
        std::vector<std::uint64_t> largest(fields, 0);
        for (std::size_t k {0}; k < p->term_count(); ++k) {
          const std::span<const std::uint64_t> e {p->exponents(k)};
          detail::monomial_fields(a.order_, e, detail::total_degree_of(e), field);
          for (std::size_t f {0}; f < fields; ++f) {
            largest[f] = std::max(largest[f], field[f]);
          }
        }
        for (std::size_t f {0}; f < fields; ++f) {
          top[f] += largest[f]; // each at most a total degree, whose sum was checked
        }
      }
      std::size_t bits {1};
      for (const std::uint64_t t : top) {
        bits = std::max<std::size_t>(bits, static_cast<std::size_t>(std::bit_width(t)));
      }
      if (bits * fields > 64) {
        return false;
      }
      const std::vector<std::uint64_t> a_keys {packed_keys(a, bits)};
      const std::vector<std::uint64_t> b_keys {packed_keys(b, bits)};
      const std::size_t                rows   {a_keys.size()};
      std::vector<std::size_t>         column(rows, 0);
      std::vector<packed_entry>        heap;
      heap.reserve(rows);
      const auto below = [](const packed_entry& x, const packed_entry& y) { return x.key < y.key; };
      heap.push_back({.key = a_keys[0] + b_keys[0], .row = 0});
      std::vector<std::uint64_t> keys;
      std::vector<R>             sums;
      while (!heap.empty()) {
        detail::throw_if_stopped(stop);
        const std::uint64_t current {heap.front().key};
        R                   sum     {out.zero()};
        while (!heap.empty() && heap.front().key == current) {
          std::ranges::pop_heap(heap, below);
          const std::size_t i {heap.back().row};
          heap.pop_back();
          sum += a.coefficients_[i] * b.coefficients_[column[i]];
          if (column[i] == 0 && i + 1 < rows) {
            heap.push_back({.key = a_keys[i + 1] + b_keys[0], .row = i + 1});
            std::ranges::push_heap(heap, below);
          }
          ++column[i];
          if (column[i] < b_keys.size()) {
            heap.push_back({.key = a_keys[i] + b_keys[column[i]], .row = i});
            std::ranges::push_heap(heap, below);
          }
        }
        if (!sum.is_zero()) {
          keys.push_back(current);
          sums.push_back(std::move(sum));
        }
      }
      // Unpacked once, in order.
      const std::uint64_t        mask {(std::uint64_t {1} << bits) - 1}; // a field is at most 2^63 − 1: bits ≤ 63
      std::vector<std::uint64_t> e(n, 0);
      out.exponents_.reserve(detail::checked_product(keys.size(), n));
      out.coefficients_ = std::move(sums);
      for (const std::uint64_t key : keys) {
        for (std::size_t f {0}; f < fields; ++f) {
          field[fields - 1 - f] = (key >> (bits * f)) & mask;
        }
        detail::monomial_exponents(a.order_, field, e);
        out.exponents_.insert(out.exponents_.end(), e.begin(), e.end());
      }
      return true;
    }

    /*!
     * \brief What precedes a term in text: nothing or `-` for the first, ` + ` or ` - ` for the others; a negative
     *        coefficient's sign moves there (a residue's representative is never negative).
     * \param[in] first Whether the term is the first. \param[in,out] text The coefficient's text, its sign dropped.
     * \return The separator.
     */
    [[nodiscard]] static constexpr std::string_view separator(bool         first,
                                                              std::string& text)
    {
      if constexpr (!residue_ring<R>) {
        if (text.front() == '-') {
          text.erase(0, 1);
          if (first) {
            return "-";
          }
          return " - ";
        }
      }
      if (first) {
        return "";
      }
      return " + ";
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

    context_type               context_   {default_context()};   //!< The ring's context.
    std::size_t                variables_ {0};                   //!< The number of variables.
    monomial_order             order_     {monomial_order::lex}; //!< The order of the terms.
    std::vector<std::uint64_t> exponents_;                       //!< The terms' exponents, `variables_` per term.
    std::vector<R>             coefficients_;                    //!< The terms' coefficients, nonzero.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_MULTIVARIATE_HPP
