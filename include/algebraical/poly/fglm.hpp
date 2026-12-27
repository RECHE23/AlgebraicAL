/*!
 * \file algebraical/poly/fglm.hpp
 * \brief The change of order of a zero-dimensional ideal's Gröbner basis modulo a word prime, by Faugère, Gianni,
 *        Lazard and Mora's algorithm (FGLM): from a basis in one order, the reduced basis in another, by linear
 *        algebra in the quotient ring, a vector space of finite dimension `D`.
 *
 *        Its one key idea: the normal form of a monomial is a vector over the standard monomials (those no leading
 *        monomial divides); the monomials, taken in the new order, are tested for a linear dependence on those kept
 *        before, which is an element of the new basis, led by the monomial. The normal forms come without any
 *        division: those of the border (a variable times a standard monomial) in increasing order, each from a
 *        smaller one; those of the new order's monomials from a kept one's, through the border.
 */
#ifndef ALGEBRAICAL_POLY_FGLM_HPP
#define ALGEBRAICAL_POLY_FGLM_HPP

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <concepts>
#include <type_traits>
#include <span>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/stop.hpp"
#include "../field/zmod.hpp"
#include "../integer/value.hpp"
#include "../ntheory/multimodular.hpp"
#include "../ntheory/primes.hpp"
#include "../rational/value.hpp"
#include "multivariate.hpp"

namespace algebraical::detail::fglm {

  //! \brief A monomial, one exponent per variable.
  using monomial = std::vector<std::uint64_t>;

  /*!
   * \brief The largest dimension of the quotient FGLM takes: its echelon form keeps about `2.5 D²` words (each kept
   *        monomial's normal form and combination), 21 MB at this bound, and the proof over the rationals `D`
   *        rationals per monomial met. Past it, Buchberger's algorithm serves (`x^10000 - 1` would take 2 GB).
   */
  inline constexpr std::size_t dimension_bound {1024};

  /*!
   * \brief The largest dimension of the quotient FGLM takes modulo a prime alone (no proof over the rationals to
   *        follow): twice \ref dimension_bound, about 84 MB of echelon form.
   */
  inline constexpr std::size_t word_dimension_bound {2 * dimension_bound};

  /*!
   * \brief Whether a monomial comes before another in an order.
   * \param[in] order The order. \param[in] a,b The monomials. \return Whether `a < b`.
   */
  [[nodiscard]] constexpr bool before(monomial_order                 order,
                                      std::span<const std::uint64_t> a,
                                      std::span<const std::uint64_t> b) noexcept
  {
    return compare_monomials(order, a, total_degree_of(a), b, total_degree_of(b)) == std::strong_ordering::less;
  }

  /*!
   * \brief Where a monomial stands in a list sorted increasingly in an order, if there.
   * \param[in] order The order. \param[in] list The list. \param[in] m The monomial. \return Its index, or nothing.
   */
  [[nodiscard]] constexpr std::optional<std::size_t> find(monomial_order                 order,
                                                          std::span<const monomial>      list,
                                                          std::span<const std::uint64_t> m)
  {
    const auto at {std::ranges::lower_bound(list, m, [order](std::span<const std::uint64_t> a,
                                                             std::span<const std::uint64_t> b) {
                                              return before(order, a, b);
                                            })};
    if (at != list.end() && std::ranges::equal(*at, m)) {
      return static_cast<std::size_t>(at - list.begin());
    }
    return std::nullopt;
  }

  /*!
   * \brief Whether a leading monomial of a list divides a monomial.
   * \param[in] leads The list. \param[in] m The monomial. \return The first such index, or nothing.
   */
  [[nodiscard]] constexpr std::optional<std::size_t> divisor(std::span<const monomial>      leads,
                                                             std::span<const std::uint64_t> m)
  {
    for (std::size_t k {0}; k < leads.size(); ++k) {
      bool divides {true};
      for (std::size_t v {0}; v < m.size() && divides; ++v) {
        divides = leads[k][v] <= m[v];
      }
      if (divides) {
        return k;
      }
    }
    return std::nullopt;
  }

  //! \brief A monomial times a variable. \param[in] m The monomial. \param[in] v The variable. \return The product.
  [[nodiscard]] constexpr monomial times(std::span<const std::uint64_t> m,
                                         std::size_t                    v)
  {
    monomial out(m.begin(), m.end());
    out[v] = exponent_sum(out[v], 1);
    return out;
  }

  /*!
   * \brief The standard monomials of leading monomials, sorted increasingly in an order: those none divides,
   *        reached from 1 one variable at a time; nothing when there are more than a bound (or infinitely many).
   * \param[in] leads The leading monomials. \param[in] variables The variable count. \param[in] order The order.
   * \param[in] bound The bound. \return The monomials, or nothing.
   */
  [[nodiscard]] constexpr std::optional<std::vector<monomial>> staircase(std::span<const monomial> leads,
                                                                         std::size_t               variables,
                                                                         monomial_order            order,
                                                                         std::size_t               bound)
  {
    std::vector<monomial> out;
    std::vector<monomial> pending {monomial(variables, 0)};
    while (!pending.empty() && out.size() <= bound) {
      const monomial m {std::move(pending.back())};
      pending.pop_back();
      if (!divisor(leads, m).has_value() && !find(order, out, m).has_value()) {
        const auto at {std::ranges::lower_bound(out, m, [order](const monomial& a, const monomial& b) {
                                                  return before(order, a, b);
                                                })};
        out.insert(at, m);
        for (std::size_t v {0}; v < variables; ++v) {
          pending.push_back(times(m, v));
        }
      }
    }
    if (out.size() > bound) {
      return std::nullopt;
    }
    return out;
  }

  /*!
   * \brief The normal forms of the border of a reduced basis, zero-dimensional: each monomial `x_v · b`, `b`
   *        standard, not itself standard, as a vector over the standard monomials; modulo a word prime (on words) or
   *        over the rationals.
   * \tparam F `zmod` or `rational`.
   */
  template <class F>
  class quotient
  {
  public:

    //! \brief An entry: a word modulo the prime, or a rational.
    using value = std::conditional_t<std::same_as<F, zmod>, limb, rational>;

    /*!
     * \brief The quotient ring by the ideal a reduced basis generates, zero-dimensional.
     * \param[in] basis The basis, reduced, of one order (modulo a word prime for `zmod`). \param[in] standard Its
     *            standard monomials, increasing. \param[in] stop A flag that stops the construction, polled at each
     *            border monomial; none by default. \throws algebraical::stopped when `stop` is set.
     */
    constexpr quotient(std::span<const mpolynomial<F>> basis,
                       std::vector<monomial>           standard,
                       stop_flag                       stop = nullptr)
      : order_ {basis.front().order()}
        , modulus_ {prime_of(basis.front())}
        , standard_ {std::move(standard)}
    {
      std::vector<monomial> leads;
      for (const mpolynomial<F>& g : basis) {
        const std::span<const std::uint64_t> x {g.leading_exponents()};
        leads.emplace_back(x.begin(), x.end());
      }
      for (const monomial& b : standard_) {
        for (std::size_t v {0}; v < b.size(); ++v) {
          monomial m {times(b, v)};
          if (!find(order_, standard_, m).has_value()) {
            border_.push_back(std::move(m));
          }
        }
      }
      std::ranges::sort(border_, [this](const monomial& a, const monomial& b) { return before(order_, a, b); });
      border_.erase(std::ranges::unique(border_).begin(), border_.end());
      const std::size_t dimension {standard_.size()};
      forms_.reserve(border_.size());
      for (const monomial& m : border_) {
        throw_if_stopped(stop);
        std::vector<value>    form(dimension, value {});
        const std::size_t     k                     {divisor(leads, m).value_or(0)};
        const mpolynomial<F>& g                     {basis[k]};
        if (std::ranges::equal(leads[k], m)) { // m − g, its tail negated
          for (std::size_t t {1}; t < g.term_count(); ++t) {
            form[find(order_, standard_, g.exponents(t)).value_or(0)] = negated(g.coefficient(t));
          }
        }
        else { // m = x_v · m', m' a smaller border monomial: the form of x_v times that of m'
          std::size_t                v {0};
          std::optional<std::size_t> smaller;
          while (!smaller.has_value()) {
            if (m[v] > leads[k][v]) {
              monomial lower {m};
              --lower[v];
              smaller = find(order_, border_, lower);
            }
            if (!smaller.has_value()) {
              ++v;
            }
          }
          const std::vector<value>& inner {forms_[*smaller]};
          for (std::size_t c {0}; c < dimension; ++c) {
            if (inner[c] != value {}) {
              accumulate(form, inner[c], times(standard_[c], v));
            }
          }
        }
        forms_.push_back(std::move(form));
      }
    }

    //! \brief The dimension `D`. \return It.
    [[nodiscard]] constexpr std::size_t dimension() const noexcept
    {
      return standard_.size();
    }

    //! \brief The standard monomials, increasing. \return Them.
    [[nodiscard]] constexpr std::span<const monomial> standard() const noexcept
    {
      return standard_;
    }

    //! \brief The prime (2 over the rationals, unused). \return It.
    [[nodiscard]] constexpr const ntheory::detail::modulus64& modulus() const noexcept
    {
      return modulus_;
    }

    /*!
     * \brief `form += c · NF(m)`, `m` standard or of the border.
     * \param[in,out] form The vector. \param[in] c The factor. \param[in] m The monomial.
     */
    constexpr void accumulate(std::vector<value>&            form,
                              const value&                   c,
                              std::span<const std::uint64_t> m) const
    {
      const std::optional<std::size_t> at {find(order_, standard_, m)};
      if (at.has_value()) {
        form[*at] = add(form[*at], c);
      }
      else {
        const std::vector<value>& other {forms_[find(order_, border_, m).value_or(0)]};
        if constexpr (std::same_as<F, zmod>) {
          const shoup_factor f {shoup(c, modulus_)};
          for (std::size_t j {0}; j < form.size(); ++j) {
            if (other[j] != 0) {
              form[j] = add(form[j], shoup_mul(f, other[j], modulus_.value));
            }
          }
        }
        else {
          for (std::size_t j {0}; j < form.size(); ++j) {
            if (!other[j].is_zero()) {
              form[j] += c * other[j];
            }
          }
        }
      }
    }

    /*!
     * \brief The normal form of `x_v · m` from that of `m`.
     * \param[in] form `NF(m)`. \param[in] v The variable. \return `NF(x_v · m)`.
     */
    [[nodiscard]] constexpr std::vector<value> multiply(std::span<const value> form,
                                                        std::size_t            v) const
    {
      std::vector<value> out(form.size(), value {});
      for (std::size_t c {0}; c < form.size(); ++c) {
        if (form[c] != value {}) {
          accumulate(out, form[c], times(standard_[c], v));
        }
      }
      return out;
    }

    /*!
     * \brief A sum, modulo the prime for words. \param[in] a,b The terms. \return `a + b`.
     */
    [[nodiscard]] constexpr value add(const value& a,
                                      const value& b) const
    {
      if constexpr (std::same_as<F, zmod>) {
        const limb s {a + b};
        return s >= modulus_.value ? s - modulus_.value : s;
      }
      else {
        return a + b;
      }
    }

  private:

    //! \brief The prime of a polynomial modulo one, 2 otherwise. \param[in] g It. \return The prime.
    [[nodiscard]] static constexpr ntheory::detail::modulus64 prime_of(const mpolynomial<F>& g)
    {
      if constexpr (std::same_as<F, zmod>) {
        return ntheory::detail::modulus64 {g.context().limbs()[0]};
      }
      else {
        return ntheory::detail::modulus64 {2};
      }
    }

    //! \brief A coefficient negated, as an entry. \param[in] c It, nonzero. \return `−c`.
    [[nodiscard]] constexpr value negated(const F& c) const
    {
      if constexpr (std::same_as<F, zmod>) {
        return modulus_.value - c.value().limbs()[0];
      }
      else {
        return -c;
      }
    }

    monomial_order                  order_;    //!< The basis's order.
    ntheory::detail::modulus64      modulus_;  //!< The prime.
    std::vector<monomial>           standard_; //!< The standard monomials, increasing.
    std::vector<monomial>           border_;   //!< The border, increasing.
    std::vector<std::vector<value>> forms_;    //!< The border's normal forms.
  };

  /*!
   * \brief Whether leading monomials leave finitely many standard ones: a power of each variable among them.
   * \param[in] leads The leading monomials. \param[in] variables The variable count. \return Whether.
   */
  [[nodiscard]] constexpr bool zero_dimensional(std::span<const monomial> leads,
                                                std::size_t               variables)
  {
    std::vector<bool> powered(variables, false);
    for (const monomial& e : leads) {
      std::size_t count {0};
      std::size_t last  {0};
      for (std::size_t v {0}; v < variables; ++v) {
        if (e[v] != 0) {
          ++count;
          last = v;
        }
      }
      if (count == 1) {
        powered[last] = true;
      }
    }
    return std::ranges::all_of(powered, [](bool b) { return b; });
  }

  /*!
   * \brief The reduced Gröbner basis in another order of the ideal a reduced basis generates modulo a word prime, if
   *        zero-dimensional: the monomials taken in the new order (from 1, each kept one times each variable, none
   *        a new leading monomial divides), each normal form reduced by those kept (rows of an echelon form, each
   *        with its combination of the kept monomials); one that vanishes gives an element, the others are kept.
   * \param[in] basis The basis, reduced, nonempty, modulo a prime below `2^62`. \param[in] target The new order.
   * \param[in] bound The largest dimension of the quotient taken. \param[in] stop A flag that stops the change,
   *            polled at each monomial taken; none by default.
   * \return The basis, its elements sorted by leading monomial, the greatest first; nothing when the ideal is not
   *         zero-dimensional, or when the quotient's dimension passes `bound`.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::optional<std::vector<mpolynomial<zmod>>> change_order(
    std::span<const mpolynomial<zmod>> basis,
    monomial_order                     target,
    std::size_t                        bound,
    stop_flag                          stop = nullptr)
  {
    const mpolynomial<zmod>& front {basis.front()};
    const std::size_t        n     {front.variables()};
    const integer&           m     {front.context()};
    std::vector<monomial>    leads;
    for (const mpolynomial<zmod>& g : basis) {
      const std::span<const std::uint64_t> x {g.leading_exponents()};
      leads.emplace_back(x.begin(), x.end());
    }
    if (front.is_constant()) {
      return std::vector<mpolynomial<zmod>> {mpolynomial<zmod>::constant(front.one(), n, target)};
    }
    if (!zero_dimensional(leads, n)) {
      return std::nullopt;
    }
    std::optional<std::vector<monomial>> standard {staircase(leads, n, front.order(), bound)};
    if (!standard.has_value()) {
      return std::nullopt;
    }
    const quotient<zmod> q         {basis, std::move(standard).value(), stop};
    const std::size_t    dimension {q.dimension()};
    const limb           p         {q.modulus().value};
    struct row
    {
      std::size_t       pivot;       //!< Its first nonzero entry, 1.
      std::vector<limb> entries;     //!< The reduced normal form.
      std::vector<limb> combination; //!< Over the kept monomials, the combination it is.
    };
    struct candidate
    {
      monomial    exponents; //!< The monomial.
      std::size_t parent;    //!< The kept monomial it is a variable times.
      std::size_t variable;  //!< The variable.
    };
    std::vector<monomial>          kept;     // the kept monomials
    std::vector<std::vector<limb>> forms;    // their normal forms
    std::vector<row>               rows;
    std::vector<monomial>          new_leads;
    std::vector<mpolynomial<zmod>> out;
    std::vector<candidate>         pending;
    bool                           first {true};
    while (first || !pending.empty()) {
      throw_if_stopped(stop);
      monomial          x;
      std::vector<limb> form;
      if (first) {
        x = monomial(n, 0);
        form.assign(dimension, 0);
        form[0] = 1; // 1 is the least standard monomial
        first   = false;
      }
      else {
        std::size_t least {0};
        for (std::size_t k {1}; k < pending.size(); ++k) {
          if (before(target, pending[k].exponents, pending[least].exponents)) {
            least = k;
          }
        }
        candidate c {std::move(pending[least])};
        pending.erase(pending.begin() + static_cast<std::ptrdiff_t>(least));
        if (divisor(new_leads, c.exponents).has_value()) {
          continue;
        }
        x    = std::move(c.exponents);
        form = q.multiply(forms[c.parent], c.variable);
      }
      std::vector<limb> reduced     {form};
      std::vector<limb> combination (kept.size() + 1, 0);
      for (const row& r : rows) {
        const limb c {reduced[r.pivot]};
        if (c != 0) {
          const shoup_factor f {shoup(p - c, q.modulus())};
          for (std::size_t j {r.pivot}; j < dimension; ++j) {
            if (r.entries[j] != 0) {
              reduced[j] = q.add(reduced[j], shoup_mul(f, r.entries[j], p));
            }
          }
          for (std::size_t j {0}; j < r.combination.size(); ++j) {
            if (r.combination[j] != 0) {
              combination[j] = q.add(combination[j], shoup_mul(f, r.combination[j], p));
            }
          }
        }
      }
      const auto nonzero {std::ranges::find_if(reduced, [](limb e) { return e != 0; })};
      if (nonzero == reduced.end()) { // x + Σ combination · kept lies in the ideal
        std::vector<monomial_term<zmod>> terms {{.exponents = x, .coefficient = zmod {integer {1}, m}}};
        for (std::size_t j {0}; j < kept.size(); ++j) {
          if (combination[j] != 0) {
            terms.push_back({.exponents = kept[j], .coefficient = zmod {integer {combination[j]}, m}});
          }
        }
        out.push_back(mpolynomial<zmod>::from_terms(n, terms, m, target));
        new_leads.push_back(std::move(x));
      }
      else {
        const std::size_t  pivot   {static_cast<std::size_t>(nonzero - reduced.begin())};
        const limb         inverse {word_inverse(*nonzero, p)};
        const shoup_factor f       {shoup(inverse, q.modulus())};
        combination[kept.size()] = 1;
        for (limb& e : reduced) {
          e = shoup_mul(f, e, p);
        }
        for (limb& e : combination) {
          e = shoup_mul(f, e, p);
        }
        rows.push_back({.pivot = pivot, .entries = std::move(reduced), .combination = std::move(combination)});
        for (std::size_t v {0}; v < n; ++v) {
          monomial   next  {times(x, v)};
          const bool known {std::ranges::any_of(pending, [&next](const candidate& c) { return c.exponents == next; })};
          if (!known) {
            pending.push_back({.exponents = std::move(next), .parent = kept.size(), .variable = v});
          }
        }
        kept.push_back(std::move(x));
        forms.push_back(std::move(form));
      }
    }
    std::ranges::reverse(out); // found in increasing order
    return out;
  }
} // namespace algebraical::detail::fglm

#endif // ALGEBRAICAL_POLY_FGLM_HPP
