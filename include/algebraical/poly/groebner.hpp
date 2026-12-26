/*!
 * \file algebraical/poly/groebner.hpp
 * \brief Gröbner bases of ideals of \ref algebraical::mpolynomial "polynomials in several variables" over a field (the
 *        rationals, a prime field), in the order the polynomials carry, and normal forms.
 *
 *        Its one key idea: Buchberger's algorithm, which adds the remainder of each S-polynomial (the combination of
 *        two basis elements that cancels their leading terms) until all reduce to zero, spends most of its time on
 *        pairs that reduce to zero anyway; Gebauer and Möller's criteria discard most of them in advance, using only
 *        the leading monomials (two coprime leading monomials, or a third element whose leading monomial divides the
 *        pair's least common multiple), and the normal strategy takes the pair of least lcm first.
 */
#ifndef ALGEBRAICAL_POLY_GROEBNER_HPP
#define ALGEBRAICAL_POLY_GROEBNER_HPP

#include <algorithm>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "f4.hpp"
#include "multivariate.hpp"

namespace algebraical {

  namespace detail {

    /*!
     * \brief The remainder of a polynomial by some elements of a list: while a leading monomial of theirs divides the
     *        current leading monomial, it is cancelled; otherwise the leading term goes to the remainder.
     * \param[in] f The polynomial. \param[in] basis The list. \param[in] used Which of them, each nonzero,
     *        reduce, one flag each. \return The remainder, none of whose terms a used leading monomial divides.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> reduce_by(const mpolynomial<R>&           f,
                                                     std::span<const mpolynomial<R>> basis,
                                                     const std::vector<bool>&        used)
    {
      mpolynomial<R>                   p {f};
      std::vector<monomial_term<R>>    rest;
      while (!p.is_zero()) {
        const std::span<const std::uint64_t> lead      {p.leading_exponents()};
        bool                                 cancelled {false};
        for (std::size_t k {0}; k < basis.size() && !cancelled; ++k) {
          const mpolynomial<R>& g {basis[k]};
          if (used[k] && monomial_divides(g.leading_exponents(), lead)) {
            const R c {p.leading_coefficient() / g.leading_coefficient()};
            p.subtract_multiple(c, monomial_quotient(g.leading_exponents(), lead), g);
            cancelled = true;
          }
        }
        if (!cancelled) {
          rest.push_back(p.take_leading());
        }
      }
      return mpolynomial<R>::from_terms(f.variables(), rest, f.context(), f.order());
    }

    //! \brief A polynomial divided by its leading coefficient. \param[in] p The polynomial, nonzero. \return It.
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> monic(const mpolynomial<R>& p)
    {
      return p * (p.one() / p.leading_coefficient());
    }

    /*!
     * \brief \ref pair_update when `h` joins the basis, then `h` appended.
     * \param[in,out] basis The elements. \param[in,out] active Which still reduce and pair.
     * \param[in,out] pairs The pending pairs. \param[in] h The new element, monic, reduced by the active ones.
     */
    template <class R>
    constexpr void gebauer_moller(std::vector<mpolynomial<R>>& basis,
                                  std::vector<bool>&           active,
                                  std::vector<critical_pair>&  pairs,
                                  mpolynomial<R>               h)
    {
      std::vector<std::span<const std::uint64_t>> leads;
      leads.reserve(basis.size());
      for (const mpolynomial<R>& g : basis) {
        leads.push_back(g.leading_exponents());
      }
      pair_update(leads, active, pairs, h.leading_exponents());
      basis.push_back(std::move(h));
    }

    /*!
     * \brief The S-polynomial of two monic elements: each multiplied up to the lcm of their leading monomials, the
     *        difference, whose leading terms cancel.
     * \param[in] f,g The elements. \param[in] lcm The lcm. \return It.
     */
    template <class R>
    [[nodiscard]] constexpr mpolynomial<R> s_polynomial(const mpolynomial<R>&          f,
                                                        const mpolynomial<R>&          g,
                                                        std::span<const std::uint64_t> lcm)
    {
      mpolynomial<R> out {f.variables(), f.context(), f.order()};
      out.subtract_multiple(-f.one(), monomial_quotient(f.leading_exponents(), lcm), f);
      out.subtract_multiple(f.one(), monomial_quotient(g.leading_exponents(), lcm), g);
      return out;
    }
  } // namespace detail

  /*!
   * \brief The normal form of a polynomial with respect to a list: the remainder of the multivariate division, none
   *        of whose terms any leading monomial of the list divides (the list's elements tried in turn). For a Gröbner
   *        basis it is unique, and zero exactly when the polynomial lies in the ideal.
   * \param[in] f The polynomial. \param[in] basis The list, of the same field, variables and order; zeros are skipped.
   * \return The remainder.
   * \throws std::domain_error when they differ, or over `Z/nZ` when a leading coefficient is not a unit.
   */
  template <class R>
  requires field<R>
  [[nodiscard]] constexpr mpolynomial<R> normal_form(const mpolynomial<R>&           f,
                                                     std::span<const mpolynomial<R>> basis)
  {
    std::vector<bool> used;
    for (const mpolynomial<R>& g : basis) {
      static_cast<void>(f + g); // the same field, variables and order
      used.push_back(!g.is_zero());
    }
    return detail::reduce_by(f, basis, used);
  }

  namespace detail {

    /*!
     * \brief The reduced Gröbner basis by Buchberger's algorithm with Gebauer and Möller's criteria and the normal
     *        strategy (see \ref algebraical::groebner_basis "groebner_basis").
     * \param[in] generators The polynomials, checked alike. \return The basis.
     * \throws std::domain_error over `Z/nZ` when the modulus meets a zero divisor.
     */
    template <class R>
    [[nodiscard]] constexpr std::vector<mpolynomial<R>> buchberger_basis(std::span<const mpolynomial<R>> generators)
    {
      std::vector<mpolynomial<R>>         basis;
      std::vector<bool>                   active;
      std::vector<detail::critical_pair>  pairs;
      for (const mpolynomial<R>& f : generators) {
        const mpolynomial<R> h {detail::reduce_by<R>(f, basis, active)};
        if (!h.is_zero()) {
          detail::gebauer_moller(basis, active, pairs, detail::monic(h));
        }
      }
      while (!pairs.empty()) {
        // The normal strategy: the pair of least lcm in the order.
        std::size_t best {0};
        for (std::size_t k {1}; k < pairs.size(); ++k) {
          if (detail::compare_monomials(basis.front().order(), pairs[k].lcm, pairs[k].degree, pairs[best].lcm,
                                        pairs[best].degree) == std::strong_ordering::less) {
            best = k;
          }
        }
        const detail::critical_pair pair {std::move(pairs[best])};
        pairs.erase(pairs.begin() + static_cast<std::ptrdiff_t>(best));
        const mpolynomial<R> h           {detail::reduce_by<R>(
                                            detail::s_polynomial(basis[pair.first], basis[pair.second], pair.lcm), basis, active)};
        if (!h.is_zero()) {
          detail::gebauer_moller(basis, active, pairs, detail::monic(h));
        }
      }
      // The reduced basis: the active elements (no leading monomial of one divides another's), each reduced by the
      // others.
      std::vector<mpolynomial<R>> minimal;
      for (std::size_t k {0}; k < basis.size(); ++k) {
        if (active[k]) {
          minimal.push_back(std::move(basis[k]));
        }
      }
      std::vector<mpolynomial<R>> out;
      for (std::size_t k {0}; k < minimal.size(); ++k) {
        std::vector<bool> others(minimal.size(), true);
        others[k] = false;
        out.push_back(detail::reduce_by<R>(minimal[k], minimal, others));
      }
      std::ranges::sort(out, [](const mpolynomial<R>& a, const mpolynomial<R>& b) {
                          return detail::compare_monomials(a.order(), a.leading_exponents(), detail::total_degree_of(a.leading_exponents()),
                                                           b.leading_exponents(),
                                                           detail::total_degree_of(b.leading_exponents())) == std::strong_ordering::greater;
                        });
      return out;
    }
  } // namespace detail

  /*!
   * \brief The reduced Gröbner basis of the ideal that polynomials generate, in the order they carry: unique for the
   *        ideal and the order, its elements monic, none of their terms divisible by another's leading monomial,
   *        sorted by leading monomial, the greatest first. Empty for the zero ideal, `{1}` for the whole ring. In a
   *        graded order modulo a prime below `2^62` by Faugère's F4 (\ref f4.hpp); otherwise by Buchberger's
   *        algorithm with Gebauer and Möller's criteria and the normal strategy (in lex, F4's selection by degree
   *        runs against the order: cyclic-5 modulo 32003 takes 3.6 s by Buchberger's, over a minute by F4).
   * \param[in] generators The polynomials, of the same field, variables and order.
   * \return The basis.
   * \throws std::domain_error when they differ, or over `Z/nZ` when the modulus meets a zero divisor.
   */
  template <class R>
  requires field<R>
  [[nodiscard]] constexpr std::vector<mpolynomial<R>> groebner_basis(std::span<const mpolynomial<R>> generators)
  {
    for (const mpolynomial<R>& f : generators) {
      static_cast<void>(generators.front() + f); // the same field, variables and order
    }
    if constexpr (std::same_as<R, zmod>) {
      if (!generators.empty() && generators.front().order() != monomial_order::lex &&
          detail::f4::word_prime(generators.front().context())) {
        return detail::f4::basis(generators);
      }
    }
    return detail::buchberger_basis<R>(generators);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_GROEBNER_HPP
