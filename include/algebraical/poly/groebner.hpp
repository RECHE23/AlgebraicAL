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
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "../field/ring.hpp"
#include "multivariate.hpp"

namespace algebraical {

  namespace detail {

    //! \brief Whether a monomial divides another. \param[in] a,b The exponents. \return Whether `a | b`.
    [[nodiscard]] constexpr bool monomial_divides(std::span<const std::uint64_t> a,
                                                  std::span<const std::uint64_t> b) noexcept
    {
      for (std::size_t v {0}; v < a.size(); ++v) {
        if (a[v] > b[v]) {
          return false;
        }
      }
      return true;
    }

    //! \brief Whether two monomials share no variable. \param[in] a,b The exponents. \return Whether coprime.
    [[nodiscard]] constexpr bool monomials_coprime(std::span<const std::uint64_t> a,
                                                   std::span<const std::uint64_t> b) noexcept
    {
      for (std::size_t v {0}; v < a.size(); ++v) {
        if (a[v] != 0 && b[v] != 0) {
          return false;
        }
      }
      return true;
    }

    //! \brief The least common multiple of two monomials. \param[in] a,b The exponents. \return It.
    [[nodiscard]] constexpr std::vector<std::uint64_t> monomial_lcm(std::span<const std::uint64_t> a,
                                                                    std::span<const std::uint64_t> b)
    {
      std::vector<std::uint64_t> out(a.size());
      for (std::size_t v {0}; v < a.size(); ++v) {
        out[v] = std::max(a[v], b[v]);
      }
      return out;
    }

    //! \brief The quotient of two monomials, the first dividing the second. \param[in] a,b The exponents.
    //! \return `b / a`.
    [[nodiscard]] constexpr std::vector<std::uint64_t> monomial_quotient(std::span<const std::uint64_t> a,
                                                                         std::span<const std::uint64_t> b)
    {
      std::vector<std::uint64_t> out(a.size());
      for (std::size_t v {0}; v < a.size(); ++v) {
        out[v] = b[v] - a[v];
      }
      return out;
    }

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

    //! \brief A pair of basis elements whose S-polynomial is pending, and the lcm of their leading monomials.
    struct critical_pair
    {
      std::size_t                first;  //!< The older element.
      std::size_t                second; //!< The newer.
      std::vector<std::uint64_t> lcm;    //!< The lcm of their leading monomials.
      std::uint64_t              degree; //!< Its total degree.
    };

    /*!
     * \brief Gebauer and Möller's update, as Becker and Weispfenning state it, when `h` joins the basis: of the new
     *        pairs `(g, h)`, those whose lcm another new pair's lcm divides are dropped, then those whose leading
     *        monomials are coprime (Buchberger's first criterion); of the old pairs, those whose lcm `lm(h)` divides
     *        strictly on both sides; and the elements whose leading monomial `lm(h)` divides stop reducing.
     * \param[in,out] basis The elements. \param[in,out] active Which still reduce and pair.
     * \param[in,out] pairs The pending pairs. \param[in] h The new element, monic, reduced by the active ones.
     */
    template <class R>
    constexpr void gebauer_moller(std::vector<mpolynomial<R>>& basis,
                                  std::vector<bool>&           active,
                                  std::vector<critical_pair>&  pairs,
                                  mpolynomial<R>               h)
    {
      const std::size_t                    index {basis.size()};
      const std::vector<std::uint64_t>     lead(h.leading_exponents().begin(), h.leading_exponents().end());
      std::vector<critical_pair>           fresh;
      for (std::size_t k {0}; k < index; ++k) {
        if (active[k]) {
          std::vector<std::uint64_t> l {monomial_lcm(lead, basis[k].leading_exponents())};
          const std::uint64_t        d {total_degree_of(l)};
          fresh.push_back({.first = k, .second = index, .lcm = std::move(l), .degree = d});
        }
      }
      // A new pair is dropped when another's lcm divides its own: of the ones not yet seen, or of those kept.
      std::vector<critical_pair> kept;
      for (std::size_t k {0}; k < fresh.size(); ++k) {
        const critical_pair& p         {fresh[k]};
        const bool           coprime   {monomials_coprime(lead, basis[p.first].leading_exponents())};
        bool                 redundant {false};
        for (std::size_t j {k + 1}; j < fresh.size() && !redundant; ++j) {
          redundant = monomial_divides(fresh[j].lcm, p.lcm);
        }
        for (std::size_t j {0}; j < kept.size() && !redundant; ++j) {
          redundant = monomial_divides(kept[j].lcm, p.lcm);
        }
        if (coprime || !redundant) {
          kept.push_back(p);
        }
      }
      std::vector<critical_pair> out;
      for (critical_pair& p : pairs) {
        const bool divisible {monomial_divides(lead, p.lcm)};
        if (!divisible || monomial_lcm(basis[p.first].leading_exponents(), lead) == p.lcm ||
            monomial_lcm(lead, basis[p.second].leading_exponents()) == p.lcm) {
          out.push_back(std::move(p));
        }
      }
      for (critical_pair& p : kept) {
        if (!monomials_coprime(lead, basis[p.first].leading_exponents())) {
          out.push_back(std::move(p));
        }
      }
      pairs = std::move(out);
      for (std::size_t k {0}; k < index; ++k) {
        if (active[k] && monomial_divides(lead, basis[k].leading_exponents())) {
          active[k] = false;
        }
      }
      basis.push_back(std::move(h));
      active.push_back(true);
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

  /*!
   * \brief The reduced Gröbner basis of the ideal that polynomials generate, in the order they carry, by Buchberger's
   *        algorithm with Gebauer and Möller's criteria and the normal strategy: unique for the ideal and the order,
   *        its elements monic, none of their terms divisible by another's leading monomial, sorted by leading
   *        monomial, the greatest first. Empty for the zero ideal, `{1}` for the whole ring.
   * \param[in] generators The polynomials, of the same field, variables and order.
   * \return The basis.
   * \throws std::domain_error when they differ, or over `Z/nZ` when the modulus meets a zero divisor.
   */
  template <class R>
  requires field<R>
  [[nodiscard]] constexpr std::vector<mpolynomial<R>> groebner_basis(std::span<const mpolynomial<R>> generators)
  {
    std::vector<mpolynomial<R>>         basis;
    std::vector<bool>                   active;
    std::vector<detail::critical_pair>  pairs;
    for (const mpolynomial<R>& f : generators) {
      static_cast<void>(generators.front() + f); // the same field, variables and order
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
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_GROEBNER_HPP
