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
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/functions.hpp"
#include "../ntheory/multimodular.hpp"
#include "../rational/value.hpp"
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

  namespace detail {

    //! \brief How many steps of \ref reduces_to_zero go between two removals of the content.
    inline constexpr std::size_t content_period {8};

    /*!
     * \brief The fraction `a/b` congruent to a residue, `|a|` and `b` at most a bound, if any (Wang's rational
     *        reconstruction: the extended Euclidean algorithm on the modulus and the residue, stopped at the first
     *        remainder within the bound; unique when `2 · bound² < m`).
     * \param[in] v The residue, in `[0, m)`. \param[in] m The modulus. \param[in] bound The bound.
     * \return The fraction, or nothing.
     */
    [[nodiscard]] constexpr std::optional<rational> rational_reconstruction(const integer& v,
                                                                            const integer& m,
                                                                            const integer& bound)
    {
      integer r0 {m};
      integer r1 {v};
      integer t0 {0};
      integer t1 {1};
      while (r1 > bound) {
        const integer q {r0 / r1};
        r0 -= q * r1;
        std::swap(r0, r1);
        t0 -= q * t1;
        std::swap(t0, t1);
      }
      if (abs(t1) > bound || gcd(r1, t1) != integer {1}) {
        return std::nullopt;
      }
      return rational {std::move(r1), std::move(t1)};
    }

    //! \brief Whether a polynomial is homogeneous: its terms of one total degree. \param[in] f It. \return Whether.
    template <class R>
    [[nodiscard]] constexpr bool homogeneous(const mpolynomial<R>& f)
    {
      bool same {true};
      for (std::size_t k {1}; k < f.term_count() && same; ++k) {
        same = total_degree_of(f.exponents(k)) == total_degree_of(f.exponents(0));
      }
      return same;
    }

    /*!
     * \brief A basis's images modulo primes, combined by the Chinese remainder theorem: each element's terms, the
     *        order's, greatest first, their values modulo the primes' product.
     */
    struct combined_basis
    {
      std::vector<std::vector<monomial_term<integer>>> elements; //!< The elements' terms.
      integer                                          product;  //!< The primes' product.
    };

    /*!
     * \brief One more image combined, of the same leading monomials: a term missing on either side counts as zero.
     * \param[in,out] terms An element's terms. \param[in] image Its image modulo the prime. \param[in] product The
     *            primes before. \param[in] inverse `product^−1 mod p`. \param[in] modulus The prime.
     */
    constexpr void combine_image(std::vector<monomial_term<integer>>& terms,
                                 const mpolynomial<zmod>&             image,
                                 const integer&                       product,
                                 limb                                 inverse,
                                 const ntheory::detail::modulus64&    modulus)
    {
      std::vector<monomial_term<integer>> out;
      out.reserve(terms.size() + image.term_count());
      std::size_t i {0};
      std::size_t j {0};
      while (i < terms.size() || j < image.term_count()) {
        std::strong_ordering side {std::strong_ordering::less};
        if (j == image.term_count()) {
          side = std::strong_ordering::greater;
        }
        else if (i < terms.size()) {
          side = compare_monomials(image.order(), terms[i].exponents, total_degree_of(terms[i].exponents),
                                   image.exponents(j), total_degree_of(image.exponents(j)));
        }
        if (side == std::strong_ordering::greater) {
          garner_step(terms[i].coefficient, product, inverse, 0, modulus);
          out.push_back(std::move(terms[i]));
          ++i;
        }
        else {
          integer value {};
          if (side == std::strong_ordering::equal) {
            value = std::move(terms[i].coefficient);
            ++i;
          }
          garner_step(value, product, inverse, image.coefficient(j).value().limbs()[0], modulus);
          const std::span<const std::uint64_t> x {image.exponents(j)};
          out.push_back({.exponents = std::vector<std::uint64_t>(x.begin(), x.end()), .coefficient = std::move(value)});
          ++j;
        }
      }
      terms = std::move(out);
    }

    /*!
     * \brief An element over the rationals from its values modulo the product, if each reconstructs: a value times
     *        the denominators' lcm so far, when small, else by \ref rational_reconstruction.
     * \param[in] terms The element's terms. \param[in] product The modulus. \param[in] bound `⌊√(product/2)⌋`.
     * \param[in] like A polynomial of the variables and order. \return The element, or nothing.
     */
    [[nodiscard]] constexpr std::optional<mpolynomial<rational>> reconstruct_element(
      std::span<const monomial_term<integer>> terms,
      const integer&                          product,
      const integer&                          bound,
      const mpolynomial<rational>&            like)
    {
      integer                               denominator {1};
      std::vector<monomial_term<rational>>  out;
      for (const monomial_term<integer>& t : terms) {
        integer scaled {(t.coefficient * denominator) % product};
        balance(scaled, product);
        std::optional<rational> c;
        if (abs(scaled) <= bound) {
          c = rational {std::move(scaled), denominator};
        }
        else {
          c = rational_reconstruction(t.coefficient, product, bound);
          if (!c.has_value()) {
            return std::nullopt;
          }
          denominator = lcm(denominator, c->denominator());
        }
        out.push_back({.exponents = t.exponents, .coefficient = std::move(*c)}); // a zero goes in from_terms
      }
      return mpolynomial<rational>::from_terms(like.variables(), out, {}, like.order());
    }

    /*!
     * \brief A polynomial over the rationals times the lcm of its denominators: one over the integers.
     * \param[in] f The polynomial. \return The multiple.
     */
    [[nodiscard]] constexpr mpolynomial<integer> integral(const mpolynomial<rational>& f)
    {
      integer denominator {1};
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        denominator = lcm(denominator, f.coefficient(k).denominator());
      }
      std::vector<monomial_term<integer>> terms;
      terms.reserve(f.term_count());
      for (std::size_t k {0}; k < f.term_count(); ++k) {
        const std::span<const std::uint64_t> x {f.exponents(k)};
        terms.push_back({.exponents   = std::vector<std::uint64_t>(x.begin(), x.end()),
                         .coefficient = f.coefficient(k).numerator() * (denominator / f.coefficient(k).denominator())});
      }
      return mpolynomial<integer>::from_terms(f.variables(), terms, {}, f.order());
    }

    /*!
     * \brief Whether a polynomial over the integers reduces to zero by a list, over the rationals: each step scales it
     *        so that the leading term cancels within the integers, and its content goes now and then (the
     *        denominators of a reduction over the rationals, and their GCDs, spared).
     * \param[in] h The polynomial. \param[in] basis The list, nonzero. \return Whether.
     */
    [[nodiscard]] constexpr bool reduces_to_zero(mpolynomial<integer>                    h,
                                                 std::span<const mpolynomial<integer>>   basis)
    {
      std::size_t steps     {0};
      bool        reducible {true};
      while (!h.is_zero() && reducible) {
        std::size_t k {0};
        while (k < basis.size() && !monomial_divides(basis[k].leading_exponents(), h.leading_exponents())) {
          ++k;
        }
        reducible = k < basis.size();
        if (reducible) {
          const mpolynomial<integer>&      g     {basis[k]};
          const integer                    d     {gcd(g.leading_coefficient(), h.leading_coefficient())};
          const integer                    c     {h.leading_coefficient() / d};
          const std::vector<std::uint64_t> shift {monomial_quotient(g.leading_exponents(), h.leading_exponents())};
          if (g.leading_coefficient() != d) {
            h *= g.leading_coefficient() / d;
          }
          h.subtract_multiple(c, shift, g);
          ++steps;
          if (steps % content_period == 0 && !h.is_zero()) {
            integer content {};
            for (std::size_t j {0}; j < h.term_count() && content != integer {1}; ++j) {
              content = gcd(content, h.coefficient(j));
            }
            if (content != integer {1}) {
              std::vector<monomial_term<integer>> terms;
              for (std::size_t j {0}; j < h.term_count(); ++j) {
                const std::span<const std::uint64_t> x {h.exponents(j)};
                terms.push_back({.exponents = std::vector<std::uint64_t>(x.begin(), x.end()), .coefficient = h.coefficient(j) / content});
              }
              h = mpolynomial<integer>::from_terms(h.variables(), terms, {}, h.order());
            }
          }
        }
      }
      return reducible;
    }

    /*!
     * \brief Whether a reduced basis over the rationals is the ideal's, given that its leading monomials are those of
     *        the ideal's basis modulo one prime: the generators reduce to zero by it (the ideal within its span), and
     *        so do its S-polynomials (a Gröbner basis), those Gebauer and Möller's criteria keep; all by
     *        \ref reduces_to_zero, over the integers. For homogeneous generators this proves it: in each degree `d`,
     *        the dimension of the ideal's part is at least that of its image modulo the prime (a rank over `Q`
     *        against one modulo `p`), the number of monomials of degree `d` the leading monomials divide, the
     *        dimension of the basis's span there.
     * \param[in] basis The basis, reduced. \param[in] generators The generators. \return Whether.
     */
    [[nodiscard]] constexpr bool certified(std::span<const mpolynomial<rational>> basis,
                                           std::span<const mpolynomial<rational>> generators)
    {
      std::vector<mpolynomial<integer>> scaled;
      scaled.reserve(basis.size());
      for (const mpolynomial<rational>& g : basis) {
        scaled.push_back(integral(g));
      }
      bool holds {true};
      for (std::size_t k {0}; k < generators.size() && holds; ++k) {
        holds = reduces_to_zero(integral(generators[k]), scaled);
      }
      std::vector<std::span<const std::uint64_t>> leads;
      std::vector<bool>                           active;
      std::vector<critical_pair>                  pairs;
      for (const mpolynomial<integer>& g : scaled) {
        pair_update(leads, active, pairs, g.leading_exponents());
        leads.push_back(g.leading_exponents());
      }
      for (std::size_t k {0}; k < pairs.size() && holds; ++k) {
        const mpolynomial<integer>& f {scaled[pairs[k].first]};
        const mpolynomial<integer>& g {scaled[pairs[k].second]};
        const integer               d {gcd(f.leading_coefficient(), g.leading_coefficient())};
        mpolynomial<integer>        s {f.variables(), {}, f.order()};
        s.subtract_multiple(-(g.leading_coefficient() / d), monomial_quotient(f.leading_exponents(), pairs[k].lcm), f);
        s.subtract_multiple(f.leading_coefficient() / d, monomial_quotient(g.leading_exponents(), pairs[k].lcm), g);
        holds = reduces_to_zero(std::move(s), scaled);
      }
      return holds;
    }

    /*!
     * \brief The reduced Gröbner basis over the rationals of homogeneous generators, in a graded order, by the
     *        multimodular method: F4's bases modulo the primes below `2^62`, combined while their leading monomials
     *        agree (on a change, the majority wins: unlucky primes are finitely many), reconstructed, and returned
     *        once a reconstruction repeats and \ref certified proves it.
     * \param[in] generators The polynomials, nonzero, homogeneous, of one variable count and graded order.
     * \return The basis.
     */
    [[nodiscard]] constexpr std::vector<mpolynomial<rational>> homogeneous_modular_basis(
      std::span<const mpolynomial<rational>> generators)
    {
      const mpolynomial<rational>&       front {generators.front()};
      std::vector<std::vector<integer>>  values; // the generators times their denominators' lcm
      for (const mpolynomial<rational>& f : generators) {
        integer denominator {1};
        for (std::size_t k {0}; k < f.term_count(); ++k) {
          denominator = lcm(denominator, f.coefficient(k).denominator());
        }
        std::vector<integer> v;
        v.reserve(f.term_count());
        for (std::size_t k {0}; k < f.term_count(); ++k) {
          v.push_back(f.coefficient(k).numerator() * (denominator / f.coefficient(k).denominator()));
        }
        values.push_back(std::move(v));
      }
      combined_basis                                    sum      {.elements = {}, .product = integer {1}};
      std::size_t                                       agree    {0};
      std::size_t                                       disagree {0};
      std::optional<std::vector<mpolynomial<rational>>> last;
      limb                                              prime    {word_prime_start + 1};
      std::optional<std::vector<mpolynomial<rational>>> found;
      while (!found.has_value()) {
        prime = word_prime_below(prime);
        const integer                  m      {prime};
        bool                           usable {true};
        std::vector<mpolynomial<zmod>> images;
        for (std::size_t g {0}; g < generators.size() && usable; ++g) {
          usable = word_residue(values[g].front(), prime) != 0; // the leading coefficient survives
          std::vector<monomial_term<zmod>> terms;
          for (std::size_t k {0}; k < values[g].size(); ++k) {
            const std::span<const std::uint64_t> x {generators[g].exponents(k)};
            terms.push_back({.exponents   = std::vector<std::uint64_t>(x.begin(), x.end()),
                             .coefficient = zmod {values[g][k], m}});
          }
          images.push_back(mpolynomial<zmod>::from_terms(front.variables(), terms, m, front.order()));
        }
        if (!usable) {
          continue;
        }
        const std::vector<mpolynomial<zmod>> image {f4::basis(images)};
        bool                                 same  {image.size() == sum.elements.size()};
        for (std::size_t k {0}; k < image.size() && same; ++k) {
          same = std::ranges::equal(image[k].leading_exponents(), sum.elements[k].front().exponents);
        }
        if (!same) {
          ++disagree;
          if (agree >= disagree) {
            continue;
          }
          sum      = {.elements = std::vector<std::vector<monomial_term<integer>>>(image.size()), .product = integer {1}};
          agree    = 0;
          disagree = 0;
          last.reset();
        }
        const ntheory::detail::modulus64 modulus {prime};
        const limb                       inverse {word_inverse(ntheory::detail::residue(sum.product, prime), prime)};
        for (std::size_t k {0}; k < image.size(); ++k) {
          combine_image(sum.elements[k], image[k], sum.product, inverse, modulus);
        }
        sum.product *= m;
        ++agree;
        const integer                      bound {isqrt(sum.product >> 1U)};
        std::vector<mpolynomial<rational>> candidate;
        bool                               whole {true};
        for (std::size_t k {0}; k < sum.elements.size() && whole; ++k) {
          std::optional<mpolynomial<rational>> g {reconstruct_element(sum.elements[k], sum.product, bound, front)};
          whole = g.has_value();
          if (whole) {
            candidate.push_back(std::move(*g));
          }
        }
        if (!whole) {
          last.reset();
        }
        else if (last == candidate && certified(candidate, generators)) {
          found = std::move(candidate);
        }
        else {
          last = std::move(candidate);
        }
      }
      return std::move(found).value();
    }

    /*!
     * \brief The reduced Gröbner basis over the rationals by the multimodular method (\ref homogeneous_modular_basis):
     *        of the generators when homogeneous; else, in grevlex, of their homogenizations by a last variable `h`
     *        (grevlex's least: a homogenization's leading monomial is the polynomial's), dehomogenized (a Gröbner
     *        basis of the generators) and reduced.
     * \param[in] generators The polynomials, homogeneous or in grevlex, of one variable count and graded order.
     * \return The basis.
     */
    [[nodiscard]] constexpr std::vector<mpolynomial<rational>> modular_basis(std::span<const mpolynomial<rational>> generators)
    {
      std::vector<mpolynomial<rational>> nonzero;
      bool                               all_homogeneous {true};
      for (const mpolynomial<rational>& f : generators) {
        if (!f.is_zero()) {
          nonzero.push_back(f);
          all_homogeneous = all_homogeneous && homogeneous(f);
        }
      }
      if (nonzero.empty()) {
        return {};
      }
      if (all_homogeneous) {
        return homogeneous_modular_basis(nonzero);
      }
      const std::size_t                  n {nonzero.front().variables()};
      std::vector<mpolynomial<rational>> lifted;
      for (const mpolynomial<rational>& f : nonzero) {
        const std::uint64_t                  d {total_degree_of(f.leading_exponents())};
        std::vector<monomial_term<rational>> terms;
        for (std::size_t k {0}; k < f.term_count(); ++k) {
          const std::span<const std::uint64_t> x {f.exponents(k)};
          std::vector<std::uint64_t>           e (x.begin(), x.end());
          e.push_back(d - total_degree_of(x));
          terms.push_back({.exponents = std::move(e), .coefficient = f.coefficient(k)});
        }
        lifted.push_back(mpolynomial<rational>::from_terms(n + 1, terms, {}, monomial_order::grevlex));
      }
      std::vector<mpolynomial<rational>> lowered;
      for (const mpolynomial<rational>& g : homogeneous_modular_basis(lifted)) {
        std::vector<monomial_term<rational>> terms;
        for (std::size_t k {0}; k < g.term_count(); ++k) {
          const std::span<const std::uint64_t> x {g.exponents(k)};
          terms.push_back({.exponents = std::vector<std::uint64_t>(x.begin(), x.end() - 1), .coefficient = g.coefficient(k)});
        }
        lowered.push_back(mpolynomial<rational>::from_terms(n, terms, {}, monomial_order::grevlex));
      }
      // The reduced basis: those led by no other's leading monomial (distinct: the basis upstairs is reduced), each
      // reduced by the others.
      std::vector<mpolynomial<rational>> minimal;
      for (std::size_t k {0}; k < lowered.size(); ++k) {
        bool kept {true};
        for (std::size_t j {0}; j < lowered.size() && kept; ++j) {
          kept = j == k || !monomial_divides(lowered[j].leading_exponents(), lowered[k].leading_exponents());
        }
        if (kept) {
          minimal.push_back(lowered[k]);
        }
      }
      std::vector<mpolynomial<rational>> out;
      for (std::size_t k {0}; k < minimal.size(); ++k) {
        std::vector<bool> others(minimal.size(), true);
        others[k] = false;
        out.push_back(reduce_by<rational>(minimal[k], minimal, others));
      }
      std::ranges::sort(out, [](const mpolynomial<rational>& a, const mpolynomial<rational>& b) {
                          return compare_monomials(a.order(), a.leading_exponents(), total_degree_of(a.leading_exponents()),
                                                   b.leading_exponents(), total_degree_of(b.leading_exponents())) == std::strong_ordering::greater;
                        });
      return out;
    }
  } // namespace detail

  /*!
   * \brief The reduced Gröbner basis of the ideal that polynomials generate, in the order they carry: unique for the
   *        ideal and the order, its elements monic, none of their terms divisible by another's leading monomial,
   *        sorted by leading monomial, the greatest first. Empty for the zero ideal, `{1}` for the whole ring. In a
   *        graded order modulo a prime below `2^62` by Faugère's F4 (\ref f4.hpp); over Q, in grevlex or for
   *        homogeneous generators in grlex, by the multimodular method on F4's bases, its result proven
   *        (\ref algebraical::detail::modular_basis "modular_basis"); otherwise by Buchberger's algorithm with Gebauer and Möller's criteria and
   *        the normal strategy (in lex, F4's selection by degree runs against the order: cyclic-5 modulo 32003 takes
   *        3.6 s by Buchberger's, over a minute by F4).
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
    if constexpr (std::same_as<R, rational>) {
      if (!generators.empty() && generators.front().order() != monomial_order::lex &&
          (generators.front().order() == monomial_order::grevlex ||
           std::ranges::all_of(generators, [](const mpolynomial<R>& f) { return detail::homogeneous(f); }))) {
        return detail::modular_basis(generators);
      }
    }
    return detail::buchberger_basis<R>(generators);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_GROEBNER_HPP
