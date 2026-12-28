/*!
 * \file algebraical/poly/prime_field.hpp
 * \brief The factorisation and the roots of a \ref algebraical::polynomial "polynomial" over `gf<P>`: its
 *        square-free decomposition, its factorisation into irreducibles, the irreducibility test and its roots, by
 *        the algorithms over `GF(p)` of \ref algebraical::zmod, on the same representatives; the results are read
 *        back over `gf<P>`, in the same order.
 */
#ifndef ALGEBRAICAL_POLY_PRIME_FIELD_HPP
#define ALGEBRAICAL_POLY_PRIME_FIELD_HPP

#include <cstdint>
#include <vector>

#include "../field/gf.hpp"
#include "../field/zmod.hpp"
#include "../integer/value.hpp"
#include "factor.hpp"
#include "polynomial.hpp"
#include "roots.hpp"

namespace algebraical {

  namespace detail {

    //! \brief A polynomial over `gf<P>` as one modulo `P`. \param[in] p The polynomial. \return The same over `zmod`.
    template <std::uint64_t P>
    [[nodiscard]] constexpr polynomial<zmod> as_residues(const polynomial<gf<P>>& p)
    {
      std::vector<integer> values;
      values.reserve(p.coefficients().size());
      for (const gf<P>& c : p.coefficients()) {
        values.push_back(c.value());
      }
      return polynomial<zmod>::from_integers(values, integer {P});
    }

    //! \brief A polynomial modulo `P` as one over `gf<P>`. \param[in] p The polynomial. \return The same over `gf<P>`.
    template <std::uint64_t P>
    [[nodiscard]] constexpr polynomial<gf<P>> as_field(const polynomial<zmod>& p)
    {
      std::vector<integer> values;
      values.reserve(p.coefficients().size());
      for (const zmod& c : p.coefficients()) {
        values.push_back(c.value());
      }
      return polynomial<gf<P>>::from_integers(values, {});
    }

    //! \brief A factorisation modulo `P` as one over `gf<P>`. \param[in] f The factorisation. \return The same.
    template <std::uint64_t P>
    [[nodiscard]] constexpr polynomial_factorization<gf<P>> as_field(const polynomial_factorization<zmod>& f)
    {
      polynomial_factorization<gf<P>> out {.unit = gf<P> {f.unit.value()}, .factors = {}};
      out.factors.reserve(f.factors.size());
      for (const polynomial_factor<zmod>& part : f.factors) {
        out.factors.push_back({.factor = as_field<P>(part.factor), .multiplicity = part.multiplicity});
      }
      return out;
    }
  } // namespace detail

  /*!
   * \brief The square-free decomposition over `gf<P>`, as \ref square_free_decomposition(const polynomial<zmod>&,
   *        stop_flag) gives it modulo `P`.
   * \param[in] p The polynomial.
   * \return The unit (the leading coefficient) and the monic square-free parts with their multiplicities.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr polynomial_factorization<gf<P>> square_free_decomposition(const polynomial<gf<P>>& p)
  {
    return detail::as_field<P>(square_free_decomposition(detail::as_residues(p)));
  }

  /*!
   * \brief The factorisation into irreducibles over `gf<P>`, as \ref factor(const polynomial<zmod>&, stop_flag) gives it modulo
   *        `P`.
   * \param[in] p The polynomial.
   * \return The unit (the leading coefficient) and the monic irreducible factors with their multiplicities, by
   *         degree, then by coefficients from the leading one down; the unit zero and no factor for zero.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr polynomial_factorization<gf<P>> factor(const polynomial<gf<P>>& p)
  {
    return detail::as_field<P>(factor(detail::as_residues(p)));
  }

  /*!
   * \brief Whether a polynomial is irreducible over `gf<P>`.
   * \param[in] p The polynomial.
   * \return Whether it is: of degree at least 1, with no factor of a smaller degree.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr bool is_irreducible(const polynomial<gf<P>>& p)
  {
    return is_irreducible(detail::as_residues(p));
  }

  /*!
   * \brief The roots over `gf<P>`, with their multiplicities.
   * \param[in] p The polynomial, nonzero.
   * \return The distinct roots with their multiplicities, by increasing representative in `[0, P)`.
   * \throws std::domain_error when the polynomial is zero.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr std::vector<polynomial_root<gf<P>>> roots(const polynomial<gf<P>>& p)
  {
    std::vector<polynomial_root<gf<P>>> out;
    for (const polynomial_root<zmod>& root : roots(detail::as_residues(p))) {
      out.push_back({.value = gf<P> {root.value.value()}, .multiplicity = root.multiplicity});
    }
    return out;
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_PRIME_FIELD_HPP
