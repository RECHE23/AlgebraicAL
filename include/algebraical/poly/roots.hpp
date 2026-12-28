/*!
 * \file algebraical/poly/roots.hpp
 * \brief The roots of a \ref algebraical::polynomial "polynomial" in its own field: over `GF(p)`, those of each
 *        square-free part, split out by `gcd(f, x^p − x)` and Cantor and Zassenhaus's equal-degree splitting, without
 *        factoring the rest; over the integers and the rationals, the rational roots, from the linear factors of the
 *        factorisation.
 */
#ifndef ALGEBRAICAL_POLY_ROOTS_HPP
#define ALGEBRAICAL_POLY_ROOTS_HPP

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "factor.hpp"
#include "functions.hpp"
#include "polynomial.hpp"

namespace algebraical {

  //! \brief A root and its multiplicity. \tparam R The field of the root.
  template <ring R>
  struct polynomial_root
  {
    R             value;        //!< The root.
    std::uint64_t multiplicity; //!< Its multiplicity, positive.

    //! \brief Equality of both members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const polynomial_root& other) const = default;
  };

  namespace detail {

    //! \brief Throws for the zero polynomial, of which every value is a root. \param[in] zero Whether it is zero.
    //! \throws std::domain_error when it is.
    constexpr void require_nonzero(bool zero)
    {
      if (zero) {
        throw std::domain_error {"polynomial: every value is a root of zero"};
      }
    }

    /*!
     * \brief The roots over `GF(p)` of a monic square-free polynomial: `gcd(f, x^p − x)` is the product of its linear
     *        factors, which the equal-degree splitting separates.
     * \param[in] f The polynomial, monic, square-free, of degree at least 1, modulo a prime.
     * \param[in] multiplicity The multiplicity to give each root.
     * \param[out] out Receives the roots.
     * \param[in] stop Polled at each squaring and split. \throws algebraical::stopped when `stop` is set.
     */
    constexpr void modular_roots(const polynomial<zmod>&             f,
                                 std::uint64_t                       multiplicity,
                                 std::vector<polynomial_root<zmod>>& out,
                                 stop_flag                           stop)
    {
      const reducer          r      {make_reducer(f)};
      const polynomial<zmod> x      {polynomial<zmod>::monomial(f.one(), 1)};
      const polynomial<zmod> linear {gcd(f, power_mod(reduce(x, r), f.context(), r, stop) - x, stop)};
      if (linear.degree() > 0) {
        std::vector<polynomial<zmod>> factors;
        equal_degree(linear, 1, factors, stop);
        for (const polynomial<zmod>& linear_factor : factors) {
          out.push_back({.value = -linear_factor.coefficient(0), .multiplicity = multiplicity});
        }
      }
    }

    //! \brief The rational roots from a factorisation over the integers: `−b / a` for each linear factor `a·x + b`.
    //! \param[in] factors The factors. \return The roots with their multiplicities, increasing.
    [[nodiscard]] constexpr std::vector<polynomial_root<rational>> linear_roots(
      const std::vector<polynomial_factor<integer>>& factors)
    {
      std::vector<polynomial_root<rational>> out;
      for (const polynomial_factor<integer>& part : factors) {
        if (part.factor.degree() == 1) {
          out.push_back({.value        = rational {-part.factor.coefficient(0), part.factor.coefficient(1)},
                         .multiplicity = part.multiplicity});
        }
      }
      std::ranges::sort(out, {}, &polynomial_root<rational>::value);
      return out;
    }
  } // namespace detail

  /*!
   * \brief The roots over `GF(p)`, with their multiplicities: those of each part of the square-free decomposition,
   *        found without factoring the parts.
   * \param[in] p The polynomial, nonzero, modulo a prime. \param[in] stop Polled at each GCD, squaring and
   *            split; none by default.
   * \return The distinct roots with their multiplicities, by increasing representative in `[0, p)`.
   * \throws std::domain_error when the modulus is not prime or the polynomial is zero.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<polynomial_root<zmod>> roots(const polynomial<zmod>& p,
                                                                   stop_flag               stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    std::vector<polynomial_root<zmod>> out;
    for (const polynomial_factor<zmod>& part : square_free_decomposition(p, stop).factors) {
      detail::modular_roots(part.factor, part.multiplicity, out, stop);
    }
    std::ranges::sort(out, {}, [](const polynomial_root<zmod>& root) {
                        return root.value.value();
                      });
    return out;
  }

  /*!
   * \brief The rational roots of an integer polynomial, with their multiplicities, from its factorisation.
   * \param[in] p The polynomial, nonzero. \param[in] stop Polled as \ref factor polls it; none by default.
   * \return The distinct rational roots with their multiplicities, increasing.
   * \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<polynomial_root<rational>> roots(const polynomial<integer>& p,
                                                                       stop_flag                  stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::linear_roots(factor(p, stop).factors);
  }

  /*!
   * \brief The rational roots of a rational polynomial, with their multiplicities, from the factorisation of its
   *        primitive part over the integers.
   * \param[in] p The polynomial, nonzero. \param[in] stop Polled as \ref factor polls it; none by default.
   * \return The distinct roots with their multiplicities, increasing.
   * \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<polynomial_root<rational>> roots(const polynomial<rational>& p,
                                                                       stop_flag                   stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::linear_roots(factor(detail::integer_part(p), stop).factors);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_ROOTS_HPP
