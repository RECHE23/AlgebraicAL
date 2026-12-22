/*!
 * \file algebraical/matrix/charpoly.hpp
 * \brief The characteristic polynomial of a square \ref algebraical::matrix "matrix" over any ring, by Berkowitz's
 *        algorithm, which divides nowhere.
 *
 *        Its one key idea: with `A = (a, R; C, A₁)`, `det(x·I − A)` is the product of a lower triangular Toeplitz
 *        matrix, whose first column is `1, −a, −R·C, −R·A₁·C, …, −R·A₁^(k−2)·C`, by the coefficients of
 *        `det(x·I − A₁)`; from the last diagonal entry up, `n` such products give the polynomial with ring
 *        operations alone, so it serves over the integers, and modulo a composite, as well as over a field, and its
 *        image modulo `n` is the polynomial of the image.
 */
#ifndef ALGEBRAICAL_MATRIX_CHARPOLY_HPP
#define ALGEBRAICAL_MATRIX_CHARPOLY_HPP

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "../field/ring.hpp"
#include "../poly/polynomial.hpp"
#include "dense.hpp"

namespace algebraical {

  /*!
   * \brief The characteristic polynomial `det(x·I − A)`, monic of degree `n`, by Berkowitz's algorithm (`O(n⁴)` ring
   *        operations, no division).
   * \tparam R The entry ring.
   * \param[in] a The matrix, square.
   * \return The polynomial, over `a`'s ring; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   */
  template <ring R>
  [[nodiscard]] constexpr polynomial<R> characteristic_polynomial(const matrix<R>& a)
  {
    detail::require_square(a.rows(), a.columns());
    const std::size_t     n    {a.rows()};
    const std::vector<R>& e    {a.entries()};
    const R               zero {a.zero()};
    const R               one  {a.one()};
    // The coefficients from the leading one down, of the trailing principal submatrices in turn.
    std::vector<R> current     {one};
    std::vector<R> v;
    std::vector<R> next;
    for (std::size_t k {n}; k > 0; --k) {
      const std::size_t at     {k - 1};
      const std::size_t m      {n - k};
      std::vector<R>    column {one, -e[(at * n) + at]};
      column.reserve(m + 2);
      v.assign(m, zero);
      next.assign(m, zero);
      for (std::size_t i {0}; i < m; ++i) {
        v[i] = e[((k + i) * n) + at];
      }
      // −R · A₁^step · C; A₁ · v is not needed after the last.
      for (std::size_t step {0}; step < m; ++step) {
        R dot {zero};
        for (std::size_t j {0}; j < m; ++j) {
          dot += e[(at * n) + k + j] * v[j];
        }
        column.push_back(-dot);
        if (step + 1 < m) {
          for (std::size_t i {0}; i < m; ++i) {
            R sum {zero};
            for (std::size_t j {0}; j < m; ++j) {
              sum += e[((k + i) * n) + k + j] * v[j];
            }
            next[i] = std::move(sum);
          }
          std::swap(v, next);
        }
      }
      std::vector<R> product(m + 2, zero);
      for (std::size_t i {0}; i < m + 2; ++i) {
        for (std::size_t j {0}; j <= std::min(i, m); ++j) {
          product[i] += column[i - j] * current[j];
        }
      }
      current = std::move(product);
    }
    std::ranges::reverse(current);
    return polynomial<R> {std::move(current), a.context()};
  }
} // namespace algebraical

#endif // ALGEBRAICAL_MATRIX_CHARPOLY_HPP
