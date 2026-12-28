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
 *
 *        Over the integers, from order 12, the polynomial is the multimodular one, by Hessenberg's form modulo primes
 *        below 2^62 (\ref algebraical/matrix/modular.hpp); over the rationals, it is that of the integer matrix
 *        `d · A`, `d` the denominators' lcm, scaled back.
 */
#ifndef ALGEBRAICAL_MATRIX_CHARPOLY_HPP
#define ALGEBRAICAL_MATRIX_CHARPOLY_HPP

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "../core/stop.hpp"
#include "../field/ring.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../poly/polynomial.hpp"
#include "../rational/value.hpp"
#include "dense.hpp"
#include "modular.hpp"

namespace algebraical {

  namespace detail {
    //! \brief The order from which the integers' characteristic polynomial is the multimodular one rather than
    //!        Berkowitz's (measured: 1.4× faster at 10 with 8-bit entries, 1.2× at 12 with 30-bit ones, 25× at 80).
    inline constexpr std::size_t multimodular_charpoly_order {12};

    /*!
     * \brief The characteristic polynomial by Berkowitz's algorithm.
     * \tparam R The entry ring. \param[in] a The matrix, square. \param[in] stop Polled at each product by `A₁`.
     * \return The polynomial, over `a`'s ring; 1 for 0 × 0. \throws algebraical::stopped when `stop` is set.
     */
    template <ring R>
    [[nodiscard]] constexpr polynomial<R> berkowitz(const matrix<R>& a,
                                                    stop_flag        stop)
    {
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
          throw_if_stopped(stop);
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
  } // namespace detail

  /*!
   * \brief The characteristic polynomial `det(x·I − A)`, monic of degree `n`, by Berkowitz's algorithm (`O(n⁴)` ring
   *        operations, no division).
   * \tparam R The entry ring.
   * \param[in] a The matrix, square. \param[in] stop Polled at each product of the algorithm's.
   * \return The polynomial, over `a`'s ring; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <ring R>
  [[nodiscard]] constexpr polynomial<R> characteristic_polynomial(const matrix<R>& a,
                                                                  stop_flag        stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    return detail::berkowitz(a, stop);
  }

  /*!
   * \brief The characteristic polynomial over the integers: by Berkowitz's algorithm below order 12, by the
   *        multimodular method from it (Hessenberg's form modulo primes below 2^62, joined by the CRT, as many as a
   *        bound of Hadamard's needs: exact, `O(n⁴)` products of words for entries of fixed size).
   * \param[in] a The matrix, square. \param[in] stop Polled at each prime, or each product of Berkowitz's.
   * \return The polynomial; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial<integer> characteristic_polynomial(const matrix<integer>& a,
                                                                        stop_flag              stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    if (a.rows() >= detail::multimodular_charpoly_order) {
      return polynomial<integer> {detail::multimodular_charpoly(a, stop), a.context()};
    }
    return detail::berkowitz(a, stop);
  }

  /*!
   * \brief The characteristic polynomial over the rationals: with `d` the lcm of the denominators,
   *        `det(x·I − A) = d^−n · det(d·x·I − d·A)`, the integers' polynomial of `d · A` with its `k`-th coefficient
   *        divided by `d^(n−k)`.
   * \param[in] a The matrix, square. \param[in] stop Polled as the integers' polynomial polls it.
   * \return The polynomial; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr polynomial<rational> characteristic_polynomial(const matrix<rational>& a,
                                                                         stop_flag               stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    const std::size_t n {a.rows()};
    integer           d {1};
    for (const rational& x : a.entries()) {
      d = lcm(d, x.denominator());
    }
    std::vector<integer> scaled;
    scaled.reserve(n * n);
    for (const rational& x : a.entries()) {
      scaled.push_back(x.numerator() * (d / x.denominator()));
    }
    const polynomial<integer> p     {characteristic_polynomial(matrix<integer> {n, n, std::move(scaled), {}}, stop)};
    std::vector<rational>     out(n + 1);
    integer                   power {1};
    for (std::size_t k {n + 1}; k > 0; --k) {
      out[k - 1] = rational {p.coefficient(k - 1), power};
      power     *= d;
    }
    return polynomial<rational> {std::move(out), a.context()};
  }
} // namespace algebraical

#endif // ALGEBRAICAL_MATRIX_CHARPOLY_HPP
