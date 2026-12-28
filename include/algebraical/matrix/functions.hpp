/*!
 * \file algebraical/matrix/functions.hpp
 * \brief The functions of a \ref algebraical::matrix "matrix": the trace; over the integers, the determinant by
 *        Bareiss's fraction-free elimination or, from order 16, the multimodular method (matrix/modular.hpp), and
 *        the rank by Bareiss's; over a field, the determinant by Gaussian elimination, the
 *        reduced row echelon form, the rank, the kernel, the inverse and the solution of a square system.
 *
 *        Bareiss's elimination keeps every entry an integer, a minor of the matrix, by dividing each step exactly by
 *        the previous pivot, so the entries grow only as the minors do. Over residues, a pivot that is not a unit
 *        throws `std::domain_error` from \ref algebraical::zmod, so a composite modulus serves until it meets a zero
 *        divisor. Modulo a composite, each pivot is the first unit of its column when there is one.
 */
#ifndef ALGEBRAICAL_MATRIX_FUNCTIONS_HPP
#define ALGEBRAICAL_MATRIX_FUNCTIONS_HPP

#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/stop.hpp"
#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "dense.hpp"
#include "modular.hpp"

namespace algebraical {

  //! \brief A reduced row echelon form and its pivot columns. \tparam R The entry field.
  template <field R>
  struct row_echelon
  {
    matrix<R>                reduced; //!< The form: each pivot 1, alone in its column, the zero rows last.
    std::vector<std::size_t> pivots;  //!< The pivot columns, increasing; their count is the rank.
  };

  namespace detail {

    //! \brief What Bareiss's elimination finds: the rank and, for a square matrix, the determinant.
    struct bareiss_result
    {
      std::size_t rank;        //!< The rank.
      integer     determinant; //!< The determinant of a square matrix (zero below full rank).
    };

    /*!
     * \brief The pivot row of a column: the first nonzero entry at or below a row; modulo a composite, the first unit
     *        among those when there is one (a pivot that is not a unit throws when it is inverted).
     * \param[in] m The entries, row by row. \param[in] columns The row length. \param[in] rows The row count.
     * \param[in] from The first row. \param[in] c The column.
     * \return The row, `rows` when every entry is zero.
     */
    template <field R>
    [[nodiscard]] constexpr std::size_t pivot_row(const std::vector<R>& m,
                                                  std::size_t           columns,
                                                  std::size_t           rows,
                                                  std::size_t           from,
                                                  std::size_t           c)
    {
      std::size_t p {from};
      while (p < rows && m[(p * columns) + c].is_zero()) {
        ++p;
      }
      if constexpr (std::same_as<R, zmod>) {
        for (std::size_t i {p}; i < rows; ++i) {
          const zmod& x {m[(i * columns) + c]};
          if (gcd(x.value(), x.modulus()) == 1) {
            return i;
          }
        }
      }
      return p;
    }

    /*!
     * \brief Gauss and Jordan's elimination with pivots taken only in the first `limit` columns; every column is
     *        reduced. \param[in] a The matrix. \param[in] limit The columns that may hold a pivot, at most `a`'s.
     * \param[in] stop Polled at each column. \return The reduced form and its pivot columns.
     * \throws std::domain_error over residues when a pivot is not a unit.
     * \throws algebraical::stopped when `stop` is set.
     */
    template <field R>
    [[nodiscard]] constexpr row_echelon<R> gauss_jordan(const matrix<R>& a,
                                                        std::size_t      limit,
                                                        stop_flag        stop)
    {
      const std::size_t        rows    {a.rows()};
      const std::size_t        columns {a.columns()};
      std::vector<R>           m       {a.entries()};
      std::vector<std::size_t> pivots;
      std::size_t              r       {0};
      for (std::size_t c {0}; c < limit && r < rows; ++c) {
        throw_if_stopped(stop);
        const std::size_t p {detail::pivot_row(m, columns, rows, r, c)};
        if (p < rows) {
          for (std::size_t j {c}; j < columns; ++j) {
            std::swap(m[(p * columns) + j], m[(r * columns) + j]);
          }
          const R inverse {a.one() / m[(r * columns) + c]};
          for (std::size_t j {c}; j < columns; ++j) {
            m[(r * columns) + j] *= inverse;
          }
          for (std::size_t i {0}; i < rows; ++i) {
            if (i != r) {
              const R factor {m[(i * columns) + c]};
              for (std::size_t j {c}; j < columns; ++j) {
                m[(i * columns) + j] -= factor * m[(r * columns) + j];
              }
            }
          }
          pivots.push_back(c);
          ++r;
        }
      }
      return {.reduced = matrix<R> {rows, columns, std::move(m), a.context()}, .pivots = std::move(pivots)};
    }

    //! \brief Throws for a singular system. \param[in] singular Whether it is. \throws std::domain_error if so.
    constexpr void require_regular(bool singular)
    {
      if (singular) {
        throw std::domain_error {"matrix: singular"};
      }
    }

    /*!
     * \brief Bareiss's fraction-free elimination: each step `m[i][j] ← (m[i][j] · p − m[i][c] · m[r][j]) / q`, `p`
     *        the pivot and `q` the previous one, the division exact (the entries are minors of the matrix).
     * \param[in] a The matrix. \param[in] stop Polled at each column.
     * \return Its rank, and its determinant when it is square. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr bareiss_result bareiss(const matrix<integer>& a,
                                                   stop_flag              stop)
    {
      const std::size_t    rows     {a.rows()};
      const std::size_t    columns  {a.columns()};
      std::vector<integer> m        {a.entries()};
      integer              previous {1};
      integer              sign     {1};
      std::size_t          r        {0};
      for (std::size_t c {0}; c < columns && r < rows; ++c) {
        throw_if_stopped(stop);
        std::size_t p {r};
        while (p < rows && m[(p * columns) + c].is_zero()) {
          ++p;
        }
        if (p < rows) {
          if (p != r) {
            for (std::size_t j {0}; j < columns; ++j) {
              std::swap(m[(p * columns) + j], m[(r * columns) + j]);
            }
            sign = -sign;
          }
          const integer pivot {m[(r * columns) + c]};
          for (std::size_t i {r + 1}; i < rows; ++i) {
            const integer below {m[(i * columns) + c]};
            for (std::size_t j {c + 1}; j < columns; ++j) {
              m[(i * columns) + j] = ((m[(i * columns) + j] * pivot) - (below * m[(r * columns) + j])) / previous;
            }
            m[(i * columns) + c] = integer {};
          }
          previous = pivot;
          ++r;
        }
      }
      integer determinant {};
      if (r == rows && rows == columns) {
        determinant = sign * previous;
      }
      return {.rank = r, .determinant = std::move(determinant)};
    }
  } // namespace detail

  //! \brief The trace, the sum of the diagonal. \param[in] a The matrix, square. \return The trace.
  //! \throws std::invalid_argument when it is not square.
  template <ring R>
  [[nodiscard]] constexpr R trace(const matrix<R>& a)
  {
    detail::require_square(a.rows(), a.columns());
    R out {a.zero()};
    for (std::size_t k {0}; k < a.rows(); ++k) {
      out += a(k, k);
    }
    return out;
  }

  /*!
   * \brief The determinant over the integers: by Bareiss's elimination below order 16, by the multimodular method
   *        from it (the determinant modulo primes below 2^62 joined by the CRT, as many as Hadamard's bound needs:
   *        exact, 30 times faster than Bareiss at 200 × 200 with 64-bit entries).
   * \param[in] a The matrix, square. \param[in] stop Polled at each column or prime.
   * \return The determinant; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer determinant(const matrix<integer>& a,
                                              stop_flag              stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    if (a.rows() >= detail::multimodular_order) {
      return detail::multimodular_determinant(a, stop);
    }
    return detail::bareiss(a, stop).determinant;
  }

  //! \brief The rank over the integers (that over the rationals), by Bareiss's elimination. \param[in] a The matrix.
  //! \param[in] stop Polled at each column. \return The rank. \throws algebraical::stopped when `stop` is set.
  [[nodiscard]] constexpr std::size_t rank(const matrix<integer>& a,
                                           stop_flag              stop = nullptr)
  {
    return detail::bareiss(a, stop).rank;
  }

  /*!
   * \brief The reduced row echelon form over a field, by Gauss and Jordan's elimination (the first nonzero entry of a
   *        column as its pivot).
   * \param[in] a The matrix. \param[in] stop Polled at each column.
   * \return The form and its pivot columns.
   * \throws std::domain_error over residues when a pivot is not a unit.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr row_echelon<R> rref(const matrix<R>& a,
                                              stop_flag        stop = nullptr)
  {
    return detail::gauss_jordan(a, a.columns(), stop);
  }

  //! \brief The rank over a field. \param[in] a The matrix. \param[in] stop Polled at each column. \return The rank.
  //! \throws std::domain_error over residues when a pivot is not a unit.
  //! \throws algebraical::stopped when `stop` is set.
  template <field R>
  [[nodiscard]] constexpr std::size_t rank(const matrix<R>& a,
                                           stop_flag        stop = nullptr)
  {
    return rref(a, stop).pivots.size();
  }

  /*!
   * \brief The determinant over a field, by Gaussian elimination: the product of the pivots, its sign changed by
   *        each exchange of rows.
   * \param[in] a The matrix, square. \param[in] stop Polled at each column.
   * \return The determinant; 1 for 0 × 0.
   * \throws std::invalid_argument when it is not square.
   * \throws std::domain_error over residues when a pivot is not a unit.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr R determinant(const matrix<R>& a,
                                        stop_flag        stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    const std::size_t n   {a.rows()};
    std::vector<R>    m   {a.entries()};
    R                 out {a.one()};
    for (std::size_t c {0}; c < n; ++c) {
      detail::throw_if_stopped(stop);
      const std::size_t p {detail::pivot_row(m, n, n, c, c)};
      if (p == n) {
        return a.zero();
      }
      if (p != c) {
        for (std::size_t j {c}; j < n; ++j) {
          std::swap(m[(p * n) + j], m[(c * n) + j]);
        }
        out = -out;
      }
      const R pivot {m[(c * n) + c]};
      out *= pivot;
      if (c + 1 < n) { // the last pivot is a factor only: it need not be a unit
        const R inverse {a.one() / pivot};
        for (std::size_t i {c + 1}; i < n; ++i) {
          const R factor {m[(i * n) + c] * inverse};
          for (std::size_t j {c + 1}; j < n; ++j) {
            m[(i * n) + j] -= factor * m[(c * n) + j];
          }
        }
      }
    }
    return out;
  }

  /*!
   * \brief A basis of the kernel over a field, `{x : A · x = 0}`: one vector per column without a pivot in the
   *        reduced form, 1 there, 0 at the other free columns, minus the form's entries at the pivot columns.
   * \param[in] a The matrix. \param[in] stop Polled at each column.
   * \return The basis as the columns of a matrix, `columns(a)` rows by the kernel's dimension.
   * \throws std::domain_error over residues when a pivot is not a unit.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr matrix<R> kernel(const matrix<R>& a,
                                           stop_flag        stop = nullptr)
  {
    const row_echelon<R>     form {rref(a, stop)};
    const std::size_t        n    {a.columns()};
    std::vector<bool>        pivot(n, false);
    for (const std::size_t c : form.pivots) {
      pivot[c] = true;
    }
    std::vector<std::size_t> free_columns;
    for (std::size_t c {0}; c < n; ++c) {
      if (!pivot[c]) {
        free_columns.push_back(c);
      }
    }
    matrix<R> out {n, free_columns.size(), a.context()};
    for (std::size_t k {0}; k < free_columns.size(); ++k) {
      out.set(free_columns[k], k, a.one());
      for (std::size_t i {0}; i < form.pivots.size(); ++i) {
        out.set(form.pivots[i], k, -form.reduced(i, free_columns[k]));
      }
    }
    return out;
  }

  /*!
   * \brief The solution `X` of `A · X = B` for a regular square `A`, by Gauss and Jordan's elimination of `[A | B]`.
   * \param[in] a `A`, square and regular.
   * \param[in] b `B`, of `A`'s row count.
   * \param[in] stop Polled at each column.
   * \return `X`.
   * \throws std::invalid_argument when `A` is not square or `B`'s row count is not `A`'s.
   * \throws std::domain_error when `A` is singular (over residues, when a pivot is not a unit) or the rings differ.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr matrix<R> solve(const matrix<R>& a,
                                          const matrix<R>& b,
                                          stop_flag        stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    detail::require_product_shape(a.columns(), b.rows());
    a.same_ring(b);
    const std::size_t n {a.rows()};
    const std::size_t k {b.columns()};
    std::vector<R>    joined;
    joined.reserve(n * (n + k));
    for (std::size_t i {0}; i < n; ++i) {
      for (std::size_t j {0}; j < n; ++j) {
        joined.push_back(a(i, j));
      }
      for (std::size_t j {0}; j < k; ++j) {
        joined.push_back(b(i, j));
      }
    }
    // Pivots in A's columns only: a singular A is said so, whatever B's entries.
    const row_echelon<R> form {detail::gauss_jordan(matrix<R> {n, n + k, std::move(joined), a.context()}, n, stop)};
    detail::require_regular(form.pivots.size() < n);
    matrix<R> out             {n, k, a.context()};
    for (std::size_t i {0}; i < n; ++i) {
      for (std::size_t j {0}; j < k; ++j) {
        out.set(i, j, form.reduced(i, n + j));
      }
    }
    return out;
  }

  /*!
   * \brief The inverse of a regular square matrix over a field.
   * \param[in] a The matrix, square and regular. \param[in] stop Polled at each column.
   * \return `A⁻¹`.
   * \throws std::invalid_argument when it is not square.
   * \throws std::domain_error when it is singular (over residues, when a pivot is not a unit).
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr matrix<R> inverse(const matrix<R>& a,
                                            stop_flag        stop = nullptr)
  {
    detail::require_square(a.rows(), a.columns());
    return solve(a, matrix<R>::identity(a.rows(), a.context()), stop);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_MATRIX_FUNCTIONS_HPP
