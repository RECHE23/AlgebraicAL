/*!
 * \file algebraical/matrix/lattice.hpp
 * \brief Integer matrices as lattices: the Hermite normal form (with its unimodular transform), the Smith normal form,
 *        and Lenstra, Lenstra and Lovász's reduction of a basis (with its transform).
 *
 *        Its one key idea: every reduction is a sequence of unimodular row operations, carried out on the integers
 *        alone. The Hermite form combines two rows by their Bézout coefficients, a 2 × 2 transform of determinant 1;
 *        the reduction of a basis is Cohen's integral version (algorithm 2.6.7), which keeps the Gram determinants
 *        `d_i` and `λ_{k,j} = d_{j+1} · μ_{k,j}` as integers where the textbook algorithm keeps the Gram–Schmidt
 *        coefficients `μ` as fractions, and makes the same exchanges and the same size reductions (`μ` rounded to
 *        `⌊μ + 1/2⌋`).
 *
 *        The Hermite form of a matrix of full column rank `n` from order 8 is modular (Domich, Kannan and Trotter;
 *        Cohen's algorithm 2.4.8, by rows): `n` rows independent modulo a prime give a nonzero minor `D`, a multiple
 *        of the lattice's determinant, so the lattice holds `D · Zⁿ` and every entry can be kept modulo `D`, then
 *        modulo `D` divided by the pivots found; the entries stay below `D` where the classical elimination lets them
 *        explode.
 */
#ifndef ALGEBRAICAL_MATRIX_LATTICE_HPP
#define ALGEBRAICAL_MATRIX_LATTICE_HPP

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/size.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "dense.hpp"
#include "functions.hpp"
#include "modular.hpp"

namespace algebraical {

  //! \brief A reduced form and the unimodular transform that gives it: `transform · input = form`.
  struct unimodular_reduction
  {
    matrix<integer> form;      //!< The reduced matrix.
    matrix<integer> transform; //!< The unimodular matrix, of the input's row count, with `transform · input = form`.
  };

  namespace detail {

    //! \brief Rows of integers, row by row, of a width, with the operations of the reductions on two of them.
    struct integer_rows
    {
      std::vector<integer> values; //!< The entries, row by row.
      std::size_t          width;  //!< The row length.

      //! \brief The entry at a row and a column. \param[in] i,j The index. \return It.
      [[nodiscard]] constexpr integer& at(std::size_t i,
                                          std::size_t j)
      {
        return values[(i * width) + j];
      }

      //! \brief `row_i ← row_i − q · row_r`. \param[in] i,r The rows. \param[in] q The factor.
      constexpr void subtract(std::size_t    i,
                              std::size_t    r,
                              const integer& q)
      {
        for (std::size_t j {0}; j < width; ++j) {
          at(i, j) -= q * at(r, j);
        }
      }

      //! \brief `(row_r, row_i) ← (s · row_r + t · row_i, u · row_r + v · row_i)`. \param[in] r,i The rows.
      //! \param[in] s,t,u,v The transform.
      constexpr void combine(std::size_t    r,
                             std::size_t    i,
                             const integer& s,
                             const integer& t,
                             const integer& u,
                             const integer& v)
      {
        for (std::size_t j {0}; j < width; ++j) {
          integer top {(s * at(r, j)) + (t * at(i, j))};
          at(i, j) = (u * at(r, j)) + (v * at(i, j));
          at(r, j) = std::move(top);
        }
      }

      //! \brief Negates a row. \param[in] r The row.
      constexpr void negate(std::size_t r)
      {
        for (std::size_t j {0}; j < width; ++j) {
          at(r, j) = -at(r, j);
        }
      }

      //! \brief Exchanges two rows. \param[in] r,i The rows.
      constexpr void exchange(std::size_t r,
                              std::size_t i)
      {
        for (std::size_t j {0}; j < width; ++j) {
          std::swap(at(r, j), at(i, j));
        }
      }
    };

    //! \brief The identity's entries, row by row. \param[in] size The size. \return Them.
    [[nodiscard]] constexpr integer_rows identity_rows(std::size_t size)
    {
      integer_rows out {.values = std::vector<integer>(checked_product(size, size)), .width = size};
      for (std::size_t k {0}; k < size; ++k) {
        out.at(k, k) = integer {1};
      }
      return out;
    }

    /*!
     * \brief The Hermite normal form by Bézout's row combinations: for each column, the rows below the current one are
     *        folded into it by the transform `(s, t; −y/g, x/g)` of determinant 1, which leaves their GCD `g` at the
     *        pivot and zeros below; the pivot is made positive and the rows above are reduced modulo it.
     * \param[in] a         The matrix.
     * \param[in] transform Whether to carry the unimodular transform (the identity's rows, operated on alike).
     * \return The form and the transform (empty when not carried).
     */
    [[nodiscard]] constexpr unimodular_reduction hermite(const matrix<integer>& a,
                                                         bool                   transform)
    {
      const std::size_t m {a.rows()};
      const std::size_t n {a.columns()};
      integer_rows      h {.values                                              = a.entries(), .width = n};
      integer_rows      u {transform ? identity_rows(m) : integer_rows {.values = {}, .width = 0}};
      std::size_t       r {0};
      for (std::size_t c {0}; c < n && r < m; ++c) {
        for (std::size_t i {r + 1}; i < m; ++i) {
          if (!h.at(i, c).is_zero()) {
            const integer x {h.at(r, c)};
            const integer y {h.at(i, c)};
            const bezout  e {gcdext(x, y)};
            const integer p {x / e.gcd};
            const integer q {-(y / e.gcd)};
            h.combine(r, i, e.s, e.t, q, p);
            if (transform) {
              u.combine(r, i, e.s, e.t, q, p);
            }
          }
        }
        if (!h.at(r, c).is_zero()) {
          if (h.at(r, c).is_negative()) {
            h.negate(r);
            if (transform) {
              u.negate(r);
            }
          }
          for (std::size_t i {0}; i < r; ++i) {
            const integer quotient {div_rem(h.at(i, c), h.at(r, c), rounding::floor).quotient};
            h.subtract(i, r, quotient);
            if (transform) {
              u.subtract(i, r, quotient);
            }
          }
          ++r;
        }
      }
      matrix<integer> form {m, n, std::move(h.values), {}};
      if (!transform) {
        return {.form = std::move(form), .transform = matrix<integer> {}};
      }
      return {.form = std::move(form), .transform = matrix<integer> {m, m, std::move(u.values), {}}};
    }

    //! \brief The order from which \ref hermite_form takes the modular method on a matrix of full column rank.
    inline constexpr std::size_t modular_hermite_order {8};

    //! \brief `x mod r` in `[0, r)`. \param[in] x The value. \param[in] r The modulus, positive. \return It.
    [[nodiscard]] constexpr integer reduced_modulo(const integer& x,
                                                   const integer& r)
    {
      return div_rem(x, r, rounding::euclidean).remainder;
    }

    /*!
     * \brief `n` rows of an `m × n` matrix independent modulo the first prime below `2^62`, so independent over Q, by
     *        Gaussian elimination that records its pivot rows.
     * \param[in] a The matrix.
     * \return The rows, increasing; empty when the matrix's rank modulo that prime is below `n` (its rank over Q may
     *         still be `n`, for an unlucky prime).
     */
    [[nodiscard]] constexpr std::vector<std::size_t> independent_rows(const matrix<integer>& a)
    {
      const std::size_t                 m       {a.rows()};
      const std::size_t                 n       {a.columns()};
      const limb                        p       {determinant_prime_below(determinant_prime_start + 1)};
      const ntheory::detail::modulus64  modulus {p};
      std::vector<limb>                 w(checked_product(m, n));
      for (std::size_t k {0}; k < w.size(); ++k) {
        w[k] = word_residue(a.entries()[k], p);
      }
      std::vector<bool>        used(m, false);
      std::vector<std::size_t> rows;
      for (std::size_t c {0}; c < n; ++c) {
        std::size_t r {0};
        while (r < m && (used[r] || w[(r * n) + c] == 0)) {
          ++r;
        }
        if (r == m) {
          return {};
        }
        used[r] = true;
        rows.push_back(r);
        const limb inverse {modulus.pow(w[(r * n) + c], p - 2)};
        for (std::size_t i {0}; i < m; ++i) {
          if (!used[i] && w[(i * n) + c] != 0) {
            const shoup_factor factor {shoup(modulus.mul(w[(i * n) + c], inverse), modulus)};
            for (std::size_t j {c}; j < n; ++j) {
              const limb t {shoup_mul(factor, w[(r * n) + j], p)};
              w[(i * n) + j] = w[(i * n) + j] >= t ? w[(i * n) + j] - t : w[(i * n) + j] + (p - t);
            }
          }
        }
      }
      std::ranges::sort(rows);
      return rows;
    }

    /*!
     * \brief The Hermite normal form of an `m × n` matrix of rank `n`, modulo a multiple `D` of its lattice's
     *        determinant (Cohen's algorithm 2.4.8, by rows): the rows below each pivot folded into it by Bézout's
     *        transforms modulo `R` (first `D`); the pivot row then multiplied by the Bézout coefficient of its pivot
     *        against `R`, so the pivot becomes `g = gcd(pivot, R)` (or `R` itself when the pivot is 0 modulo `R`), and
     *        `R ← R / g`; the rows above reduced at the end.
     * \param[in] a The matrix, of full column rank. \param[in] d A positive multiple of its lattice's determinant.
     * \return The form.
     */
    [[nodiscard]] constexpr matrix<integer> modular_hermite(const matrix<integer>& a,
                                                            const integer&         d)
    {
      const std::size_t    m {a.rows()};
      const std::size_t    n {a.columns()};
      integer_rows         h {.values = a.entries(), .width = n};
      std::vector<integer> w(checked_product(m, n));
      integer              r {d};
      for (integer& x : h.values) {
        x = reduced_modulo(x, r);
      }
      for (std::size_t c {0}; c < n; ++c) {
        for (std::size_t i {c + 1}; i < m; ++i) {
          if (!h.at(i, c).is_zero()) {
            const bezout  e {gcdext(h.at(c, c), h.at(i, c))};
            const integer x {h.at(c, c) / e.gcd};
            const integer y {h.at(i, c) / e.gcd};
            for (std::size_t j {c}; j < n; ++j) {
              integer top {reduced_modulo((e.s * h.at(c, j)) + (e.t * h.at(i, j)), r)};
              h.at(i, j) = reduced_modulo((x * h.at(i, j)) - (y * h.at(c, j)), r);
              h.at(c, j) = std::move(top);
            }
          }
        }
        const bezout e {gcdext(h.at(c, c), r)};
        for (std::size_t j {c}; j < n; ++j) {
          w[(c * n) + j] = reduced_modulo(e.s * h.at(c, j), r);
        }
        if (w[(c * n) + c].is_zero()) {
          w[(c * n) + c] = r;
        }
        r /= e.gcd;
      }
      // The rows above each pivot, reduced into [0, pivot).
      for (std::size_t c {0}; c < n; ++c) {
        for (std::size_t i {0}; i < c; ++i) {
          const integer q {div_rem(w[(i * n) + c], w[(c * n) + c], rounding::floor).quotient};
          if (!q.is_zero()) {
            for (std::size_t j {c}; j < n; ++j) {
              w[(i * n) + j] -= q * w[(c * n) + j];
            }
          }
        }
      }
      return matrix<integer> {m, n, std::move(w), {}};
    }

    //! \brief Whether every entry off the diagonal is zero. \param[in] a The matrix. \return Whether it is.
    [[nodiscard]] constexpr bool is_diagonal(const matrix<integer>& a)
    {
      for (std::size_t i {0}; i < a.rows(); ++i) {
        for (std::size_t j {0}; j < a.columns(); ++j) {
          if (i != j && !a(i, j).is_zero()) {
            return false;
          }
        }
      }
      return true;
    }

    /*!
     * \brief The Gram determinants of independent rows, `d[0] = 1` and `d[k]` that of the first `k` rows, by the
     *        integral Gram–Schmidt recurrence (every division exact): `|b*_k|² = d[k + 1] / d[k]`.
     * \param[in] b The rows, linearly independent.
     * \return `d[0..rows]`.
     */
    [[nodiscard]] constexpr std::vector<integer> gram_determinants(const matrix<integer>& b)
    {
      const std::size_t    m {b.rows()};
      std::vector<integer> d(m + 1);
      std::vector<integer> lambda(m * m);
      d[0] = integer {1};
      for (std::size_t k {1}; k <= m; ++k) {
        for (std::size_t j {1}; j <= k; ++j) {
          integer u {};
          for (std::size_t z {0}; z < b.columns(); ++z) {
            u += b(k - 1, z) * b(j - 1, z);
          }
          for (std::size_t i {1}; i < j; ++i) {
            u = ((d[i] * u) - (lambda[((k - 1) * m) + i - 1] * lambda[((j - 1) * m) + i - 1])) / d[i - 1];
          }
          if (j < k) {
            lambda[((k - 1) * m) + j - 1] = std::move(u);
          }
          else {
            d[k] = std::move(u);
          }
        }
      }
      return d;
    }

    //! \brief Throws unless `1/4 < δ < 1`. \param[in] delta `δ`. \throws std::invalid_argument when not.
    constexpr void require_lll_parameter(const rational& delta)
    {
      if (delta <= rational {1, 4} || delta >= rational {1}) {
        throw std::invalid_argument {"lll: the parameter must lie in (1/4, 1)"};
      }
    }

    //! \brief Throws for linearly dependent rows. \param[in] d A Gram determinant. \throws std::domain_error if 0.
    constexpr void require_independent(const integer& d)
    {
      if (d.is_zero()) {
        throw std::domain_error {"lll: the rows are linearly dependent"};
      }
    }

    /*!
     * \brief Cohen's integral reduction (algorithm 2.6.7), its indices from 1 as in the book: `d[0] = 1`, `d[i]` the
     *        Gram determinant of the first `i` rows, `λ(k, j) = d[j] · μ_{k,j}` for `j < k`.
     */
    class lll_reduction
    {
    public:

      //! \brief The reduction of a basis. \param[in] a The basis, its rows independent. \param[in] delta `δ`.
      //! \param[in] transform Whether to carry the transform.
      constexpr lll_reduction(const matrix<integer>& a,
                              const rational&        delta,
                              bool                   transform)
        : m_ {a.rows()}
          , b_ {.values                                                     = a.entries(), .width = a.columns()}
          , h_ {transform ? identity_rows(a.rows()) : integer_rows {.values = {}, .width = 0}}
          , d_(a.rows() + 1)
          , lambda_(a.rows() * a.rows())
          , numerator_ {delta.numerator()}
          , denominator_ {delta.denominator()}
          , transform_ {transform}
      {}

      //! \brief Runs the reduction. \throws std::domain_error when the rows are dependent.
      constexpr void run()
      {
        d_[0] = integer {1};
        if (m_ == 0) {
          return;
        }
        d_[1] = dot(1, 1);
        require_independent(d_[1]);
        std::size_t k     {2};
        std::size_t k_max {1};
        while (k <= m_) {
          if (k > k_max) {
            k_max = k;
            gram_schmidt(k);
          }
          reduce(k, k - 1);
          if (lovasz_fails(k)) {
            exchange(k, k_max);
            k = std::max<std::size_t>(2, k - 1);
          }
          else {
            for (std::size_t l {k - 2}; l >= 1; --l) {
              reduce(k, l);
            }
            ++k;
          }
        }
      }

      //! \brief The reduced basis and its transform. \return Them.
      [[nodiscard]] constexpr unimodular_reduction result() &&
      {
        matrix<integer> basis {m_, b_.width, std::move(b_.values), {}};
        if (!transform_) {
          return {.form = std::move(basis), .transform = matrix<integer> {}};
        }
        return {.form = std::move(basis), .transform = matrix<integer> {m_, m_, std::move(h_.values), {}}};
      }

    private:

      //! \brief `λ(k, j)`. \param[in] k,j The indices, from 1, `j < k`. \return The entry.
      [[nodiscard]] constexpr integer& lambda(std::size_t k,
                                              std::size_t j)
      {
        return lambda_[((k - 1) * m_) + (j - 1)];
      }

      //! \brief `b_k · b_j`. \param[in] k,j The rows, from 1. \return The product.
      [[nodiscard]] constexpr integer dot(std::size_t k,
                                          std::size_t j)
      {
        integer out {};
        for (std::size_t z {0}; z < b_.width; ++z) {
          out += b_.at(k - 1, z) * b_.at(j - 1, z);
        }
        return out;
      }

      //! \brief The `λ(k, j)` and `d[k]` of a new row, by the integral Gram–Schmidt recurrence.
      //! \param[in] k The row, from 1. \throws std::domain_error when it depends on the rows before.
      constexpr void gram_schmidt(std::size_t k)
      {
        for (std::size_t j {1}; j <= k; ++j) {
          integer u {dot(k, j)};
          for (std::size_t i {1}; i < j; ++i) {
            u = ((d_[i] * u) - (lambda(k, i) * lambda(j, i))) / d_[i - 1];
          }
          if (j < k) {
            lambda(k, j) = std::move(u);
          }
          else {
            require_independent(u);
            d_[k] = std::move(u);
          }
        }
      }

      //! \brief Size reduction of row `k` by row `l` when `|μ_{k,l}| > 1/2`: `q = ⌊μ + 1/2⌋`.
      //! \param[in] k,l The rows, from 1, `l < k`.
      constexpr void reduce(std::size_t k,
                            std::size_t l)
      {
        const integer twice {lambda(k, l) * integer {2}};
        if (abs(twice) <= d_[l]) {
          return;
        }
        const integer q {div_rem(twice + d_[l], d_[l] * integer {2}, rounding::floor).quotient};
        b_.subtract(k - 1, l - 1, q);
        if (transform_) {
          h_.subtract(k - 1, l - 1, q);
        }
        lambda(k, l) -= q * d_[l];
        for (std::size_t i {1}; i < l; ++i) {
          lambda(k, i) -= q * lambda(l, i);
        }
      }

      //! \brief Whether Lovász's condition fails at `k`: `d[k] · d[k−2] < δ · d[k−1]² − λ(k, k−1)²`.
      //! \param[in] k The row, from 1. \return Whether it fails.
      [[nodiscard]] constexpr bool lovasz_fails(std::size_t k)
      {
        const integer& lam {lambda(k, k - 1)};
        return denominator_ * d_[k] * d_[k - 2] < (numerator_ * d_[k - 1] * d_[k - 1]) - (denominator_ * lam * lam);
      }

      //! \brief Exchanges rows `k` and `k − 1` and updates `λ` and `d[k−1]`. \param[in] k The row, from 1.
      //! \param[in] k_max The last row whose `λ` are known.
      constexpr void exchange(std::size_t k,
                              std::size_t k_max)
      {
        b_.exchange(k - 1, k - 2);
        if (transform_) {
          h_.exchange(k - 1, k - 2);
        }
        for (std::size_t j {1}; j + 2 <= k; ++j) {
          std::swap(lambda(k, j), lambda(k - 1, j));
        }
        const integer lam {lambda(k, k - 1)};
        const integer b   {((d_[k - 2] * d_[k]) + (lam * lam)) / d_[k - 1]};
        for (std::size_t i {k + 1}; i <= k_max; ++i) {
          const integer t {lambda(i, k)};
          lambda(i, k)     = ((d_[k] * lambda(i, k - 1)) - (lam * t)) / d_[k - 1];
          lambda(i, k - 1) = ((b * t) + (lam * lambda(i, k))) / d_[k];
        }
        d_[k - 1] = b;
      }

      std::size_t          m_;           //!< The row count.
      integer_rows         b_;           //!< The basis.
      integer_rows         h_;           //!< The transform, when carried.
      std::vector<integer> d_;           //!< The Gram determinants, `d[0] = 1`.
      std::vector<integer> lambda_;      //!< `λ`, row by row.
      integer              numerator_;   //!< `δ`'s numerator.
      integer              denominator_; //!< `δ`'s denominator.
      bool                 transform_;   //!< Whether the transform is carried.
    };

    //! \brief The reduction of a basis, the transform carried or not. \param[in] a The basis. \param[in] delta `δ`.
    //! \param[in] transform Whether to carry the transform. \return The basis and the transform.
    [[nodiscard]] constexpr unimodular_reduction lll(const matrix<integer>& a,
                                                     const rational&        delta,
                                                     bool                   transform)
    {
      require_lll_parameter(delta);
      if (a.rows() > a.columns()) { // dependent, said before the m × m arrays are sized
        throw std::domain_error {"lll: the rows are linearly dependent"};
      }
      lll_reduction reduction {a, delta, transform};
      reduction.run();
      return std::move(reduction).result();
    }
  } // namespace detail

  /*!
   * \brief The Hermite normal form `H` of an integer matrix, the row echelon form of its row lattice: each pivot
   *        positive, the entries above it in `[0, pivot)`, the zero rows last. It is unique: two matrices have one
   *        row lattice exactly when their forms are equal.
   * \param[in] a The matrix.
   * \return `H`, of `a`'s shape.
   */
  [[nodiscard]] constexpr matrix<integer> hermite_form(const matrix<integer>& a)
  {
    // The modular method needs n rows independent over Q, found modulo a prime: rank deficient, short or unlucky
    // matrices take the classical elimination.
    if (a.columns() >= detail::modular_hermite_order && a.rows() >= a.columns()) {
      const std::vector<std::size_t> rows {detail::independent_rows(a)};
      if (!rows.empty()) {
        std::vector<integer> minor;
        for (const std::size_t i : rows) {
          const auto row {std::span {a.entries()}.subspan(i * a.columns(), a.columns())};
          minor.insert(minor.end(), row.begin(), row.end());
        }
        const integer d {abs(determinant(matrix<integer> {a.columns(), a.columns(), std::move(minor), {}}))};
        return detail::modular_hermite(a, d);
      }
    }
    return detail::hermite(a, false).form;
  }

  //! \brief The Hermite normal form and a unimodular `U` with `U · a = H`. \param[in] a The matrix.
  //! \return `H` and `U`.
  [[nodiscard]] constexpr unimodular_reduction hermite_with_transform(const matrix<integer>& a)
  {
    return detail::hermite(a, true);
  }

  //! \brief The nonzero rows of a matrix, in their order (a Hermite form without its zero rows: a basis of its row
  //!        lattice). \param[in] a The matrix. \return Its nonzero rows.
  [[nodiscard]] constexpr matrix<integer> nonzero_rows(const matrix<integer>& a)
  {
    std::vector<integer> entries;
    std::size_t          rows {0};
    for (std::size_t i {0}; i < a.rows(); ++i) {
      const auto row {std::span {a.entries()}.subspan(i * a.columns(), a.columns())};
      if (!std::ranges::all_of(row, [](const integer& x) { return x.is_zero(); })) {
        entries.insert(entries.end(), row.begin(), row.end());
        ++rows;
      }
    }
    return matrix<integer> {rows, a.columns(), std::move(entries), {}};
  }

  /*!
   * \brief The Smith normal form of an integer matrix: diagonal, its entries `d_1 | d_2 | …` nonnegative (the
   *        invariant factors, then zeros), by Hermite forms of the matrix and of its transpose in turn until it is
   *        diagonal, then gcds and lcms of the diagonal's pairs.
   * \param[in] a The matrix.
   * \return The form, of `a`'s shape.
   */
  [[nodiscard]] constexpr matrix<integer> smith_form(const matrix<integer>& a)
  {
    // Hermite forms of the rows, then of the columns, in turn: each one already reduced is not formed again.
    matrix<integer> current {hermite_form(a)};
    bool            columns {false};
    while (!detail::is_diagonal(current)) {
      current = hermite_form(current.transpose());
      columns = !columns;
    }
    if (columns) {
      current = current.transpose();
    }
    const std::size_t    size {std::min(current.rows(), current.columns())};
    std::vector<integer> diagonal;
    for (std::size_t k {0}; k < size; ++k) {
      diagonal.push_back(current(k, k));
    }
    for (std::size_t i {0}; i < size; ++i) {
      for (std::size_t j {i + 1}; j < size; ++j) {
        const integer g {gcd(diagonal[i], diagonal[j])};
        if (!g.is_zero()) {
          diagonal[j] = (diagonal[i] / g) * diagonal[j];
          diagonal[i] = g;
        }
      }
    }
    matrix<integer> out {current.rows(), current.columns()};
    for (std::size_t k {0}; k < size; ++k) {
      out.set(k, k, std::move(diagonal[k]));
    }
    return out;
  }

  /*!
   * \brief Lenstra, Lenstra and Lovász's reduction of a lattice basis, in exact integer arithmetic (Cohen's
   *        algorithm 2.6.7): the rows of the result span the same lattice, are size-reduced (`|μ_{k,j}| ≤ 1/2`) and
   *        satisfy Lovász's condition `B_k ≥ (δ − μ_{k,k−1}²) · B_{k−1}`. The same exchanges and size reductions as
   *        the textbook algorithm on fractions (SymPy's), so the same result.
   * \param[in] a     The basis, its rows linearly independent.
   * \param[in] delta `δ`, in `(1/4, 1)`; 3/4 by default.
   * \return The reduced basis.
   * \throws std::invalid_argument when `δ` is out of range.
   * \throws std::domain_error when the rows are linearly dependent.
   */
  [[nodiscard]] constexpr matrix<integer> lll(const matrix<integer>& a,
                                              const rational&        delta = rational {3, 4})
  {
    return detail::lll(a, delta, false).form;
  }

  /*!
   * \brief As \ref lll, with the unimodular `U` with `U · a = ` the reduced basis.
   * \param[in] a     The basis, its rows linearly independent.
   * \param[in] delta `δ`, in `(1/4, 1)`; 3/4 by default.
   * \return The reduced basis and `U`.
   * \throws std::invalid_argument when `δ` is out of range.
   * \throws std::domain_error when the rows are linearly dependent.
   */
  [[nodiscard]] constexpr unimodular_reduction lll_with_transform(const matrix<integer>& a,
                                                                  const rational&        delta = rational {3, 4})
  {
    return detail::lll(a, delta, true);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_MATRIX_LATTICE_HPP
