/*!
 * \file algebraical/matrix/modular.hpp
 * \brief The multimodular determinant and characteristic polynomial of an integer \ref algebraical::matrix "matrix":
 *        modulo primes below 2^62, by Gaussian elimination and by Hessenberg's reduction on machine words, joined by
 *        the Chinese remainder theorem until their product exceeds twice a bound of Hadamard's.
 *
 *        Its one key idea: Bareiss's entries grow to the size of the determinant, so each of its `n³/3` steps costs a
 *        product of integers that large; modulo a word-sized prime each step is one product of words, and the
 *        primes needed are as many as the determinant's words. The result is exact, never probabilistic: Hadamard's
 *        bound `|det A| ≤ Π ‖row‖` decides the primes' count beforehand, whatever the residues.
 *
 *        The characteristic polynomial follows the same plan: modulo a prime, a similarity brings the matrix to
 *        Hessenberg's form (zero below the subdiagonal) in `O(n³)` products of words, and a recurrence over its
 *        leading principal submatrices gives the polynomial in `O(n³)` more. Its `k`-th coefficient sums the
 *        principal minors of order `n − k`, so each is below `2^n · Π max(1, ‖row‖)`; and no prime is unlucky, the
 *        polynomial modulo `p` being that of the matrix modulo `p`.
 */
#ifndef ALGEBRAICAL_MATRIX_MODULAR_HPP
#define ALGEBRAICAL_MATRIX_MODULAR_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/stop.hpp"
#include "../integer/value.hpp"
#include "../ntheory/multimodular.hpp"
#include "../ntheory/primes.hpp"
#include "dense.hpp"

namespace algebraical::detail {

  //! \brief The order from which \ref determinant takes the multimodular method rather than Bareiss's: below it,
  //!        Bareiss's few products of small integers cost less than the primes' setting up (measured: even at 16 with
  //!        8-bit entries, 1.5× faster at 20).
  inline constexpr std::size_t multimodular_order {16};

  /*!
   * \brief The determinant of a square matrix modulo a prime, by Gaussian elimination: the product of the pivots,
   *        negated at each exchange of rows.
   * \param[in] m The entries, row by row, each below the prime; overwritten. \param[in] n The order.
   * \param[in] modulus The prime, below `2^63`.
   * \return The determinant modulo the prime.
   */
  [[nodiscard]] constexpr limb determinant_mod(std::vector<limb>&                 m,
                                               std::size_t                        n,
                                               const ntheory::detail::modulus64&  modulus)
  {
    const limb p        {modulus.value};
    limb       product  {1};
    bool       negative {false};
    for (std::size_t c {0}; c < n; ++c) {
      std::size_t r {c};
      while (r < n && m[(r * n) + c] == 0) {
        ++r;
      }
      if (r == n) {
        return 0;
      }
      if (r != c) {
        std::swap_ranges(m.begin() + static_cast<std::ptrdiff_t>(r * n), m.begin() + static_cast<std::ptrdiff_t>((r + 1) * n),
                         m.begin() + static_cast<std::ptrdiff_t>(c * n));
        negative = !negative;
      }
      const limb  pivot   {m[(c * n) + c]};
      const limb  inverse {word_inverse(pivot, p)};
      product = modulus.mul(product, pivot);
      const limb* top     {m.data() + (c * n)};
      for (std::size_t i {c + 1}; i < n; ++i) {
        limb* row {m.data() + (i * n)};
        if (row[c] != 0) {
          // row ← row − (row[c] / pivot) · top, the factor prepared once for the whole row.
          const shoup_factor factor {shoup(modulus.mul(row[c], inverse), modulus)};
          for (std::size_t j {c + 1}; j < n; ++j) {
            const limb t {shoup_mul(factor, top[j], p)};
            row[j] = row[j] >= t ? row[j] - t : row[j] + (p - t);
          }
        }
      }
    }
    return negative ? p - product : product; // the pivots are nonzero modulo the prime, so is their product
  }

  /*!
   * \brief The bits of Hadamard's bound: `B` with `|det A| < 2^B`, the least over the rows' norms and the columns'
   *        (each norm `√s` below `2^⌈bits(s)/2⌉`).
   * \param[in] a The matrix, square.
   * \return `B`.
   */
  [[nodiscard]] constexpr std::size_t hadamard_bits(const matrix<integer>& a)
  {
    const std::size_t n       {a.rows()};
    std::size_t       rows    {0};
    std::size_t       columns {0};
    for (std::size_t i {0}; i < n; ++i) {
      integer by_row    {};
      integer by_column {};
      for (std::size_t j {0}; j < n; ++j) {
        by_row    += a(i, j) * a(i, j);
        by_column += a(j, i) * a(j, i);
      }
      rows    += (by_row.bit_length() + 1) / 2;
      columns += (by_column.bit_length() + 1) / 2;
    }
    return std::min(rows, columns);
  }

  /*!
   * \brief The entries of an integer matrix modulo a prime, into `m`.
   * \param[out] m The residues, row by row; resized. \param[in] a The matrix. \param[in] p The prime.
   */
  constexpr void load_residues(std::vector<limb>&     m,
                               const matrix<integer>& a,
                               limb                   p)
  {
    m.resize(a.entries().size());
    for (std::size_t k {0}; k < m.size(); ++k) {
      m[k] = word_residue(a.entries()[k], p);
    }
  }

  /*!
   * \brief The determinant of a square integer matrix by the multimodular method: modulo the primes below `2^62`, in
   *        decreasing order, joined by the CRT, until their product exceeds `2^(B + 1)` for Hadamard's `B`; then the
   *        residue in `(−M/2, M/2]`.
   * \param[in] a The matrix, square, at least 1 × 1. \param[in] stop Polled at each prime.
   * \return The determinant. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer multimodular_determinant(const matrix<integer>& a,
                                                           stop_flag              stop)
  {
    const std::size_t n       {a.rows()};
    const std::size_t bound   {hadamard_bits(a) + 1};
    integer           value   {};
    integer           product {1};
    std::vector<limb> m;
    limb              prime   {word_prime_start + 1};
    while (product.bit_length() <= bound) {
      throw_if_stopped(stop);
      prime = word_prime_below(prime);
      const ntheory::detail::modulus64 modulus {prime};
      load_residues(m, a, prime);
      const limb residue                       {determinant_mod(m, n, modulus)};
      garner_step(value, product, word_inverse(ntheory::detail::residue(product, prime), prime), residue, modulus);
      product *= integer {prime};
    }
    balance(value, product);
    return value;
  }

  /*!
   * \brief Hessenberg's form of a square matrix modulo a prime, by similarities: for each column `c`, a row below
   *        `c + 1` with a nonzero entry in it is exchanged with row `c + 1` (and the columns likewise), then each row
   *        `i` below loses `u` times row `c + 1` and column `c + 1` gains `u` times column `i`.
   * \param[in,out] m The entries, row by row, each below the prime. \param[in] n The order.
   * \param[in] modulus The prime, below `2^63`.
   */
  constexpr void hessenberg_mod(std::vector<limb>&                m,
                                std::size_t                       n,
                                const ntheory::detail::modulus64& modulus)
  {
    const limb p {modulus.value};
    limb*      e {m.data()};
    for (std::size_t c {0}; c + 2 < n; ++c) {
      const std::size_t next {c + 1};
      std::size_t       r    {next};
      while (r < n && e[(r * n) + c] == 0) {
        ++r;
      }
      if (r == n) {
        continue;
      }
      if (r != next) { // the columns before c are zero in both rows
        for (std::size_t j {c}; j < n; ++j) {
          std::swap(e[(r * n) + j], e[(next * n) + j]);
        }
        for (std::size_t i {0}; i < n; ++i) {
          std::swap(e[(i * n) + r], e[(i * n) + next]);
        }
      }
      const limb  inverse {word_inverse(e[(next * n) + c], p)};
      const limb* pivot   {e + (next * n)};
      for (std::size_t i {next + 1}; i < n; ++i) {
        limb* row {e + (i * n)};
        if (row[c] != 0) {
          const shoup_factor factor {shoup(modulus.mul(row[c], inverse), modulus)};
          row[c] = 0;
          for (std::size_t j {next}; j < n; ++j) {
            row[j] = sub_mod(row[j], shoup_mul(factor, pivot[j], p), p);
          }
          // The inverse similarity on the right: column next += u · column i.
          for (std::size_t k {0}; k < n; ++k) {
            limb& x {e[(k * n) + next]};
            x = sub_mod(x, p - shoup_mul(factor, e[(k * n) + i], p), p);
          }
        }
      }
    }
  }

  /*!
   * \brief The characteristic polynomial of a matrix in Hessenberg's form modulo a prime, by the recurrence over its
   *        leading principal submatrices: `p_m = (x − h(m−1, m−1)) · p_(m−1) − Σ_(i<m) h(i−1, m−1) · t_i · p_(i−1)`,
   *        `t_i` the product of the subdiagonal entries `h(j, j−1)` for `i ≤ j < m`.
   * \param[in] h The entries, row by row, in Hessenberg's form. \param[in] n The order.
   * \param[in] modulus The prime, below `2^63`.
   * \return The coefficients from the constant up, `n + 1` of them.
   */
  [[nodiscard]] constexpr std::vector<limb> hessenberg_polynomial_mod(const std::vector<limb>&          h,
                                                                      std::size_t                       n,
                                                                      const ntheory::detail::modulus64& modulus)
  {
    const limb p {modulus.value};
    // p_0, …, p_n one after the other, p_m (of degree m) from (m · (m + 1)) / 2.
    std::vector<limb> all(((n + 1) * (n + 2)) / 2, 0);
    all[0] = 1;
    for (std::size_t m {1}; m <= n; ++m) {
      limb*              out      {all.data() + ((m * (m + 1)) / 2)};
      const limb*        previous {all.data() + (((m - 1) * m) / 2)};
      const shoup_factor diagonal {shoup(h[((m - 1) * n) + (m - 1)], modulus)};
      out[0] = sub_mod(0, shoup_mul(diagonal, previous[0], p), p);
      for (std::size_t k {1}; k < m; ++k) {
        out[k] = sub_mod(previous[k - 1], shoup_mul(diagonal, previous[k], p), p);
      }
      out[m] = previous[m - 1];
      limb t {1};
      for (std::size_t i {m - 1}; i > 0; --i) {
        t = modulus.mul(t, h[(i * n) + (i - 1)]);
        if (t == 0) { // and so for every smaller i
          break;
        }
        const shoup_factor factor {shoup(modulus.mul(h[((i - 1) * n) + (m - 1)], t), modulus)};
        const limb*        lower  {all.data() + (((i - 1) * i) / 2)};
        for (std::size_t k {0}; k < i; ++k) {
          out[k] = sub_mod(out[k], shoup_mul(factor, lower[k], p), p);
        }
      }
    }
    return {all.end() - static_cast<std::ptrdiff_t>(n + 1), all.end()};
  }

  /*!
   * \brief The characteristic polynomial of a square integer matrix by the multimodular method: modulo the primes
   *        below `2^62`, by Hessenberg's form, joined by the CRT until their product exceeds `2^(n + B + 1)` for
   *        Hadamard's `B`, each coefficient a sum of at most `2^n` principal minors.
   * \param[in] a The matrix, square, at least 1 × 1. \param[in] stop Polled at each prime.
   * \return The coefficients from the constant up, `n + 1` of them. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<integer> multimodular_charpoly(const matrix<integer>& a,
                                                                     stop_flag              stop)
  {
    const std::size_t    n       {a.rows()};
    const std::size_t    bound   {hadamard_bits(a) + n + 1};
    std::vector<integer> values(n + 1);
    integer              product {1};
    std::vector<limb>    m;
    limb                 prime   {word_prime_start + 1};
    while (product.bit_length() <= bound) {
      throw_if_stopped(stop);
      prime = word_prime_below(prime);
      const ntheory::detail::modulus64 modulus {prime};
      load_residues(m, a, prime);
      hessenberg_mod(m, n, modulus);
      const std::vector<limb> residues {hessenberg_polynomial_mod(m, n, modulus)};
      const limb              inverse  {word_inverse(ntheory::detail::residue(product, prime), prime)};
      for (std::size_t k {0}; k <= n; ++k) {
        garner_step(values[k], product, inverse, residues[k], modulus);
      }
      product *= integer {prime};
    }
    for (integer& value : values) {
      balance(value, product);
    }
    return values;
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_MATRIX_MODULAR_HPP
