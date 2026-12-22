/*!
 * \file algebraical/matrix/modular.hpp
 * \brief The multimodular determinant of an integer \ref algebraical::matrix "matrix": the determinant modulo primes
 *        below 2^62, by Gaussian elimination on machine words, joined by the Chinese remainder theorem until their
 *        product exceeds twice Hadamard's bound.
 *
 *        Its one key idea: Bareiss's entries grow to the size of the determinant, so each of its `n³/3` steps costs a
 *        product of integers that large; modulo a word-sized prime each step is one product of words, and the
 *        primes needed are as many as the determinant's words. The result is exact, never probabilistic: Hadamard's
 *        bound `|det A| ≤ Π ‖row‖` decides the primes' count beforehand, whatever the residues.
 */
#ifndef ALGEBRAICAL_MATRIX_MODULAR_HPP
#define ALGEBRAICAL_MATRIX_MODULAR_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../core/limb.hpp"
#include "../integer/value.hpp"
#include "../ntheory/primes.hpp"
#include "dense.hpp"

namespace algebraical::detail {

  //! \brief The order from which \ref determinant takes the multimodular method rather than Bareiss's: below it,
  //!        Bareiss's few products of small integers cost less than the primes' setting up (measured: even at 16 with
  //!        8-bit entries, 1.5× faster at 20).
  inline constexpr std::size_t multimodular_order {16};

  //! \brief The largest prime the multimodular determinant uses is the first below this, `2^62`: below `2^63`, as
  //!        Shoup's products need.
  inline constexpr limb determinant_prime_start {limb {1} << 62U};

  //! \brief A factor ready for Shoup's products: the factor `w` and `⌊w · 2^64 / p⌋`.
  struct shoup_factor
  {
    limb w;        //!< The factor, below the prime.
    limb quotient; //!< `⌊w · 2^64 / p⌋`.
  };

  /*!
   * \brief The factor `w` prepared for Shoup's products modulo `m`.
   * \param[in] w The factor, below the modulus. \param[in] m The modulus, below `2^63`.
   * \return It.
   */
  [[nodiscard]] constexpr shoup_factor shoup(limb                              w,
                                             const ntheory::detail::modulus64& m) noexcept
  {
    // (w · 2^s, 0) / (p · 2^s): the same quotient, the divisor normalised; w < p keeps the high word below it.
    return shoup_factor {.w = w, .quotient = div_2by1(w << m.shift, 0, m.normalised, m.reciprocal).quotient};
  }

  /*!
   * \brief `w · x mod p` by Shoup's method: the quotient estimated from `⌊w · 2^64 / p⌋` is short by at most one, so
   *        the remainder, computed modulo 2^64, lies in `[0, 2p)`.
   * \param[in] f The prepared factor. \param[in] x The other factor, below `p`. \param[in] p The prime, below `2^63`.
   * \return The product modulo `p`.
   */
  [[nodiscard]] constexpr limb shoup_mul(const shoup_factor& f,
                                         limb                x,
                                         limb                p) noexcept
  {
    const limb q {mul_wide(f.quotient, x).high};
    const limb r {(f.w * x) - (q * p)};
    return r >= p ? r - p : r;
  }

  //! \brief `x mod p` in `[0, p)`, any sign. \param[in] x The value. \param[in] p The modulus, a word.
  //! \return The residue.
  [[nodiscard]] constexpr limb word_residue(const integer& x,
                                            limb           p) noexcept
  {
    const limb r {ntheory::detail::residue(x, p)};
    return x.is_negative() && r != 0 ? p - r : r;
  }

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
      const limb  inverse {modulus.pow(pivot, p - 2)};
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
   * \brief The prime below `below` that the multimodular determinant takes next.
   * \param[in] below An odd bound, above 1000.
   * \return The largest prime below it.
   */
  [[nodiscard]] constexpr limb determinant_prime_below(limb below) noexcept
  {
    limb candidate {below - 2};
    while (std::ranges::any_of(ntheory::detail::small_primes, [candidate](std::uint16_t q) { return candidate % q == 0; }) ||
           !ntheory::detail::is_prime_limb(candidate)) {
      candidate -= 2;
    }
    return candidate;
  }

  /*!
   * \brief The determinant of a square integer matrix by the multimodular method: modulo the primes below `2^62`, in
   *        decreasing order, joined by the CRT, until their product exceeds `2^(B + 1)` for Hadamard's `B`; then the
   *        residue in `(−M/2, M/2]`.
   * \param[in] a The matrix, square, at least 1 × 1.
   * \return The determinant.
   */
  [[nodiscard]] constexpr integer multimodular_determinant(const matrix<integer>& a)
  {
    const std::size_t n       {a.rows()};
    const std::size_t bound   {hadamard_bits(a) + 1};
    integer           value   {};
    integer           product {1};
    std::vector<limb> m(n * n, 0);
    limb              prime   {determinant_prime_start + 1};
    while (product.bit_length() <= bound) {
      prime = determinant_prime_below(prime);
      const ntheory::detail::modulus64 modulus {prime};
      for (std::size_t k {0}; k < n * n; ++k) {
        m[k] = word_residue(a.entries()[k], prime);
      }
      const limb residue     {determinant_mod(m, n, modulus)};
      // value += product · ((residue − value) · product^−1 mod p): Garner's step, value then fits both moduli.
      const limb  current    {ntheory::detail::residue(value, prime)};
      const limb  difference {residue >= current ? residue - current : residue + (prime - current)};
      const limb  inverse    {modulus.pow(ntheory::detail::residue(product, prime), prime - 2)};
      value   += product * integer {modulus.mul(difference, inverse)};
      product *= integer {prime};
    }
    if ((value << 1U) > product) {
      value -= product;
    }
    return value;
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_MATRIX_MODULAR_HPP
