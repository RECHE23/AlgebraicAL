/*!
 * \file algebraical/ntheory/multimodular.hpp
 * \brief The word-sized arithmetic the multimodular methods share (the determinant and characteristic polynomial of
 *        an integer matrix, the GCD and resultant of integer polynomials): primes below 2^62 in decreasing order, Shoup's products
 *        by a factor prepared once, inverses by the extended Euclidean algorithm, residues of integers, and Garner's
 *        step of the Chinese remainder theorem.
 *
 *        Its one key idea: modulo a prime below `2^63`, `w · x mod p` costs two products of words and no division
 *        once `⌊w · 2^64 / p⌋` is known, which pays whenever one factor multiplies a whole row or polynomial.
 */
#ifndef ALGEBRAICAL_NTHEORY_MULTIMODULAR_HPP
#define ALGEBRAICAL_NTHEORY_MULTIMODULAR_HPP

#include <algorithm>
#include <array>
#include <cstdint>

#include "../core/limb.hpp"
#include "../integer/value.hpp"
#include "primes.hpp"

namespace algebraical::detail {

  //! \brief The largest prime the multimodular methods use is the first below this, `2^62`: below `2^63`, as
  //!        Shoup's products need.
  inline constexpr limb word_prime_start {limb {1} << 62U};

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

  //! \brief The 64 largest primes below `2^62`, as their distances to it (`2^62 − 57`, `2^62 − 87`, …): the primes a
  //!        multimodular method takes first, found without a primality test.
  inline constexpr std::array<std::uint16_t, 64> word_prime_offsets {
    57, 87, 117, 143, 153, 167, 171, 195, 203, 273, 287, 317, 443, 483, 495, 575,
    581, 603, 633, 663, 765, 773, 777, 791, 813, 831, 923, 981, 993, 1001, 1007, 1017,
    1197, 1241, 1293, 1353, 1433, 1515, 1553, 1575, 1581, 1595, 1617, 1673, 1697, 1701, 1703, 1823,
    1881, 1911, 1923, 2043, 2073, 2103, 2141, 2187, 2217, 2247, 2285, 2351, 2367, 2375, 2397, 2421};

  /*!
   * \brief The prime below `below` that a multimodular method takes next: from `word_prime_offsets` while it
   *        lasts, then by trial division and a primality test.
   * \param[in] below An odd bound, above 1000.
   * \return The largest prime below it.
   */
  [[nodiscard]] constexpr limb word_prime_below(limb below) noexcept
  {
    for (const std::uint16_t offset : word_prime_offsets) {
      const limb prime {word_prime_start - offset};
      if (prime < below) {
        return prime;
      }
    }
    limb candidate {below - 2};
    while (std::ranges::any_of(ntheory::detail::small_primes, [candidate](std::uint16_t q) { return candidate % q == 0; }) ||
           !ntheory::detail::is_prime_limb(candidate)) {
      candidate -= 2;
    }
    return candidate;
  }

  /*!
   * \brief Garner's step of the Chinese remainder theorem: `value`, known modulo `product`, becomes known modulo
   *        `product · p` too, its residue modulo `p` being `residue`; `value` stays in `[0, product · p)`.
   * \param[in,out] value The value, in `[0, product)`. \param[in] product The moduli so far, coprime to `p`.
   * \param[in] inverse `product^−1 mod p`. \param[in] residue The new residue. \param[in] modulus The prime.
   */
  constexpr void garner_step(integer&                          value,
                             const integer&                    product,
                             limb                              inverse,
                             limb                              residue,
                             const ntheory::detail::modulus64& modulus)
  {
    const limb p          {modulus.value};
    const limb current    {ntheory::detail::residue(value, p)};
    const limb difference {residue >= current ? residue - current : residue + (p - current)};
    value += product * integer {modulus.mul(difference, inverse)};
  }

  /*!
   * \brief The residue in `(−M/2, M/2]` of a value in `[0, M)`.
   * \param[in,out] value The value. \param[in] product `M`.
   */
  constexpr void balance(integer&       value,
                         const integer& product)
  {
    if ((value << 1U) > product) {
      value -= product;
    }
  }

  /*!
   * \brief The inverse of a word modulo a prime below `2^62`, by the extended Euclidean algorithm on words: about 36
   *        divisions, against 90 products for Fermat's `a^(p − 2)`.
   * \param[in] a The value, nonzero, below the prime. \param[in] p The prime.
   * \return `a^−1 mod p`.
   */
  [[nodiscard]] constexpr limb word_inverse(limb a,
                                            limb p) noexcept
  {
    // r0 = s0 · a and r1 = s1 · a modulo p throughout; the coefficients stay below 2p < 2^63 in absolute value.
    limb         r0 {p};
    limb         r1 {a};
    std::int64_t s0 {0};
    std::int64_t s1 {1};
    while (r1 != 0) {
      const limb         q {r0 / r1};
      const limb         r {r0 - (q * r1)};
      const std::int64_t s {s0 - (static_cast<std::int64_t>(q) * s1)};
      r0 = r1;
      r1 = r;
      s0 = s1;
      s1 = s;
    }
    return s0 < 0 ? static_cast<limb>(s0 + static_cast<std::int64_t>(p)) : static_cast<limb>(s0);
  }

  //! \brief `a − b mod p`. \param[in] a A residue. \param[in] b A residue. \param[in] p The modulus. \return It.
  [[nodiscard]] constexpr limb sub_mod(limb a,
                                       limb b,
                                       limb p) noexcept
  {
    return a >= b ? a - b : a + (p - b);
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_NTHEORY_MULTIMODULAR_HPP
