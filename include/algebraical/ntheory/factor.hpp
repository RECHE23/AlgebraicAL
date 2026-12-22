/*!
 * \file algebraical/ntheory/factor.hpp
 * \brief Factorisation and the arithmetic functions: `perfect_power`, `factor` (trial division by the primes below
 *        1000, then Pollard's rho in Brent's form on the cofactors of one limb, and past one limb the
 *        self-initialising quadratic sieve, qs.hpp, up to 290 bits with an elliptic-curve pretest from 165 bits and
 *        ECM, ecm.hpp, alone past it), `totient`, `moebius` and `divisors`.
 *
 *        ECM's cost depends on the factor it finds (about `exp(√(2 ln p ln ln p))` curve operations: on average 0.1 s
 *        for a factor of 15 digits, 1.5 s for 20, 10 s for 25); the quadratic sieve's depends on `n` alone (about
 *        0.17 s at 41 digits and 9 s at 65 digits).
 */
#ifndef ALGEBRAICAL_NTHEORY_FACTOR_HPP
#define ALGEBRAICAL_NTHEORY_FACTOR_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "ecm.hpp"
#include "qs.hpp"
#include "primes.hpp"

namespace algebraical::ntheory {

  //! \brief A prime and its exponent in a factorisation.
  struct prime_power
  {
    integer       prime;    //!< The prime.
    std::uint64_t exponent; //!< Its exponent, positive.

    //! \brief Equality of both members.
    friend constexpr bool operator==(const prime_power&,
                                     const prime_power&) = default;
  };

  //! \brief `n` as a power of an integer: `base^exponent = n` with the largest exponent.
  struct integer_power
  {
    integer       base;     //!< The base.
    std::uint64_t exponent; //!< The exponent, 1 when `n` is no perfect power.
  };

  namespace detail {

    //! \brief The steps between two GCDs in Pollard–Brent: their products accumulate modulo `n` meanwhile.
    inline constexpr std::uint64_t rho_batch {128};

    //! \brief The arithmetic modulo a composite on one limb, for \ref rho.
    struct limb_ring
    {
      using value = limb; //!< A residue.

      modulus64 m;        //!< The modulus.

      //! \brief The modulus. \return It.
      [[nodiscard]] constexpr limb n() const noexcept
      {
        return m.value;
      }

      //! \brief `x² + c mod n`. \param[in] x,c Residues. \return The next value of the sequence.
      [[nodiscard]] constexpr limb step(limb x,
                                        limb c) const noexcept
      {
        return m.add(m.mul(x, x), c);
      }

      //! \brief `a · |x − y| mod n`. \param[in] a,x,y Residues. \return The product.
      [[nodiscard]] constexpr limb accumulate(limb a,
                                              limb x,
                                              limb y) const noexcept
      {
        return m.mul(a, x > y ? x - y : y - x);
      }

      //! \brief `gcd(x, n)`. \param[in] x A residue. \return The GCD.
      [[nodiscard]] constexpr limb gcd(limb x) const noexcept
      {
        return std::gcd(x, m.value);
      }
    };

    /*!
     * \brief A factor of the composite `n`, by Pollard–Brent: the sequence `x ↦ x² + c`, its distances to a saved
     *        value multiplied together over a batch between GCDs, the saved value moved at each power of 2; `c` from
     *        1 up until the GCD falls strictly between 1 and `n`.
     * \param[in] ring The arithmetic modulo `n`, a composite, odd, with no factor below 1000 and no perfect power.
     * \return A factor in `(1, n)`.
     */
    template <typename Ring>
    [[nodiscard]] constexpr typename Ring::value rho(const Ring& ring)
    {
      using value = typename Ring::value;
      for (value c {1};; ++c) {
        value         y       {2};
        value         x       {2};
        value         saved   {2};
        value         product {1};
        value         g       {1};
        std::uint64_t length  {1};
        while (g == 1) {
          x = y;
          for (std::uint64_t i {0}; i < length; ++i) {
            y = ring.step(y, c);
          }
          for (std::uint64_t done {0}; done < length && g == 1; done += rho_batch) {
            saved = y;
            for (std::uint64_t i {0}; i < std::min(rho_batch, length - done); ++i) {
              y       = ring.step(y, c);
              product = ring.accumulate(product, x, y);
            }
            g = ring.gcd(product);
          }
          length *= 2;
        }
        // The batch overshot to a product ≡ 0 (mod n): its steps again, one GCD each.
        if (g == ring.n()) {
          g = value {1};
          while (g == 1) {
            saved = ring.step(saved, c);
            g     = ring.gcd(ring.accumulate(value {1}, x, saved));
          }
        }
        if (g != ring.n()) {
          return g;
        }
      }
    }

    /*!
     * \brief `n` as `base^exponent` with the largest exponent, trying the prime exponents up to `largest`.
     * \param[in] n       The value, at least 2.
     * \param[in] largest The largest exponent to try.
     * \return The power.
     */
    [[nodiscard]] constexpr integer_power perfect_power_up_to(const integer& n,
                                                              std::uint64_t  largest)
    {
      integer_power out {.base = n, .exponent = 1};
      // A base of 2 or more bounds the exponent by the bit length; only prime exponents need a try.
      for (std::uint64_t k {2}; k <= largest && out.base.bit_length() > k; ++k) {
        if (!is_prime(integer {k})) {
          continue;
        }
        while (true) {
          integer root {iroot(out.base, k)};
          if (pow(root, k) != out.base) {
            break;
          }
          out.base      = std::move(root);
          out.exponent *= k;
        }
      }
      return out;
    }
  } // namespace detail

  /*!
   * \brief `n` as `base^exponent` with the largest exponent (the smallest base): `n` itself and 1 when `n` is no
   *        perfect power.
   * \param[in] n The value, at least 2.
   * \return The power.
   * \throws std::domain_error when `n < 2`.
   */
  [[nodiscard]] constexpr integer_power perfect_power(const integer& n)
  {
    if (n < 2) {
      throw std::domain_error {"perfect_power: the value must be at least 2"};
    }
    return detail::perfect_power_up_to(n, n.bit_length());
  }

  namespace detail {

    //! \brief The quadratic sieve serves up to this size, in bits; ECM alone past it.
    inline constexpr std::size_t qs_largest_bits {290};

    /*!
     * \brief A factor of a composite `n` past one limb. The quadratic sieve's time depends on `n` alone, ECM's on the
     *        factor it finds, so ECM goes first for about a third of the sieve's expected time: one level (factors
     *        near 15 digits) from 165 bits, two from 200, three from 240; then the sieve. Past `qs_largest_bits`, ECM
     *        alone.
     * \param[in] n    The value, odd, composite, with no factor below 1000 and not a perfect power.
     * \param[in] stop Polled before each curve and each polynomial of the sieve.
     * \return A factor in `(1, n)`.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr integer split(const integer& n,
                                          stop_flag      stop)
    {
      const std::size_t bits {n.bit_length()};
      if (bits > qs_largest_bits) {
        return ecm(n, ecm_levels, stop);
      }
      std::size_t pretest {0};
      for (const std::size_t from : {165U, 200U, 240U}) {
        pretest += static_cast<std::size_t>(bits > from);
      }
      std::optional<integer> found {ecm(n, ecm_levels, pretest, stop)};
      if (found) {
        return std::move(*found);
      }
      return quadratic_sieve(n, stop);
    }
  } // namespace detail

  /*!
   * \brief The factorisation of `n` into primes, ascending. Its time grows with the second largest prime factor
   *        (ECM) or with `n` itself (the quadratic sieve, up to 290 bits): no bound useful in practice, so a stop
   *        flag set by another thread ends it.
   * \param[in] n    The value, positive.
   * \param[in] stop Polled between factors, before each curve of ECM and each polynomial of the sieve.
   * \return The primes with their exponents; empty for 1.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<prime_power> factor(const integer& n,
                                                          stop_flag      stop = nullptr)
  {
    if (n.sign() <= 0) {
      throw std::domain_error {"factor: the value must be positive"};
    }
    std::vector<prime_power> out;
    integer                  rest {n};
    for (const std::uint16_t p : detail::small_primes) {
      if (detail::residue(rest, p) == 0) {
        std::uint64_t exponent {0};
        while (detail::residue(rest, p) == 0) {
          rest /= p;
          ++exponent;
        }
        out.push_back({integer {p}, exponent});
      }
    }
    // The cofactor has no prime factor below 1000: below 10^6 it is prime, and a perfect power of it has an
    // exponent at most its bit length / 9 (1000^k ≥ 2^9k).
    std::vector<prime_power> large;
    std::vector<prime_power> work;
    if (rest != 1) {
      work.push_back({std::move(rest), 1});
    }
    while (!work.empty()) {
      algebraical::detail::throw_if_stopped(stop);
      prime_power item {std::move(work.back())};
      work.pop_back();
      if (item.prime < 1000 * 1000 || is_prime(item.prime)) {
        large.push_back(std::move(item));
        continue;
      }
      integer_power power {detail::perfect_power_up_to(item.prime, item.prime.bit_length() / 9)};
      if (power.exponent > 1) {
        work.push_back({std::move(power.base), item.exponent * power.exponent});
        continue;
      }
      // An if rather than a conditional expression: MSVC's constant evaluation mishandles one whose operands are
      // integer temporaries.
      integer divisor;
      if (item.prime.limbs().size() == 1) {
        divisor = integer {detail::rho(detail::limb_ring {detail::modulus64 {item.prime.limbs()[0]}})};
      }
      else {
        divisor = detail::split(item.prime, stop);
      }
      integer cofactor {item.prime / divisor};
      work.push_back({std::move(divisor), item.exponent});
      work.push_back({std::move(cofactor), item.exponent});
    }
    std::ranges::sort(large, [](const prime_power& a, const prime_power& b) { return a.prime < b.prime; });
    for (prime_power& item : large) {
      if (!out.empty() && out.back().prime == item.prime) {
        out.back().exponent += item.exponent;
      }
      else {
        out.push_back(std::move(item));
      }
    }
    return out;
  }

  /*!
   * \brief Euler's totient: the count of the integers in `[1, n]` coprime to `n`.
   * \param[in] n    The value, positive.
   * \param[in] stop Passed to \ref factor.
   * \return `φ(n)`.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer totient(const integer& n,
                                          stop_flag      stop = nullptr)
  {
    integer out {1};
    for (const prime_power& item : factor(n, stop)) {
      out *= pow(item.prime, item.exponent - 1) * (item.prime - 1);
    }
    return out;
  }

  /*!
   * \brief The Möbius function: 0 when a square above 1 divides `n`, otherwise -1 or 1 as `n` has an odd or even
   *        count of prime factors.
   * \param[in] n    The value, positive.
   * \param[in] stop Passed to \ref factor.
   * \return `μ(n)`.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr int moebius(const integer& n,
                                      stop_flag      stop = nullptr)
  {
    const std::vector<prime_power> factors {factor(n, stop)};
    if (std::ranges::any_of(factors, [](const prime_power& item) { return item.exponent > 1; })) {
      return 0;
    }
    return factors.size() % 2 == 0 ? 1 : -1;
  }

  /*!
   * \brief The positive divisors of `n`, ascending.
   * \param[in] n    The value, positive.
   * \param[in] stop Passed to \ref factor.
   * \return The divisors.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<integer> divisors(const integer& n,
                                                        stop_flag      stop = nullptr)
  {
    std::vector<integer> out {integer {1}};
    for (const prime_power& item : factor(n, stop)) {
      const std::size_t count {out.size()};
      integer           power {1};
      for (std::uint64_t k {0}; k < item.exponent; ++k) {
        power *= item.prime;
        for (std::size_t i {0}; i < count; ++i) {
          out.push_back(out[i] * power);
        }
      }
    }
    std::ranges::sort(out);
    return out;
  }
} // namespace algebraical::ntheory

#endif // ALGEBRAICAL_NTHEORY_FACTOR_HPP
