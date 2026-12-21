/*!
 * \file algebraical/ntheory/primes.hpp
 * \brief Primality and the primes: the Jacobi and Kronecker symbols, `is_prime` (Miller–Rabin with a deterministic set
 *        of bases below 2^64, Baillie–PSW above), `next_prime`, `prev_prime` and the sieve `primes_up_to`.
 *
 *        Below 2^64 the arithmetic stays on one limb: a product modulo `m` is one double-width product and one
 *        division by the reciprocal of `m` (\ref algebraical::ntheory::detail::modulus64). Baillie–PSW, a strong
 *        probable-prime test to the base 2 then a strong Lucas test with Selfridge's parameters, has no known
 *        counterexample; every composite below 2^64 fails it, and it is the test of PARI, FLINT and SymPy.
 */
#ifndef ALGEBRAICAL_NTHEORY_PRIMES_HPP
#define ALGEBRAICAL_NTHEORY_PRIMES_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../integer/functions.hpp"
#include "../integer/montgomery.hpp"
#include "../integer/natural.hpp"
#include "../integer/value.hpp"

namespace algebraical::ntheory {

  namespace detail {

    //! \brief A modulus on one limb, with what a product modulo it needs: the modulus normalised (its top bit set)
    //!        and that value's reciprocal.
    struct modulus64
    {
      limb     value;      //!< The modulus, at least 2.
      unsigned shift;      //!< The count of its leading zeros.
      limb     normalised; //!< `value << shift`.
      limb     reciprocal; //!< `reciprocal_2by1(normalised)`.

      //! \brief The modulus `m`. \param[in] m The modulus, at least 2.
      constexpr explicit modulus64(limb m) noexcept
        : value {m}
          , shift {static_cast<unsigned>(std::countl_zero(m))}
          , normalised {m << shift}
          , reciprocal {reciprocal_2by1(normalised)}
      {}

      /*!
       * \brief `a · b mod m`: the product shifted by `shift` and divided by the normalised modulus, which keeps
       *        its high word below the divisor since `a · b < m · 2^64`.
       * \param[in] a,b The factors, below the modulus.
       * \return The product modulo the modulus.
       */
      [[nodiscard]] constexpr limb mul(limb a,
                                       limb b) const noexcept
      {
        const double_limb product {mul_wide(a, b)};
        limb              high    {product.high};
        limb              low     {product.low};
        if (shift != 0) {
          high  = (high << shift) | (low >> (limb_bits - shift));
          low <<= shift;
        }
        return div_2by1(high, low, normalised, reciprocal).remainder >> shift;
      }

      //! \brief `a + b mod m`. \param[in] a,b The addends, below the modulus. \return The sum modulo the modulus.
      [[nodiscard]] constexpr limb add(limb a,
                                       limb b) const noexcept
      {
        const limb room {value - b};
        return a >= room ? a - room : a + b;
      }

      /*!
       * \brief `base^exponent mod m`, from the top bit.
       * \param[in] base     The base, below the modulus.
       * \param[in] exponent The exponent.
       * \return The power modulo the modulus.
       */
      [[nodiscard]] constexpr limb pow(limb base,
                                       limb exponent) const noexcept
      {
        limb result {1};
        for (auto k {static_cast<unsigned>(std::bit_width(exponent))}; k > 0; --k) {
          result = mul(result, result);
          if (((exponent >> (k - 1U)) & 1U) != 0) {
            result = mul(result, base);
          }
        }
        return result;
      }
    };

    /*!
     * \brief Whether the odd `n > 2` is a strong probable prime to the base `a` (Miller–Rabin's round).
     * \param[in] m The modulus `n`.
     * \param[in] a The base, any limb (reduced modulo `n` here).
     * \return False when `a` proves `n` composite.
     */
    [[nodiscard]] constexpr bool strong_probable_prime(const modulus64& m,
                                                       limb             a) noexcept
    {
      const limb n_minus_one {m.value - 1};
      const auto s           {static_cast<unsigned>(std::countr_zero(n_minus_one))};
      const limb base        {a % m.value};
      if (base == 0) {
        return true;
      }
      limb x {m.pow(base, n_minus_one >> s)};
      if (x == 1 || x == n_minus_one) {
        return true;
      }
      for (unsigned r {1}; r < s; ++r) {
        x = m.mul(x, x);
        if (x == n_minus_one) {
          return true;
        }
      }
      return false;
    }

    /*!
     * \brief `value` as a size, checked against `largest` (a size's largest value by default): on a 32-bit target a
     *        count past 2^32 would otherwise wrap.
     * \param[in] value   The count.
     * \param[in] largest The largest count allowed.
     * \return The count.
     * \throws std::length_error when `value > largest`.
     */
    [[nodiscard]] constexpr std::size_t checked_size(std::uint64_t value,
                                                     std::uint64_t largest = std::numeric_limits<std::size_t>::max())
    {
      if (value > largest) {
        throw std::length_error {"primes_up_to: the sieve does not fit the address space"};
      }
      return static_cast<std::size_t>(value);
    }

    //! \brief The primes below 1000, the trial divisors of every test.
    inline constexpr std::array<std::uint16_t, 168> small_primes {[] {
                                                                    std::array<std::uint16_t, 168> out {};
                                                                    std::size_t                    count {0};
                                                                    for (std::uint16_t n {2}; n < 1000; ++n) {
                                                                      bool prime {true};
                                                                      for (std::size_t k {0}; k < count && out.at(k) * out.at(k) <= n; ++k) {
                                                                        if (n % out.at(k) == 0) {
                                                                          prime = false;
                                                                          break;
                                                                        }
                                                                      }
                                                                      if (prime) {
                                                                        out.at(count) = n;
                                                                        ++count;
                                                                      }
                                                                    }
                                                                    return out;
                                                                  }()};

    /*!
     * \brief Whether `n` is prime, for `n` on one limb above 1000 with no factor below 1000: Miller–Rabin to the
     *        bases of Jim Sinclair's set, which no composite below 2^64 passes.
     * \param[in] n The candidate.
     * \return Whether it is prime.
     */
    [[nodiscard]] constexpr bool is_prime_limb(limb n) noexcept
    {
      const modulus64                m     {n};
      constexpr std::array<limb, 7>  bases {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
      return std::ranges::all_of(bases, [&m](limb a) { return strong_probable_prime(m, a); });
    }

    //! \brief `|x| mod p` for a limb `p`. \param[in] x,p The value and the modulus, nonzero.
    [[nodiscard]] constexpr limb residue(const integer& x,
                                         limb           p) noexcept
    {
      return natural::mod_1(x.limbs(), p);
    }

    /*!
     * \brief `(x · y) mod n`, both in `[0, n)`.
     * \param[in] x,y The factors.
     * \param[in] n   The modulus.
     * \return The product, in `[0, n)`.
     */
    [[nodiscard]] constexpr integer mul_mod(const integer& x,
                                            const integer& y,
                                            const integer& n)
    {
      return (x * y) % n;
    }
  } // namespace detail

  /*!
   * \brief The Jacobi symbol `(a / n)`: -1, 0 or 1, by the binary algorithm and quadratic reciprocity.
   * \param[in] a The numerator, any integer.
   * \param[in] n The denominator, odd and positive.
   * \return The symbol, 0 exactly when `gcd(a, n) != 1`.
   * \throws std::domain_error when `n` is not odd and positive.
   */
  [[nodiscard]] constexpr int jacobi(const integer& a,
                                     const integer& n)
  {
    if (n.sign() <= 0 || !n.is_odd()) {
      throw std::domain_error {"jacobi: the denominator must be odd and positive"};
    }
    integer x      {div_rem(a, n, rounding::euclidean).remainder};
    integer y      {n};
    int     result {1};
    while (!x.is_zero()) {
      const std::size_t twos {x.trailing_zeros()};
      x >>= twos;
      // (2 / y) is -1 exactly when y ≡ 3 or 5 (mod 8).
      const limb y_low {detail::residue(y, 8)};
      if ((twos & 1U) != 0 && (y_low == 3 || y_low == 5)) {
        result = -result;
      }
      // Reciprocity: the sign flips when both are 3 modulo 4.
      if (detail::residue(x, 4) == 3 && (y_low & 3U) == 3) {
        result = -result;
      }
      integer r {y % x};
      y = std::move(x);
      x = std::move(r);
    }
    return y == 1 ? result : 0;
  }

  /*!
   * \brief The Kronecker symbol `(a / n)`, which extends Jacobi's to every `n`: `(a / 2)` is 0 for an even `a`, and
   *        otherwise 1 or -1 as `a ≡ ±1` or `±3 (mod 8)`; `(a / -1)` is the sign of `a` (1 for 0); `(a / 0)` is 1
   *        when `|a| = 1`, else 0.
   * \param[in] a,n The arguments.
   * \return The symbol.
   */
  [[nodiscard]] constexpr int kronecker(const integer& a,
                                        const integer& n)
  {
    if (n.is_zero()) {
      return abs(a) == 1 ? 1 : 0;
    }
    int result {1};
    if (n.is_negative() && a.is_negative()) {
      result = -1;
    }
    integer           m    {abs(n)};
    const std::size_t twos {m.trailing_zeros()};
    if (twos != 0) {
      if (!a.is_odd()) {
        return 0;
      }
      const limb a_low {detail::residue(div_rem(a, integer {8}, rounding::euclidean).remainder, 8)};
      if ((twos & 1U) != 0 && (a_low == 3 || a_low == 5)) {
        result = -result;
      }
      m >>= twos;
    }
    return result * jacobi(a, m);
  }

  /*!
   * \brief Whether `n` is prime: trial division by the primes below 1000, then Miller–Rabin to a deterministic set
   *        of bases below 2^64 and Baillie–PSW above.
   * \param[in] n The candidate, any integer (none below 2 is prime).
   * \return Whether it is prime (above 2^64, whether it passes Baillie–PSW, which no known composite does).
   */
  [[nodiscard]] constexpr bool is_prime(const integer& n);

  namespace detail {

    /*!
     * \brief The strong Lucas test on `n + 1 = k · 2^s` in an arithmetic modulo `n`: `(U_k, V_k, Q^k)` by doubling
     *        and incrementing from the top bit of `k`, then `V` doubled up to `s − 1` times.
     * \param[in,out] ring The arithmetic modulo `n`.
     * \param[in]     n    The candidate.
     * \param[in]     d    Selfridge's `D`, reduced into `[0, n)`.
     * \param[in]     q    `Q = (1 − D) / 4`, reduced into `[0, n)`.
     * \return False when the test proves `n` composite.
     */
    template <typename Ring>
    [[nodiscard]] constexpr bool lucas_sequence(Ring&          ring,
                                                const integer& n,
                                                const integer& d,
                                                const integer& q)
    {
      using value = typename Ring::residue;
      const integer     n_plus_one {n + 1};
      const std::size_t s          {n_plus_one.trailing_zeros()};
      const integer     k          {n_plus_one >> s};
      value             u          {ring.from(integer {1})};
      value             v          {u};
      value             q_power    {ring.from(q)};
      const value       q_base     {q_power};
      const value       d_value    {ring.from(d)};
      value             scratch    {u};
      value             other      {u};
      for (std::size_t bit {k.bit_length() - 1}; bit > 0; --bit) {
        // Doubling: U_2j = U_j V_j, V_2j = V_j² − 2 Q^j, Q^2j = (Q^j)².
        ring.mul(u, u, v);
        ring.sqr(scratch, v);
        ring.sub(scratch, scratch, q_power);
        ring.sub(v, scratch, q_power);
        ring.sqr(q_power, q_power);
        if (k.test_bit(bit - 1)) {
          // Increment, P = 1: U_j+1 = (U_j + V_j) / 2, V_j+1 = (D U_j + V_j) / 2, Q^j+1 = Q · Q^j.
          ring.add(other, u, v);
          ring.half(other);
          ring.mul(scratch, d_value, u);
          ring.add(v, scratch, v);
          ring.half(v);
          std::swap(u, other);
          ring.mul(q_power, q_power, q_base);
        }
      }
      if (Ring::is_zero(u) || Ring::is_zero(v)) {
        return true;
      }
      for (std::size_t r {1}; r < s; ++r) {
        ring.sqr(scratch, v);
        ring.sub(scratch, scratch, q_power);
        ring.sub(v, scratch, q_power);
        if (Ring::is_zero(v)) {
          return true;
        }
        ring.sqr(q_power, q_power);
      }
      return false;
    }

    /*!
     * \brief The strong Lucas probable-prime test with Selfridge's parameters: `D` the first of 5, -7, 9, -11, …
     *        with `(D / n) = -1`, `P = 1` and `Q = (1 − D) / 4`; in Montgomery's form up to `montgomery_limbs`.
     * \param[in] n                The candidate: odd, above 1000, with no factor below 1000 and not a perfect
     *                             square.
     * \param[in] montgomery_limbs The largest modulus, in limbs, on Montgomery's arithmetic.
     * \return False when the test proves `n` composite.
     */
    [[nodiscard]] constexpr bool strong_lucas_probable_prime(
      const integer& n,
      std::size_t    montgomery_limbs = algebraical::detail::montgomery_limbs)
    {
      // The search ends since n is not a square, within a few dozen tries in practice. A symbol 0, a factor shared
      // with |D|, needs |D| above 1000; the test stays sound if the search passes one, as any D with (D / n) = -1
      // serves.
      std::int64_t d {5};
      while (jacobi(integer {d}, n) != -1) {
        d = d > 0 ? -(d + 2) : -d + 2;
      }
      const integer q     {div_rem(integer {1 - d}, integer {4}, rounding::floor).quotient};
      const integer q_mod {div_rem(q, n, rounding::euclidean).remainder};
      const integer d_mod {div_rem(integer {d}, n, rounding::euclidean).remainder};
      if (n.limbs().size() <= montgomery_limbs) {
        algebraical::detail::montgomery_ring ring {n};
        return lucas_sequence(ring, n, d_mod, q_mod);
      }
      algebraical::detail::division_ring ring {.modulus = n};
      return lucas_sequence(ring, n, d_mod, q_mod);
    }

    /*!
     * \brief The strong probable-prime test to the base 2, for an odd `n` above 2^64.
     * \param[in] n The candidate.
     * \return False when the base 2 proves `n` composite.
     */
    [[nodiscard]] constexpr bool strong_probable_prime_base_2(const integer& n)
    {
      const integer     n_minus_one {n - 1};
      const std::size_t s           {n_minus_one.trailing_zeros()};
      integer           x           {pow_mod(integer {2}, n_minus_one >> s, n)};
      if (x == 1 || x == n_minus_one) {
        return true;
      }
      for (std::size_t r {1}; r < s; ++r) {
        x = mul_mod(x, x, n);
        if (x == n_minus_one) {
          return true;
        }
      }
      return false;
    }
  } // namespace detail

  constexpr bool is_prime(const integer& n)
  {
    if (n.sign() <= 0 || n.bit_length() < 2) {
      return false;
    }
    const bool one_limb {n.limbs().size() == 1};
    for (const std::uint16_t p : detail::small_primes) {
      if (detail::residue(n, p) == 0) {
        return one_limb && n.limbs()[0] == p;
      }
    }
    if (one_limb) {
      return n.limbs()[0] < limb {1000000} || detail::is_prime_limb(n.limbs()[0]);
    }
    return !is_perfect_square(n) && detail::strong_probable_prime_base_2(n) && detail::strong_lucas_probable_prime(n);
  }

  /*!
   * \brief The smallest prime above `n`.
   * \param[in] n Any integer.
   * \return The prime.
   */
  [[nodiscard]] constexpr integer next_prime(const integer& n)
  {
    if (n < 2) {
      return integer {2};
    }
    // The odd numbers above n, in turn.
    integer candidate {n + 1};
    if (n.is_odd()) {
      ++candidate;
    }
    while (!is_prime(candidate)) {
      candidate += 2;
    }
    return candidate;
  }

  /*!
   * \brief The largest prime below `n`.
   * \param[in] n An integer above 2.
   * \return The prime.
   * \throws std::domain_error when `n <= 2`.
   */
  [[nodiscard]] constexpr integer prev_prime(const integer& n)
  {
    if (n <= 2) {
      throw std::domain_error {"prev_prime: no prime below 2"};
    }
    if (n == 3) {
      return integer {2};
    }
    integer candidate {n - 1};
    if (n.is_odd()) {
      --candidate;
    }
    while (!is_prime(candidate)) {
      candidate -= 2;
    }
    return candidate;
  }

  /*!
   * \brief The primes up to `n`, ascending, by the sieve of Eratosthenes on the odd numbers.
   * \param[in] n The bound, included.
   * \return The primes; about `n / ln n` of them, and the sieve holds `n / 2` bytes while it runs.
   * \throws std::length_error when the sieve does not fit the address space (past 2^33 on a 32-bit target).
   */
  [[nodiscard]] constexpr std::vector<std::uint64_t> primes_up_to(std::uint64_t n)
  {
    std::vector<std::uint64_t> out;
    if (n < 2) {
      return out;
    }
    out.push_back(2);
    // composite[i] marks 2i + 1, for i from 1 to (n − 1) / 2.
    const std::uint64_t        size {((n - 1) / 2) + 1};
    std::vector<std::uint8_t>  composite(detail::checked_size(size), 0);
    for (std::uint64_t i {1}; i < size; ++i) {
      if (composite[static_cast<std::size_t>(i)] != 0) {
        continue;
      }
      const std::uint64_t p {(2 * i) + 1};
      out.push_back(p);
      if (p > n / p) {
        continue;
      }
      // The odd multiples from p², index (p² − 1) / 2 = p·i + i, step p.
      for (std::uint64_t j {(p * i) + i}; j < size; j += p) {
        composite[static_cast<std::size_t>(j)] = 1;
      }
    }
    return out;
  }
} // namespace algebraical::ntheory

#endif // ALGEBRAICAL_NTHEORY_PRIMES_HPP
