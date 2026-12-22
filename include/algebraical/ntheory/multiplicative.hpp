/*!
 * \file algebraical/ntheory/multiplicative.hpp
 * \brief The multiplicative group modulo `n`: the order of an element, primitive roots and discrete logarithms, for
 *        any modulus. Each factors `n` and the `p − 1` of its primes, so the group's order; the logarithm then
 *        splits by the CRT over the prime powers of `n` (each group cyclic but at 2) and by Pohlig–Hellman over the
 *        primes of the base's order, each digit by baby steps and giant steps, or by Pollard's rho past `2^32`.
 */
#ifndef ALGEBRAICAL_NTHEORY_MULTIPLICATIVE_HPP
#define ALGEBRAICAL_NTHEORY_MULTIPLICATIVE_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/random.hpp"
#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "factor.hpp"
#include "modular.hpp"

namespace algebraical::ntheory {

  namespace detail {

    // The inverses taken below are of units, and the CRTs join coprime moduli: each always exists, so value_or reads it
    // without a branch that could never run.

    //! \brief A digit's logarithm takes baby steps and giant steps up to this prime, Pollard's rho past it.
    inline constexpr std::uint64_t baby_giant_limit {std::uint64_t {1} << 32U};

    //! \brief `x mod n`, in `[0, n)`. \param[in] x,n The value and the modulus, positive. \return The residue.
    [[nodiscard]] constexpr integer reduce(const integer& x,
                                           const integer& n)
    {
      return div_rem(x, n, rounding::euclidean).remainder;
    }

    /*!
     * \brief Prime powers merged: sorted by prime, the exponents of one prime added, the empty ones dropped.
     * \param[in] items The prime powers.
     * \return The merged list.
     */
    [[nodiscard]] constexpr std::vector<prime_power> merged(std::vector<prime_power> items)
    {
      std::ranges::sort(items, [](const prime_power& a, const prime_power& b) { return a.prime < b.prime; });
      std::vector<prime_power> out;
      for (prime_power& item : items) {
        if (item.exponent == 0) {
          continue;
        }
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
     * \brief The order of the group modulo `p^k`, `p^(k − 1) · (p − 1)`, as prime powers.
     * \param[in] item `p^k`, `k ≥ 1`.
     * \param[in] stop Passed to \ref factor.
     * \return Its factors.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<prime_power> prime_power_group_order(const prime_power& item,
                                                                             stop_flag          stop)
    {
      std::vector<prime_power> out {factor(item.prime - 1, stop)};
      out.push_back({item.prime, item.exponent - 1});
      return merged(std::move(out));
    }

    /*!
     * \brief The order of the group modulo `n`, `φ(n)`, as prime powers.
     * \param[in] factors The factors of `n`.
     * \param[in] stop    Passed to \ref factor.
     * \return Its factors.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<prime_power> group_order(const std::vector<prime_power>& factors,
                                                                 stop_flag                       stop)
    {
      std::vector<prime_power> out;
      for (const prime_power& item : factors) {
        for (prime_power& part : prime_power_group_order(item, stop)) {
          out.push_back(std::move(part));
        }
      }
      return merged(std::move(out));
    }

    //! \brief The product of prime powers. \param[in] factors The prime powers. \return The product.
    [[nodiscard]] constexpr integer product(const std::vector<prime_power>& factors)
    {
      integer out {1};
      for (const prime_power& item : factors) {
        out *= pow(item.prime, item.exponent);
      }
      return out;
    }

    /*!
     * \brief The order of `a` modulo `n > 1`, from a multiple of it: each prime taken out while the power stays 1.
     * \param[in] a        The element, coprime to `n`.
     * \param[in] n        The modulus.
     * \param[in] multiple A multiple of the order (the group's order), as prime powers.
     * \return The order, as prime powers.
     */
    [[nodiscard]] constexpr std::vector<prime_power> element_order(const integer&           a,
                                                                   const integer&           n,
                                                                   std::vector<prime_power> multiple)
    {
      integer order {product(multiple)};
      for (prime_power& item : multiple) {
        while (item.exponent > 0) {
          integer smaller {order / item.prime};
          if (pow_mod(a, smaller, n) != 1) {
            break;
          }
          order = std::move(smaller);
          --item.exponent;
        }
      }
      return merged(std::move(multiple));
    }

    /*!
     * \brief Whether `a` generates the group modulo `n > 1`: no `a^(φ / q)` is 1, `q` a prime of `φ`.
     * \param[in] a     The element, coprime to `n`.
     * \param[in] n     The modulus.
     * \param[in] phi   `φ(n)`.
     * \param[in] order `φ(n)`, as prime powers.
     * \return Whether it does.
     */
    [[nodiscard]] constexpr bool generates(const integer&                  a,
                                           const integer&                  n,
                                           const integer&                  phi,
                                           const std::vector<prime_power>& order)
    {
      return std::ranges::none_of(order, [&](const prime_power& item) { return pow_mod(a, phi / item.prime, n) == 1; });
    }

    /*!
     * \brief The logarithm of `h` to the base `g`, of prime order `q`, modulo `n`, by baby steps and giant steps: the
     *        powers `g^j`, `j < s = ⌊√q⌋ + 1`, sorted, then `h · g^(−s i)` looked up among them.
     * \param[in] g,h The base and the value.
     * \param[in] q   The order of `g`, prime, at most `2^32`.
     * \param[in] n   The modulus.
     * \return The logarithm in `[0, q)`, or nothing when `h` is not a power of `g`.
     */
    [[nodiscard]] constexpr std::optional<integer> baby_giant_log(const integer& g,
                                                                  const integer& h,
                                                                  const integer& q,
                                                                  const integer& n)
    {
      const std::uint64_t                            s {isqrt(q).to<std::uint64_t>() + 1};
      std::vector<std::pair<integer, std::uint64_t>> baby;
      baby.reserve(static_cast<std::size_t>(s));
      integer power {1};
      for (std::uint64_t j {0}; j < s; ++j) {
        baby.emplace_back(power, j);
        power = (power * g) % n;
      }
      std::ranges::sort(baby, {}, &std::pair<integer, std::uint64_t>::first);
      // power = g^s; each giant step divides by it.
      const integer giant {mod_inverse(power, n).value_or(integer {})};
      integer       y     {h};
      for (std::uint64_t i {0}; i < s; ++i) {
        const auto found {std::ranges::lower_bound(baby, y, {}, &std::pair<integer, std::uint64_t>::first)};
        if (found != baby.end() && found->first == y) {
          return reduce(integer {i} *integer {s} + integer {found->second}, q);
        }
        y = (y * giant) % n;
      }
      return std::nullopt;
    }

    //! \brief A point of Pollard's walk, `x = g^u · h^v`.
    struct rho_point
    {
      integer x; //!< The value.
      integer u; //!< The exponent of the base, modulo `q`.
      integer v; //!< The exponent of the value, modulo `q`.
    };

    /*!
     * \brief The logarithm of `h` to the base `g`, of prime order `q`, modulo `n`, by Pollard's rho: a walk on
     *        `g^u · h^v` that multiplies by `g`, squares or multiplies by `h` as the point is 0, 1 or 2 modulo 3,
     *        and Floyd's cycle finding; a collision `g^u h^v = g^u' h^v'` gives the logarithm when `v ≠ v'`, and the
     *        walk restarts from a random point otherwise, up to 16 times.
     * \param[in] g,h The base and the value.
     * \param[in] q   The order of `g`, prime, above 1000.
     * \param[in] n    The modulus.
     * \param[in] stop Polled at each step of the walk.
     * \return The logarithm in `[0, q)`, or nothing when `h` is not a power of `g` (or, with odds below `q^−16`, when
     *         every walk ends in `v = v'`).
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<integer> rho_log(const integer& g,
                                                           const integer& h,
                                                           const integer& q,
                                                           const integer& n,
                                                           stop_flag      stop)
    {
      const auto step {[&](rho_point& p) {
                         switch (p.x.limbs()[0] % 3U) {
                           case 0U:
                             p.x = (p.x * g) % n;
                             p.u = reduce(p.u + 1, q);
                             break;
                           case 1U:
                             p.x = (p.x * p.x) % n;
                             p.u = reduce(p.u << 1U, q);
                             p.v = reduce(p.v << 1U, q);
                             break;
                           default:
                             p.x = (p.x * h) % n;
                             p.v = reduce(p.v + 1, q);
                             break;
                         }
                       }};
      splitmix64 random {0x5EED0F10ULL};
      for (int attempt {0}; attempt < 16; ++attempt) {
        const integer u    {reduce(integer {random.next()}, q)};
        const integer v    {reduce(integer {random.next()}, q)};
        rho_point     slow {.x = (pow_mod(g, u, n) * pow_mod(h, v, n)) % n, .u = u, .v = v};
        rho_point     fast {slow};
        step(slow);
        step(fast);
        step(fast);
        while (slow.x != fast.x) {
          algebraical::detail::throw_if_stopped(stop);
          step(slow);
          step(fast);
          step(fast);
        }
        // g^(u − u') = h^(v' − v).
        const integer dv {reduce(fast.v - slow.v, q)};
        if (dv.is_zero()) {
          continue;
        }
        integer log {reduce((slow.u - fast.u) * mod_inverse(dv, q).value_or(integer {}), q)};
        if (pow_mod(g, log, n) == h) {
          return log;
        }
        return std::nullopt;
      }
      return std::nullopt;
    }

    /*!
     * \brief The logarithm of `c` to the base `b` modulo a prime power `n = p^k`, by Pohlig–Hellman: for each prime
     *        power `q^e` of the order `o` of `b`, the digits of `x mod q^e` in base `q`, each the logarithm of
     *        `(c · b^−x)^(o / q^(j+1))` to the base `b^(o / q)`, then the CRT.
     * \param[in] b     The base, coprime to `n`.
     * \param[in] c     The value, coprime to `n`.
     * \param[in] n     The modulus.
     * \param[in] item  `p^k`.
     * \param[in] limit The largest digit's prime on baby steps and giant steps.
     * \param[in] stop  Passed to \ref factor and to \ref rho_log.
     * \return `x` and the order `o` of `b`, or nothing when `c` is not a power of `b`.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<congruence> prime_power_log(const integer&     b,
                                                                      const integer&     c,
                                                                      const integer&     n,
                                                                      const prime_power& item,
                                                                      std::uint64_t      limit,
                                                                      stop_flag          stop)
    {
      const std::vector<prime_power> order_factors {element_order(b, n, prime_power_group_order(item, stop))};
      const integer                  order         {product(order_factors)};
      // c^o = 1 is needed; it is also enough for each h to be a power of g but at 2, where the group is not cyclic and
      // baby steps and giant steps settle it. With every digit found, c · b^−x raised to every o / q^e is 1, so it is
      // 1: no check at the end.
      if (pow_mod(c, order, n) != 1) {
        return std::nullopt;
      }
      const integer           inverse {mod_inverse(b, n).value_or(integer {})};
      std::vector<congruence> parts;
      for (const prime_power& q : order_factors) {
        const integer g     {pow_mod(b, order / q.prime, n)};
        integer       x     {0};
        integer       place {1};
        for (std::uint64_t j {0}; j < q.exponent; ++j) {
          const integer          h {pow_mod((c * pow_mod(inverse, x, n)) % n, order / (place * q.prime), n)};
          std::optional<integer> digit;
          if (q.prime <= limit) {
            digit = baby_giant_log(g, h, q.prime, n);
          }
          else {
            digit = rho_log(g, h, q.prime, n, stop);
          }
          if (!digit) {
            return std::nullopt;
          }
          x     += *digit * place;
          place *= q.prime;
        }
        parts.push_back({.residue = std::move(x), .modulus = place});
      }
      return congruence {.residue = std::move(crt(parts).value_or(congruence {}).residue), .modulus = order};
    }

    /*!
     * \brief The least `x ≥ 0` with `b^x ≡ c (mod n)`, `b` coprime to `n > 1`: a logarithm modulo each prime power
     *        of `n`, joined by the CRT modulo the orders of `b`.
     * \param[in] b,c   The base and the value, in `[0, n)`.
     * \param[in] n     The modulus.
     * \param[in] limit The largest digit's prime on baby steps and giant steps.
     * \param[in] stop  Passed to \ref factor and to \ref rho_log.
     * \return `x`, or nothing when `c` is not a power of `b`.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<integer> coprime_log(const integer& b,
                                                               const integer& c,
                                                               const integer& n,
                                                               std::uint64_t  limit,
                                                               stop_flag      stop)
    {
      if (gcd(c, n) != 1) {
        return std::nullopt;
      }
      std::vector<congruence> parts;
      for (const prime_power& item : factor(n, stop)) {
        const integer               modulus {pow(item.prime, item.exponent)};
        std::optional<congruence>   part    {prime_power_log(reduce(b, modulus), reduce(c, modulus), modulus, item, limit, stop)};
        if (!part) {
          return std::nullopt;
        }
        parts.push_back(std::move(*part));
      }
      std::optional<congruence> joined {crt(parts)};
      if (!joined) {
        return std::nullopt;
      }
      return std::move(joined->residue);
    }

    /*!
     * \brief The least `x ≥ 0` with `base^x ≡ a (mod n)`; \ref discrete_log with the limit of baby steps and giant
     *        steps as a parameter.
     * \param[in] a,base,n As for \ref discrete_log.
     * \param[in] limit    The largest digit's prime on baby steps and giant steps, at least 1000.
     * \param[in] stop     As for \ref discrete_log.
     * \return As for \ref discrete_log.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<integer> discrete_log(const integer& a,
                                                                const integer& base,
                                                                const integer& n,
                                                                std::uint64_t  limit,
                                                                stop_flag      stop = nullptr)
    {
      if (n.sign() <= 0) {
        throw std::domain_error {"discrete_log: the modulus must be positive"};
      }
      const integer target {reduce(a, n)};
      const integer b      {reduce(base, n)};
      // A base sharing a prime with n: its powers below n's bit length are tried one by one; from there on b^x holds
      // all of n's part on b's primes, d = gcd(b^K, n), and b^(K + y) ≡ a (mod n) exactly when d | a and
      // b^y ≡ (a / d) · (b^K / d)^−1 (mod n / d), b coprime to n / d.
      std::uint64_t skipped {0};
      if (gcd(b, n) != 1) {
        skipped = n.bit_length();
      }
      integer power {integer {1} % n};
      for (std::uint64_t x {0}; x < skipped; ++x) {
        if (power == target) {
          return integer {x};
        }
        power = (power * b) % n;
      }
      const integer            d     {gcd(power, n)};
      const quotient_remainder split {div_rem(target, d)};
      if (!split.remainder.is_zero()) {
        return std::nullopt;
      }
      const integer rest {n / d};
      if (rest == 1) {
        return integer {skipped};
      }
      const integer          c {(split.quotient * mod_inverse(power / d, rest).value_or(integer {})) % rest};
      std::optional<integer> y {coprime_log(reduce(b, rest), c, rest, limit, stop)};
      if (!y) {
        return std::nullopt;
      }
      return *y + integer {skipped};
    }
  } // namespace detail

  /*!
   * \brief The multiplicative order of `a` modulo `n`: the least `k > 0` with `a^k ≡ 1 (mod n)`.
   * \param[in] a    The element, coprime to `n`.
   * \param[in] n    The modulus, positive.
   * \param[in] stop Passed to \ref factor.
   * \return The order; 1 modulo 1.
   * \throws std::domain_error when `n` is not positive or `a` shares a factor with it.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer multiplicative_order(const integer& a,
                                                       const integer& n,
                                                       stop_flag      stop = nullptr)
  {
    if (n.sign() <= 0) {
      throw std::domain_error {"multiplicative_order: the modulus must be positive"};
    }
    if (gcd(a, n) != 1) {
      throw std::domain_error {"multiplicative_order: the element must be coprime to the modulus"};
    }
    if (n == 1) {
      return integer {1};
    }
    return detail::product(detail::element_order(detail::reduce(a, n), n, detail::group_order(factor(n, stop), stop)));
  }

  /*!
   * \brief Whether `a` is a primitive root modulo `n`: coprime to `n`, of order `φ(n)`.
   * \param[in] a    The element, any integer.
   * \param[in] n    The modulus, positive.
   * \param[in] stop Passed to \ref factor.
   * \return Whether it is; false when `a` shares a factor with `n`.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr bool is_primitive_root(const integer& a,
                                                 const integer& n,
                                                 stop_flag      stop = nullptr)
  {
    if (n.sign() <= 0) {
      throw std::domain_error {"is_primitive_root: the modulus must be positive"};
    }
    if (gcd(a, n) != 1) {
      return false;
    }
    if (n == 1) {
      return true;
    }
    const std::vector<prime_power> order {detail::group_order(factor(n, stop), stop)};
    return detail::generates(detail::reduce(a, n), n, detail::product(order), order);
  }

  /*!
   * \brief The least primitive root modulo `n`, which exists for `n` in 1, 2, 4, `p^k` and `2 p^k`, `p` an odd prime.
   * \param[in] n    The modulus, positive.
   * \param[in] stop Passed to \ref factor.
   * \return The root (0 modulo 1, whose group is trivial), or nothing when the group modulo `n` is not cyclic.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::optional<integer> primitive_root(const integer& n,
                                                                stop_flag      stop = nullptr)
  {
    if (n.sign() <= 0) {
      throw std::domain_error {"primitive_root: the modulus must be positive"};
    }
    if (n <= 4) {
      const std::array<int, 5> roots {0, 0, 1, 2, 3};
      return integer {roots[n.to<std::size_t>()]};
    }
    const std::vector<prime_power> factors {factor(n, stop)};
    // n = p^k or 2 p^k: the odd prime is the last factor, after a 2 to the first power at most.
    const bool cyclic                      {factors.back().prime != 2 &&
                                            (factors.size() == 1 ||
                                             (factors.size() == 2 && factors.front().prime == 2 && factors.front().exponent == 1))};
    if (!cyclic) {
      return std::nullopt;
    }
    const std::vector<prime_power> order {detail::group_order(factors, stop)};
    const integer                  phi   {detail::product(order)};
    integer                        g     {2};
    while (gcd(g, n) != 1 || !detail::generates(g, n, phi, order)) {
      ++g;
    }
    return g;
  }

  /*!
   * \brief The discrete logarithm: the least `x ≥ 0` with `base^x ≡ a (mod n)`, for any modulus and any base,
   *        coprime to `n` or not.
   * \param[in] a    The value, any integer.
   * \param[in] base The base, any integer.
   * \param[in] n    The modulus, positive.
   * \param[in] stop Polled while `n` and the group's order are factored and at each step of Pollard's rho.
   * \return `x`, or nothing when no power of `base` is `a` modulo `n`.
   * \throws std::domain_error when `n` is not positive.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::optional<integer> discrete_log(const integer& a,
                                                              const integer& base,
                                                              const integer& n,
                                                              stop_flag      stop = nullptr)
  {
    return detail::discrete_log(a, base, n, detail::baby_giant_limit, stop);
  }
} // namespace algebraical::ntheory

#endif // ALGEBRAICAL_NTHEORY_MULTIPLICATIVE_HPP
