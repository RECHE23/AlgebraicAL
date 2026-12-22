/*!
 * \file algebraical/field/functions.hpp
 * \brief Functions of residues modulo `n`: square roots for any modulus (Tonelli–Shanks modulo each prime, Hensel's
 *        lifting to its power, the CRT across them), and the multiplicative group's order, primitive roots and
 *        discrete logarithms of \ref algebraical::zmod. Each but the square root modulo a prime factors `n`.
 */
#ifndef ALGEBRAICAL_FIELD_FUNCTIONS_HPP
#define ALGEBRAICAL_FIELD_FUNCTIONS_HPP

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <vector>

#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../ntheory/factor.hpp"
#include "../ntheory/modular.hpp"
#include "../ntheory/multiplicative.hpp"
#include "gf.hpp"
#include "zmod.hpp"

namespace algebraical {

  namespace detail {

    /*!
     * \brief A square root of the unit `u` modulo `p^k`: modulo `2^k` from 1 by one bit at a time (a root `r` modulo
     *        `2^i`, `i >= 3`, or `r + 2^(i − 1)`, is one modulo `2^(i + 1)`); modulo an odd prime's power from the
     *        root modulo `p` by Newton's iteration, `r − (r² − u) / 2r`, each step doubling the exponent.
     * \param[in] u The value, a unit in `[0, p^k)`.
     * \param[in] p The prime.
     * \param[in] k The exponent, positive.
     * \return The root, or nothing when `u` is no square modulo `p^k`.
     */
    [[nodiscard]] constexpr std::optional<integer> unit_sqrt(const integer& u,
                                                             const integer& p,
                                                             std::uint64_t  k)
    {
      const integer modulus {pow(p, k)};
      if (p == 2) {
        // k is at most the modulus' bit length, so a shift.
        const auto        bits   {static_cast<std::size_t>(k)};
        const std::size_t needed {bits < 3 ? bits : 3U};
        const integer     low    {u & ((integer {1} << needed) - 1)};
        if (low != 1) {
          return std::nullopt;
        }
        integer root {1};
        for (std::size_t i {3}; i < bits; ++i) {
          if (!(((root * root) - u) & ((integer {1} << (i + 1)) - 1)).is_zero()) {
            root += integer {1} << (i - 1);
          }
        }
        return root;
      }
      const std::optional<integer> found {ntheory::sqrt_mod(u, p)};
      if (!found.has_value()) {
        return std::nullopt;
      }
      integer root {*found};
      integer q    {p};
      while (q < modulus) {
        q = q * q;
        if (q > modulus) {
          q = modulus;
        }
        const integer step {((root * root) - u) * mod_inverse(root << 1, q).value_or(integer {})};
        root = div_rem(root - step, q, rounding::euclidean).remainder;
      }
      return root;
    }

    /*!
     * \brief A square root of `a` modulo `p^k`: `a = p^v · u` with `u` a unit, `v` even, and the root `p^(v/2)` times
     *        one of `u` modulo `p^(k − v)`.
     * \param[in] a The value, in `[0, p^k)`.
     * \param[in] p The prime.
     * \param[in] k The exponent, positive.
     * \return The root, or nothing when `a` is no square modulo `p^k`.
     */
    [[nodiscard]] constexpr std::optional<integer> prime_power_sqrt(const integer& a,
                                                                    const integer& p,
                                                                    std::uint64_t  k)
    {
      if (a.is_zero()) {
        return integer {};
      }
      integer       u {a};
      std::uint64_t v {0};
      while (true) {
        quotient_remainder split {div_rem(u, p)};
        if (!split.remainder.is_zero()) {
          break;
        }
        u = std::move(split.quotient);
        ++v;
      }
      if ((v & 1U) != 0) {
        return std::nullopt;
      }
      const std::optional<integer> root {unit_sqrt(u, p, k - v)};
      if (!root.has_value()) {
        return std::nullopt;
      }
      return *root * pow(p, v / 2);
    }
  } // namespace detail

  /*!
   * \brief A square root: modulo a prime the smaller of the two; otherwise one modulo each prime power of `n`, joined
   *        by the CRT, then the smaller of it and its opposite.
   * \param[in] x The residue.
   * \return A root `r` with `r.value() <= n / 2`, or nothing when `x` is no square.
   */
  [[nodiscard]] constexpr std::optional<zmod> sqrt(const zmod& x)
  {
    const integer&                   n {x.modulus()};
    std::vector<ntheory::congruence> parts;
    for (const ntheory::prime_power& power : ntheory::factor(n)) {
      const integer                modulus {pow(power.prime, power.exponent)};
      const std::optional<integer> root    {
        detail::prime_power_sqrt(div_rem(x.value(), modulus).remainder, power.prime, power.exponent)};
      if (!root.has_value()) {
        return std::nullopt;
      }
      parts.push_back({.residue = *root, .modulus = modulus});
    }
    // The moduli are coprime: the CRT always joins them.
    const integer root  {ntheory::crt(parts).value_or(ntheory::congruence {}).residue};
    const integer other {(n - root) % n};
    return zmod {other < root ? other : root, n};
  }

  /*!
   * \brief The multiplicative order of a unit: the least `k > 0` with `x^k = 1`.
   * \param[in] x The residue, a unit.
   * \return The order; 1 modulo 1.
   * \throws std::domain_error when `x` is not a unit.
   */
  [[nodiscard]] constexpr integer order(const zmod& x)
  {
    return ntheory::multiplicative_order(x.value(), x.modulus());
  }

  /*!
   * \brief Whether a residue generates the multiplicative group.
   * \param[in] x The residue.
   * \return Whether its order is the group's; false when it is not a unit.
   */
  [[nodiscard]] constexpr bool is_primitive_root(const zmod& x)
  {
    return ntheory::is_primitive_root(x.value(), x.modulus());
  }

  /*!
   * \brief The discrete logarithm: the least `k >= 0` with `base^k = x`.
   * \param[in] x    The residue.
   * \param[in] base The base, of the same modulus.
   * \return `k`, or nothing when no power of `base` is `x`.
   * \throws std::domain_error when the moduli differ.
   */
  [[nodiscard]] constexpr std::optional<integer> log(const zmod& x,
                                                     const zmod& base)
  {
    if (x.modulus() != base.modulus()) {
      throw std::domain_error {"zmod: residues of different moduli"};
    }
    return ntheory::discrete_log(x.value(), base.value(), x.modulus());
  }

  /*!
   * \brief A square root in `GF(P)`: the smaller of the two, from Tonelli and Shanks's algorithm on the prime `P`
   *        directly (no factorisation of the modulus).
   * \param[in] x The element.
   * \return A root `r` with `r.word() <= P / 2`, or nothing when `x` is no square.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr std::optional<gf<P>> sqrt(const gf<P>& x)
  {
    const std::optional<integer> root {ntheory::sqrt_mod(x.value(), integer {P})}; // the smaller one
    if (!root.has_value()) {
      return std::nullopt;
    }
    return gf<P> {*root};
  }

  /*!
   * \brief The multiplicative order in `GF(P)`: the least `k > 0` with `x^k = 1`.
   * \param[in] x The element, nonzero.
   * \return The order, a divisor of `P − 1`.
   * \throws std::domain_error when `x` is zero.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr integer order(const gf<P>& x)
  {
    return ntheory::multiplicative_order(x.value(), integer {P});
  }

  /*!
   * \brief Whether an element generates the multiplicative group of `GF(P)`.
   * \param[in] x The element.
   * \return Whether its order is `P − 1`.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr bool is_primitive_root(const gf<P>& x)
  {
    return ntheory::is_primitive_root(x.value(), integer {P});
  }

  /*!
   * \brief The discrete logarithm in `GF(P)`: the least `k >= 0` with `base^k = x`.
   * \param[in] x    The element.
   * \param[in] base The base.
   * \return `k`, or nothing when no power of `base` is `x`.
   * \tparam P The characteristic.
   */
  template <std::uint64_t P>
  [[nodiscard]] constexpr std::optional<integer> log(const gf<P>& x,
                                                     const gf<P>& base)
  {
    return ntheory::discrete_log(x.value(), base.value(), integer {P});
  }
} // namespace algebraical

#endif // ALGEBRAICAL_FIELD_FUNCTIONS_HPP
