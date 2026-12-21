/*!
 * \file algebraical/ntheory/modular.hpp
 * \brief Modular arithmetic of the integers: square roots modulo a prime (Tonelli–Shanks) and the Chinese remainder
 *        theorem for any moduli, coprime or not.
 */
#ifndef ALGEBRAICAL_NTHEORY_MODULAR_HPP
#define ALGEBRAICAL_NTHEORY_MODULAR_HPP

#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "primes.hpp"

namespace algebraical::ntheory {

  //! \brief The congruence `x ≡ residue (mod modulus)`.
  struct congruence
  {
    integer residue;     //!< The residue; in `[0, modulus)` in a result.
    integer modulus {1}; //!< The modulus, positive.

    //! \brief Equality of both members.
    friend constexpr bool operator==(const congruence&,
                                     const congruence&) = default;
  };

  /*!
   * \brief A square root of `a` modulo the prime `p`: the smaller of the two, by Tonelli–Shanks (one power when
   *        `p ≡ 3 (mod 4)`).
   * \param[in] a The value, any integer.
   * \param[in] p The modulus, prime.
   * \return The root in `[0, p / 2]`, or nothing when `a` is no square modulo `p`.
   * \throws std::domain_error when `p` is not prime.
   */
  [[nodiscard]] constexpr std::optional<integer> sqrt_mod(const integer& a,
                                                          const integer& p)
  {
    if (!is_prime(p)) {
      throw std::domain_error {"sqrt_mod: the modulus must be prime"};
    }
    integer x {div_rem(a, p, rounding::euclidean).remainder};
    if (x.is_zero() || p == 2) {
      return x;
    }
    if (jacobi(x, p) != 1) {
      return std::nullopt;
    }
    integer root;
    if (detail::residue(p, 4) == 3) {
      root = pow_mod(x, (p + 1) >> 2, p);
    }
    else {
      // p − 1 = q · 2^s with q odd; z a non-residue. The invariant: root² ≡ x · t, t of order dividing 2^(m − 1),
      // c of order 2^m.
      const integer     p_minus_one {p - 1};
      const std::size_t s           {p_minus_one.trailing_zeros()};
      const integer     q           {p_minus_one >> s};
      integer           z           {2};
      while (jacobi(z, p) != -1) {
        ++z;
      }
      integer     c {pow_mod(z, q, p)};
      integer     t {pow_mod(x, q, p)};
      std::size_t m {s};
      root = pow_mod(x, (q + 1) >> 1, p);
      while (t != 1) {
        // i, the least with t^(2^i) = 1, below m.
        std::size_t i      {1};
        integer     square {(t * t) % p};
        while (square != 1) {
          square = (square * square) % p;
          ++i;
        }
        integer b {c};
        for (std::size_t k {i + 1}; k < m; ++k) {
          b = (b * b) % p;
        }
        root = (root * b) % p;
        c    = (b * b) % p;
        t    = (t * c) % p;
        m    = i;
      }
    }
    integer other {p - root};
    if (other < root) {
      return other;
    }
    return root;
  }

  /*!
   * \brief The Chinese remainder theorem: the one congruence equivalent to all of `system`, its modulus the LCM of
   *        theirs; moduli that share factors need residues that agree modulo the shared part.
   * \param[in] system The congruences.
   * \return The combined congruence (`x ≡ 0 (mod 1)` for none), or nothing when they contradict each other.
   * \throws std::domain_error when a modulus is not positive.
   */
  [[nodiscard]] constexpr std::optional<congruence> crt(std::span<const congruence> system)
  {
    congruence out {.residue = integer {}, .modulus = integer {1}};
    for (const congruence& next : system) {
      if (next.modulus.sign() <= 0) {
        throw std::domain_error {"crt: a modulus must be positive"};
      }
      // x = r1 + m1 · k with m1 · k ≡ r2 − r1 (mod m2): solvable when g = gcd(m1, m2) divides r2 − r1, and then
      // k ≡ s · (r2 − r1) / g (mod m2 / g) with s · m1 + t · m2 = g.
      const bezout             e          {gcdext(out.modulus, next.modulus)};
      const quotient_remainder difference {div_rem(next.residue - out.residue, e.gcd)};
      if (!difference.remainder.is_zero()) {
        return std::nullopt;
      }
      const integer step {next.modulus / e.gcd};
      const integer k    {div_rem(e.s * difference.quotient, step, rounding::euclidean).remainder};
      out.residue += out.modulus * k;
      out.modulus *= step;
      out.residue  = div_rem(out.residue, out.modulus, rounding::euclidean).remainder;
    }
    return out;
  }
} // namespace algebraical::ntheory

#endif // ALGEBRAICAL_NTHEORY_MODULAR_HPP
