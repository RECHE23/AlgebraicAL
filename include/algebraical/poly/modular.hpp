/*!
 * \file algebraical/poly/modular.hpp
 * \brief The GCD and the resultant of integer polynomials by the multimodular method: the monic GCD (Brown's
 *        method) and the resultant modulo primes below 2^62, by Euclid's algorithm on machine words, joined by the
 *        Chinese remainder theorem; and the exact division of integer polynomials that ends the GCD's search.
 *
 *        Its one key idea: the subresultant sequence's coefficients grow to the size of the operands' resultant, so
 *        each of its `O(n²)` steps costs products of integers that large; modulo a word-sized prime that keeps both
 *        leading coefficients, the GCD is a multiple of the image of the true GCD, of the same degree but for the
 *        finitely many primes dividing a resultant, so a prime of smaller degree discards those before it. Once the
 *        CRT's balanced value stops changing, its primitive part is tried: dividing both operands, with a degree no
 *        smaller than the true GCD's, it is the GCD; the answer is never probabilistic, only the number of primes is.
 */
#ifndef ALGEBRAICAL_POLY_MODULAR_HPP
#define ALGEBRAICAL_POLY_MODULAR_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../ntheory/multimodular.hpp"
#include "../ntheory/primes.hpp"
#include "polynomial.hpp"

namespace algebraical::detail {

  //! \brief The degree of the smaller operand from which the integers' GCD is the multimodular one rather than the
  //!        subresultant sequence's (measured with 8-bit coefficients: 1.4 times faster at 8, 0.6 times at 4; with
  //!        60-bit ones, faster from 3).
  inline constexpr std::int64_t modular_gcd_degree {8};

  //! \brief The degree of the smaller operand from which the integers' resultant is the multimodular one rather than
  //!        the subresultant sequence's (measured: as fast at 8 with 60-bit coefficients, 1.6 times faster with 8-bit
  //!        ones, 8 times at 100 and 200).
  inline constexpr std::int64_t modular_resultant_degree {8};

  //! \brief The bits by which the CRT's balanced value must fall short of the moduli's product to be tried before it
  //!        repeats: a wrong value has its coefficients spread over the whole range, so short by 16 bits with odds
  //!        below `2^−16` each.
  inline constexpr std::size_t modular_gcd_margin {16};

  /*!
   * \brief The quotient over the integers when it is exact: long division in which every leading coefficient must
   *        divide, after a first test on the constant terms.
   * \param[in] a The dividend.
   * \param[in] b The divisor, nonzero.
   * \return `a / b` when `b` divides `a` in `Z[x]`, nothing otherwise.
   */
  [[nodiscard]] constexpr std::optional<polynomial<integer>> divide_if_exact(const polynomial<integer>& a,
                                                                             const polynomial<integer>& b)
  {
    if (a.is_zero()) {
      return a;
    }
    const std::vector<integer>& divisor {b.coefficients()};
    const std::size_t           n       {divisor.size()};
    const integer&              low     {b.coefficient(0)};
    if (a.coefficients().size() < n || (!low.is_zero() && !(a.coefficient(0) % low).is_zero())) {
      return std::nullopt;
    }
    std::vector<integer> r {a.coefficients()};
    std::vector<integer> q(r.size() - n + 1);
    for (std::size_t i {q.size()}; i > 0; --i) {
      const std::size_t        at   {i - 1};
      const quotient_remainder step {div_rem(r[at + n - 1], divisor.back(), rounding::toward_zero)};
      if (!step.remainder.is_zero()) {
        return std::nullopt;
      }
      for (std::size_t j {0}; j + 1 < n; ++j) {
        r[at + j] -= step.quotient * divisor[j];
      }
      q[at] = step.quotient;
    }
    for (std::size_t j {0}; j + 1 < n; ++j) {
      if (!r[j].is_zero()) {
        return std::nullopt;
      }
    }
    return polynomial<integer> {std::move(q)};
  }

  //! \brief A polynomial modulo a prime without its zero leading coefficients. \param[in,out] a Its coefficients,
  //!        from the constant up.
  constexpr void word_trim(std::vector<limb>& a)
  {
    while (!a.empty() && a.back() == 0) {
      a.pop_back();
    }
  }

  /*!
   * \brief The remainder of a polynomial by another modulo a prime, in place.
   * \param[in,out] a The dividend's coefficients, from the constant up, trimmed; the remainder's on return.
   * \param[in] b The divisor's, trimmed, nonzero. \param[in] modulus The prime, below `2^63`.
   * \param[in] stop Polled at each step, which removes the leading term.
   * \throws algebraical::stopped when `stop` is set.
   */
  constexpr void word_rem(std::vector<limb>&                a,
                          const std::vector<limb>&          b,
                          const ntheory::detail::modulus64& modulus,
                          stop_flag                         stop = nullptr)
  {
    const limb        p       {modulus.value};
    const std::size_t n       {b.size()};
    const limb        inverse {word_inverse(b.back(), p)};
    while (a.size() >= n) {
      detail::throw_if_stopped(stop);
      // a ← a − (lc(a) / lc(b)) · x^shift · b, its leading coefficient then zero.
      const shoup_factor factor {shoup(modulus.mul(a.back(), inverse), modulus)};
      limb*              top    {a.data() + (a.size() - n)};
      for (std::size_t j {0}; j + 1 < n; ++j) {
        top[j] = sub_mod(top[j], shoup_mul(factor, b[j], p), p);
      }
      a.pop_back();
      word_trim(a);
    }
  }

  /*!
   * \brief The monic GCD of two polynomials modulo a prime, by Euclid's algorithm.
   * \param[in] a,b Their coefficients, from the constant up, trimmed, nonzero. \param[in] modulus The prime.
   * \param[in] stop Polled at each step of each remainder. \return The GCD's coefficients, monic.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<limb> word_gcd(std::vector<limb>                 a,
                                                     std::vector<limb>                 b,
                                                     const ntheory::detail::modulus64& modulus,
                                                     stop_flag                         stop = nullptr)
  {
    while (!b.empty()) {
      word_rem(a, b, modulus, stop);
      std::swap(a, b);
    }
    const limb p       {modulus.value};
    const limb inverse {word_inverse(a.back(), p)};
    for (limb& c : a) {
      c = modulus.mul(c, inverse);
    }
    return a;
  }

  /*!
   * \brief The coefficients of an integer polynomial modulo a prime, trimmed.
   * \param[out] out The residues, from the constant up. \param[in] a The polynomial. \param[in] p The prime.
   */
  constexpr void word_residues(std::vector<limb>&         out,
                               const polynomial<integer>& a,
                               limb                       p)
  {
    out.clear();
    for (const integer& c : a.coefficients()) {
      out.push_back(word_residue(c, p));
    }
    word_trim(out);
  }

  /*!
   * \brief The primitive part of an integer polynomial given by its coefficients, up to its sign.
   * \param[in] values The coefficients, from the constant up, not all zero.
   * \return It.
   */
  [[nodiscard]] constexpr polynomial<integer> primitive_values(std::vector<integer> values)
  {
    integer g {};
    for (const integer& c : values) {
      g = gcd(g, c);
    }
    for (integer& c : values) {
      c /= g;
    }
    return polynomial<integer> {std::move(values)};
  }

  /*!
   * \brief The GCD of two primitive integer polynomials by Brown's multimodular method: modulo each prime below
   *        `2^62` that divides neither leading coefficient, the monic GCD times `γ = gcd(lc u, lc v)`; a smaller degree
   *        than so far starts the CRT afresh, a larger one is skipped; once the balanced value repeats, or falls well
   *        below the moduli, its primitive part ends the search if it divides both.
   * \param[in] u,v The polynomials, primitive, of degree at least 1.
   * \return The GCD, primitive, up to its sign.
   */
  [[nodiscard]] constexpr polynomial<integer> modular_gcd(const polynomial<integer>& u,
                                                          const polynomial<integer>& v)
  {
    const integer                      lead    {gcd(u.leading(), v.leading())};
    std::size_t                        degree  {static_cast<std::size_t>(std::min(u.degree(), v.degree())) + 1};
    std::vector<integer>               values;
    std::vector<integer>               last;
    integer                            product {1};
    std::vector<limb>                  a;
    std::vector<limb>                  b;
    limb                               prime   {word_prime_start + 1};
    std::optional<polynomial<integer>> found;
    while (!found.has_value()) {
      prime = word_prime_below(prime);
      if (word_residue(u.leading(), prime) == 0 || word_residue(v.leading(), prime) == 0) {
        continue;
      }
      const ntheory::detail::modulus64 modulus {prime};
      word_residues(a, u, prime);
      word_residues(b, v, prime);
      const std::vector<limb> g {word_gcd(a, b, modulus)};
      const std::size_t       d {g.size() - 1};
      if (d == 0) {
        found = polynomial<integer> {1};
      }
      else if (d <= degree) {   // a larger degree: the prime divides a resultant, unlucky
        if (d < degree) {       // the primes before were unlucky
          degree = d;
          values.assign(d + 1, integer {});
          last.clear();
          product = integer {1};
        }
        const limb scale   {word_residue(lead, prime)};
        const limb inverse {word_inverse(ntheory::detail::residue(product, prime), prime)};
        for (std::size_t k {0}; k <= d; ++k) {
          garner_step(values[k], product, inverse, modulus.mul(g[k], scale), modulus);
        }
        product *= integer {prime};
        std::vector<integer> balanced {values};
        std::size_t          bits     {0};
        for (integer& c : balanced) {
          balance(c, product);
          bits = std::max(bits, c.bit_length());
        }
        // Tried once the value repeats, or at once when it is well below the moduli (the likely case of small GCDs).
        if (balanced == last || bits + modular_gcd_margin < product.bit_length()) {
          polynomial<integer> candidate {primitive_values(balanced)};
          if (divide_if_exact(u, candidate).has_value() && divide_if_exact(v, candidate).has_value()) {
            found = std::move(candidate);
          }
        }
        last = std::move(balanced);
      }
    }
    return std::move(found).value();
  }

  /*!
   * \brief The resultant of two polynomials modulo a prime, by Euclid's recurrence: `res(a, b) = (−1)^(deg a · deg
   *        b) · lc(b)^(deg a − deg r) · res(b, r)` for `r = a mod b`, and `res(a, c) = c^(deg a)` for a constant `c`.
   * \param[in] a,b Their coefficients, from the constant up, trimmed, nonzero. \param[in] modulus The prime.
   * \return The resultant modulo the prime.
   */
  [[nodiscard]] constexpr limb word_resultant(std::vector<limb>                 a,
                                              std::vector<limb>                 b,
                                              const ntheory::detail::modulus64& modulus)
  {
    const limb p      {modulus.value};
    limb       result {1};
    while (b.size() > 1 && result != 0) {
      const std::size_t m    {a.size() - 1};
      const std::size_t n    {b.size() - 1};
      const limb        lead {b.back()};
      word_rem(a, b, modulus);
      if (a.empty()) { // a common factor
        result = 0;
      }
      else {
        if ((m & n & 1U) != 0) {
          result = sub_mod(0, result, p);
        }
        result = modulus.mul(result, modulus.pow(lead, m - (a.size() - 1)));
        std::swap(a, b);
      }
    }
    return result == 0 ? 0 : modulus.mul(result, modulus.pow(b.back(), a.size() - 1));
  }

  //! \brief `⌈log2 ‖p‖⌉` or more: half the bits of the squared norm, rounded up. \param[in] p The polynomial.
  //! \return It.
  [[nodiscard]] constexpr std::size_t norm_bits(const polynomial<integer>& p)
  {
    integer squares {};
    for (const integer& c : p.coefficients()) {
      squares += c * c;
    }
    return (squares.bit_length() + 1) / 2;
  }

  /*!
   * \brief The resultant of two integer polynomials by the multimodular method: modulo the primes below `2^62` that
   *        divide neither leading coefficient, joined by the CRT until their product exceeds `2^(B + 1)`, `B` the
   *        bits of Hadamard's bound on Sylvester's matrix; then the residue in `(−M/2, M/2]`.
   * \param[in] a,b The polynomials, nonzero.
   * \return `res(a, b)`.
   */
  [[nodiscard]] constexpr integer multimodular_resultant(const polynomial<integer>& a,
                                                         const polynomial<integer>& b)
  {
    const auto        m       {static_cast<std::size_t>(a.degree())};
    const auto        n       {static_cast<std::size_t>(b.degree())};
    const std::size_t bound   {(n * norm_bits(a)) + (m * norm_bits(b)) + 1};
    integer           value   {};
    integer           product {1};
    std::vector<limb> u;
    std::vector<limb> v;
    limb              prime   {word_prime_start + 1};
    while (product.bit_length() <= bound) {
      prime = word_prime_below(prime);
      if (word_residue(a.leading(), prime) != 0 && word_residue(b.leading(), prime) != 0) {
        const ntheory::detail::modulus64 modulus {prime};
        word_residues(u, a, prime);
        word_residues(v, b, prime);
        garner_step(value, product, word_inverse(ntheory::detail::residue(product, prime), prime),
                    word_resultant(u, v, modulus), modulus);
        product *= integer {prime};
      }
    }
    balance(value, product);
    return value;
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_POLY_MODULAR_HPP
