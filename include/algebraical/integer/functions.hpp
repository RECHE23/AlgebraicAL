/*!
 * \file functions.hpp
 * \brief The functions of integers: powers and modular powers, the greatest common divisor (Lehmer's algorithm) with
 *        Bézout's coefficients, the least common multiple and the modular inverse, integer square and k-th roots,
 *        factorials and binomial coefficients.
 *
 *        Its one key idea: Lehmer's GCD runs Euclid's algorithm on the leading 62 bits of the operands, in machine
 *        words, for as long as those quotients are provably the true ones. It then applies the accumulated 2×2
 *        matrix to the full numbers in one pass, so most quotient steps cost no multiprecision work.
 */
#ifndef ALGEBRAICAL_INTEGER_FUNCTIONS_HPP
#define ALGEBRAICAL_INTEGER_FUNCTIONS_HPP

#include <cstddef>
#include <cstdint>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "natural.hpp"
#include "value.hpp"

namespace algebraical {

  //! \brief A greatest common divisor with Bézout's coefficients, `s · a + t · b = gcd`.
  struct bezout
  {
    integer gcd; //!< The greatest common divisor, never negative.
    integer s;   //!< The coefficient of `a`.
    integer t;   //!< The coefficient of `b`.
  };

  //! \brief An integer square root with its remainder, `n = root² + remainder`.
  struct root_remainder
  {
    integer root;      //!< `⌊√n⌋`.
    integer remainder; //!< `n - root²`, from 0 to `2 · root`.
  };

  namespace detail {

    //! \brief `⌊√n⌋` for a limb.
    //! \param[in] n The limb.
    //! \return Its integer square root.
    [[nodiscard]] constexpr limb isqrt_limb(limb n) noexcept
    {
      if (n < 2) {
        return n;
      }
      // Newton's iteration from 2^⌈w/2⌉ >= √n decreases strictly until it reaches ⌊√n⌋.
      limb x {limb {1} << ((bit_width(n) + 1) / 2)};
      limb y {(x + (n / x)) / 2};
      while (y < x) {
        x = y;
        y = (x + (n / x)) / 2;
      }
      return x;
    }

    //! \brief The 2×2 matrix of a run of Lehmer steps, `(u, v) ← (a·u + b·v, c·u + d·v)`; its entries alternate in
    //!        sign and stay below 2^62 in magnitude.
    struct lehmer_matrix
    {
      std::int64_t a; //!< Row 1, column 1.
      std::int64_t b; //!< Row 1, column 2.
      std::int64_t c; //!< Row 2, column 1.
      std::int64_t d; //!< Row 2, column 2.
    };

    //! \brief The matrix of Euclid's steps on the leading bits `u_hat >= v_hat` that agree with the true quotients
    //!        (Knuth, TAOCP vol. 2, 4.5.2, algorithm L): a step's quotient is kept only when both bounds of the
    //!        cosequence give the same one.
    //! \param[in] u_hat,v_hat The leading 62 bits of `u` and the bits of `v` at the same position.
    //! \return The matrix; the identity when no step is certain.
    [[nodiscard]] constexpr lehmer_matrix lehmer_steps(std::int64_t u_hat,
                                                       std::int64_t v_hat) noexcept
    {
      lehmer_matrix m {.a = 1, .b = 0, .c = 0, .d = 1};
      while (v_hat + m.c != 0 && v_hat + m.d != 0) {
        const std::int64_t q {(u_hat + m.a) / (v_hat + m.c)};
        if (q != (u_hat + m.b) / (v_hat + m.d)) {
          break;
        }
        const std::int64_t next_c {m.a - (q * m.c)};
        const std::int64_t next_d {m.b - (q * m.d)};
        const std::int64_t next_v {u_hat - (q * v_hat)};
        m.a   = m.c;
        m.b   = m.d;
        m.c   = next_c;
        m.d   = next_d;
        u_hat = v_hat;
        v_hat = next_v;
      }
      return m;
    }

    //! \brief `p · x + q · y` for multipliers of opposite signs (or zero), whose result the caller knows to be
    //!        nonnegative.
    //! \param[in] p,q The multipliers, below 2^63 in magnitude.
    //! \param[in] x,y The values, nonnegative.
    //! \return The combination.
    [[nodiscard]] constexpr integer combine(std::int64_t   p,
                                            const integer& x,
                                            std::int64_t   q,
                                            const integer& y)
    {
      return (x * p) + (y * q);
    }

    //! \brief The bits of `x` from `shift` up, as a limb (zero past the top).
    //! \param[in] x     The value.
    //! \param[in] shift The position.
    //! \return Those bits.
    [[nodiscard]] constexpr limb leading_bits(const integer& x,
                                              std::size_t    shift)
    {
      const integer shifted {x >> shift};
      return shifted.is_zero() ? limb {0} : shifted.limbs()[0];
    }

    //! \brief The GCD of two nonnegative integers by Lehmer's algorithm, with the coefficient of the first operand
    //!        when `with_cofactor` is set.
    //! \param[in] a,b           The operands, nonnegative.
    //! \param[in] with_cofactor Whether to track the coefficient `s` with `s · a ≡ gcd (mod b)`.
    //! \return The GCD and, when tracked, `s` (otherwise 0).
    [[nodiscard]] constexpr std::pair<integer, integer> lehmer_gcd(const integer& a,
                                                                   const integer& b,
                                                                   bool           with_cofactor)
    {
      integer u  {a};
      integer v  {b};
      integer su {1};
      integer sv {0};
      if (u < v) {
        std::swap(u, v);
        std::swap(su, sv);
      }
      while (!v.is_zero()) {
        if (!with_cofactor && v.limbs().size() == 1) {
          // One word left for v: one reduction of u, then the machine GCD.
          const limb w {v.limbs()[0]};
          return {integer {std::gcd(w, natural::mod_1(u.limbs(), w))}, integer {}};
        }
        lehmer_matrix m {.a = 1, .b = 0, .c = 0, .d = 1};
        if (u.limbs().size() > 1) {
          const std::size_t shift {u.bit_length() - 62};
          m = lehmer_steps(static_cast<std::int64_t>(leading_bits(u, shift)),
                           static_cast<std::int64_t>(leading_bits(v, shift)));
        }
        if (m.b == 0) {
          // No certain step: one full Euclidean step.
          quotient_remainder step {div_rem(u, v)};
          u = std::move(v);
          v = std::move(step.remainder);
          if (with_cofactor) {
            integer next {su - (step.quotient * sv)};
            su = std::move(sv);
            sv = std::move(next);
          }
        }
        else {
          integer next_u {combine(m.a, u, m.b, v)};
          integer next_v {combine(m.c, u, m.d, v)};
          u = std::move(next_u);
          v = std::move(next_v);
          if (with_cofactor) {
            integer next_su {(su * m.a) + (sv * m.b)};
            integer next_sv {(su * m.c) + (sv * m.d)};
            su = std::move(next_su);
            sv = std::move(next_sv);
          }
        }
      }
      return {u, with_cofactor ? su : integer {}};
    }
  } // namespace detail

  /*!
   * \brief `base^exponent`, by repeated squaring.
   * \param[in] base     The base.
   * \param[in] exponent The exponent; `0^0` is 1.
   * \return The power.
   * \throws std::length_error when the power has more bits than a `std::vector` of limbs can hold.
   */
  [[nodiscard]] constexpr integer pow(const integer& base,
                                      std::uint64_t  exponent)
  {
    integer result {1};
    if (exponent == 0) {
      return result;
    }
    if (base.is_zero() || base == 1) {
      return base;
    }
    if (base == -1) {
      return (exponent & 1U) != 0 ? base : result;
    }
    // |base| >= 2 here, so the power has at least (bit_length - 1) · exponent bits, bit_length - 1 >= 1; refused
    // past half the limbs a vector can hold.
    const std::size_t   bits     {base.bit_length() - 1};
    const std::uint64_t capacity {static_cast<std::uint64_t>(std::vector<limb> {}.max_size() / 2)};
    if (exponent / limb_bits > capacity / bits) {
      throw std::length_error {"pow: the power is too large"};
    }
    integer       square {base};
    std::uint64_t rest   {exponent};
    while (true) {
      if ((rest & 1U) != 0) {
        result *= square;
      }
      rest >>= 1U;
      if (rest == 0) {
        return result;
      }
      square = square * square;
    }
  }

  /*!
   * \brief The greatest common divisor, never negative; `gcd(0, 0)` is 0.
   * \param[in] a,b The operands.
   * \return The GCD.
   */
  [[nodiscard]] constexpr integer gcd(const integer& a,
                                      const integer& b)
  {
    return detail::lehmer_gcd(abs(a), abs(b), false).first;
  }

  /*!
   * \brief The greatest common divisor with Bézout's coefficients: `s · a + t · b = g`, `g >= 0`. The coefficients
   *        are those of the extended Euclidean algorithm, `|s| <= |b| / g` and `|t| <= |a| / g` when both operands
   *        are nonzero; `(0, 0)` gives `(0, 0, 0)`.
   * \param[in] a,b The operands.
   * \return The GCD and the coefficients.
   */
  [[nodiscard]] constexpr bezout gcdext(const integer& a,
                                        const integer& b)
  {
    const integer abs_a {abs(a)};
    const integer abs_b {abs(b)};
    auto [g, s] {detail::lehmer_gcd(abs_a, abs_b, true)};
    if (g.is_zero()) {
      return bezout {};
    }
    // s · |a| ≡ g (mod |b|): t follows exactly; with |b| = 0, g = |a| and s = 1.
    integer t {abs_b.is_zero() ? integer {} : (g - (s * abs_a)) / abs_b};
    if (a.is_negative()) {
      s = -s;
    }
    if (b.is_negative()) {
      t = -t;
    }
    return bezout {.gcd = std::move(g), .s = std::move(s), .t = std::move(t)};
  }

  /*!
   * \brief The least common multiple, never negative; 0 when either operand is 0.
   * \param[in] a,b The operands.
   * \return The LCM.
   */
  [[nodiscard]] constexpr integer lcm(const integer& a,
                                      const integer& b)
  {
    if (a.is_zero() || b.is_zero()) {
      return integer {};
    }
    return abs((a / gcd(a, b)) * b);
  }

  /*!
   * \brief The inverse of `a` modulo `m`: the `x` in `[0, m)` with `a · x ≡ 1 (mod m)`.
   * \param[in] a The value.
   * \param[in] m The modulus, positive.
   * \return The inverse, or nothing when `gcd(a, m) != 1`.
   * \throws std::domain_error when `m` is not positive.
   */
  [[nodiscard]] constexpr std::optional<integer> mod_inverse(const integer& a,
                                                             const integer& m)
  {
    if (m.sign() <= 0) {
      throw std::domain_error {"mod_inverse: the modulus must be positive"};
    }
    const integer residue {div_rem(a, m, rounding::euclidean).remainder};
    const bezout  e       {gcdext(residue, m)};
    if (e.gcd != 1) {
      return std::nullopt;
    }
    return div_rem(e.s, m, rounding::euclidean).remainder;
  }

  /*!
   * \brief `base^exponent mod modulus`, in `[0, modulus)`; a negative exponent raises the inverse of `base`.
   * \param[in] base     The base.
   * \param[in] exponent The exponent.
   * \param[in] modulus  The modulus, positive.
   * \return The modular power.
   * \throws std::domain_error when `modulus` is not positive, or when `exponent` is negative and `base` has no
   *         inverse modulo `modulus`.
   */
  [[nodiscard]] constexpr integer pow_mod(const integer& base,
                                          const integer& exponent,
                                          const integer& modulus)
  {
    if (modulus.sign() <= 0) {
      throw std::domain_error {"pow_mod: the modulus must be positive"};
    }
    if (modulus == 1) {
      return integer {};
    }
    integer b {div_rem(base, modulus, rounding::euclidean).remainder};
    if (exponent.is_negative()) {
      std::optional<integer> inverse {mod_inverse(b, modulus)};
      if (!inverse) {
        throw std::domain_error {"pow_mod: the base has no inverse modulo the modulus"};
      }
      b = std::move(*inverse);
    }
    integer           result {1};
    const std::size_t bits   {exponent.bit_length()};
    const integer     e      {abs(exponent)};
    for (std::size_t k {bits}; k > 0; --k) {
      result = (result * result) % modulus;
      if (e.test_bit(k - 1)) {
        result = (result * b) % modulus;
      }
    }
    return result;
  }

  /*!
   * \brief The integer square root `⌊√n⌋`, by Newton's iteration from an estimate of the leading word.
   * \param[in] n The value, nonnegative.
   * \return The root.
   * \throws std::domain_error when `n` is negative.
   */
  [[nodiscard]] constexpr integer isqrt(const integer& n)
  {
    if (n.is_negative()) {
      throw std::domain_error {"isqrt: negative argument"};
    }
    const std::size_t bits {n.bit_length()};
    if (bits <= limb_bits) {
      return integer {detail::isqrt_limb(n.is_zero() ? limb {0} : n.limbs()[0])};
    }
    // n < (top + 1) · 4^half, so (⌊√top⌋ + 1) · 2^half exceeds √n; Newton's iteration from above decreases strictly
    // to ⌊√n⌋.
    const std::size_t half {(bits - limb_bits + 1) / 2};
    const limb        top  {detail::leading_bits(n, 2 * half)};
    integer           x    {integer {detail::isqrt_limb(top) + 1} << half};
    integer           y    {(x + (n / x)) >> 1};
    while (y < x) {
      x = std::move(y);
      y = (x + (n / x)) >> 1;
    }
    return x;
  }

  /*!
   * \brief The integer square root with its remainder.
   * \param[in] n The value, nonnegative.
   * \return `⌊√n⌋` and `n - ⌊√n⌋²`.
   * \throws std::domain_error when `n` is negative.
   */
  [[nodiscard]] constexpr root_remainder isqrt_rem(const integer& n)
  {
    integer root      {isqrt(n)};
    integer remainder {n - (root * root)};
    return root_remainder {.root = std::move(root), .remainder = std::move(remainder)};
  }

  /*!
   * \brief Whether `n` is the square of an integer.
   * \param[in] n The value.
   * \return Whether it is a perfect square (never, for a negative value).
   */
  [[nodiscard]] constexpr bool is_perfect_square(const integer& n)
  {
    if (n.is_negative()) {
      return false;
    }
    // A square is 0, 1, 4 or 9 modulo 16: three quarters of the non-squares are refused without a root.
    const limb low {n.is_zero() ? limb {0} : n.limbs()[0] & 15U};
    if (low != 0 && low != 1 && low != 4 && low != 9) {
      return false;
    }
    return isqrt_rem(n).remainder.is_zero();
  }

  /*!
   * \brief The integer `k`-th root, truncated toward zero, by Newton's iteration from above.
   * \param[in] n The value; negative only for an odd `k`.
   * \param[in] k The degree, at least 1.
   * \return The root.
   * \throws std::domain_error when `k` is 0, or when `n` is negative and `k` even.
   */
  [[nodiscard]] constexpr integer iroot(const integer& n,
                                        std::uint64_t  k)
  {
    if (k == 0) {
      throw std::domain_error {"iroot: the degree must be positive"};
    }
    if (n.is_negative()) {
      if ((k & 1U) == 0) {
        throw std::domain_error {"iroot: even root of a negative argument"};
      }
      return -iroot(-n, k);
    }
    const std::size_t bits {n.bit_length()};
    if (k == 1 || n < 2) {
      return n;
    }
    if (k >= bits) {
      // 1 <= n < 2^bits <= 2^k.
      return integer {1};
    }
    // 2^⌈bits / k⌉ exceeds the root; x ← ((k - 1) x + n / x^(k-1)) / k then decreases strictly to it.
    const integer degree {k};
    integer       x      {integer {1} << ((bits + k - 1) / k)};
    integer       y      {((degree - 1) * x + (n / pow(x, k - 1))) / degree};
    while (y < x) {
      x = std::move(y);
      y = ((degree - 1) * x + (n / pow(x, k - 1))) / degree;
    }
    return x;
  }

  namespace detail {

    //! \brief The product of `factors[first, last)`, by halving: the operands of each product stay balanced.
    //! \param[in] factors     The factors.
    //! \param[in] first,last  The range, `first < last`.
    //! \return The product.
    [[nodiscard]] constexpr integer product_tree(const std::vector<limb>& factors,
                                                 std::size_t              first,
                                                 std::size_t              last)
    {
      if (last - first == 1) {
        return integer {factors[first]};
      }
      const std::size_t middle {first + ((last - first) / 2)};
      return product_tree(factors, first, middle) * product_tree(factors, middle, last);
    }
  } // namespace detail

  /*!
   * \brief `n!`: the factors packed into words while their product fits, then multiplied by halving.
   * \param[in] n The argument.
   * \return The factorial.
   */
  [[nodiscard]] constexpr integer factorial(std::uint64_t n)
  {
    std::vector<limb> factors;
    limb              word {1};
    for (std::uint64_t i {2}; i <= n; ++i) {
      if (mul_wide(word, i).high != 0) {
        factors.push_back(word);
        word = 1;
      }
      word *= i;
    }
    factors.push_back(word);
    return detail::product_tree(factors, 0, factors.size());
  }

  /*!
   * \brief The binomial coefficient `C(n, k)`, 0 for `k > n`, by the exact products `C(n, i) = C(n, i - 1) ·
   *        (n - i + 1) / i`.
   * \param[in] n,k The arguments.
   * \return The coefficient.
   */
  [[nodiscard]] constexpr integer binomial(std::uint64_t n,
                                           std::uint64_t k)
  {
    if (k > n) {
      return integer {};
    }
    const std::uint64_t smaller {k < n - k ? k : n - k};
    integer             result  {1};
    for (std::uint64_t i {1}; i <= smaller; ++i) {
      result *= integer {n - smaller + i};
      result /= integer {i};
    }
    return result;
  }
} // namespace algebraical

#endif // ALGEBRAICAL_INTEGER_FUNCTIONS_HPP
