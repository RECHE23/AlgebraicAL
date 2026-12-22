/*!
 * \file algebraical/integer/functions.hpp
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

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "natural.hpp"
#include "montgomery.hpp"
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

    //! \brief `⌊n / d⌋`, by comparisons when the quotient is below 4 (most of Euclid's quotients are 1 to 3, by the
    //!        Gauss–Kuzmin law, and three comparisons cost far less than a division).
    //! \param[in] n The dividend.
    //! \param[in] d The divisor, nonzero and below 2^62.
    //! \return The quotient.
    [[nodiscard]] constexpr limb small_quotient(limb n,
                                                limb d) noexcept
    {
      if ((n >> 2U) >= d) {
        return n / d;
      }
      return static_cast<limb>(n >= d) + static_cast<limb>(n >= 2 * d) + static_cast<limb>(n >= 3 * d);
    }

    //! \brief The matrix of Euclid's steps on the leading bits `u_hat >= v_hat` that agree with the true quotients
    //!        (Knuth, TAOCP vol. 2, 4.5.2, algorithm L): the remainder sequences of `(u_hat + 1, v_hat)` and
    //!        `(u_hat, v_hat + 1)` bound that of the true leading parts, and a step is kept only when both give the
    //!        same quotient. One division per step: the second sequence only checks the first one's quotient.
    //! \param[in] u_hat,v_hat The leading 62 bits of `u` and the bits of `v` at the same position.
    //! \return The matrix; the identity when no step is certain.
    [[nodiscard]] constexpr lehmer_matrix lehmer_steps(limb u_hat,
                                                       limb v_hat) noexcept
    {
      lehmer_matrix m      {.a = 1, .b = 0, .c = 0, .d = 1};
      limb          high_n {u_hat + 1};
      limb          high_d {v_hat};
      limb          low_n  {u_hat};
      limb          low_d  {v_hat + 1};
      while (high_d != 0) {
        const limb        q       {small_quotient(high_n, high_d)};
        const double_limb product {mul_wide(q, low_d)};
        const limb        low_r   {low_n - product.low};
        // q is also the other sequence's quotient when q · low_d <= low_n < (q + 1) · low_d (which a zero low_d
        // fails): the three tests folded into one.
        if ((product.high | static_cast<limb>(product.low > low_n) | static_cast<limb>(low_r >= low_d)) != 0) {
          break;
        }
        const limb         high_r {high_n - (q * high_d)};
        const auto         sq     {static_cast<std::int64_t>(q)};
        const std::int64_t next_c {m.a - (sq * m.c)};
        const std::int64_t next_d {m.b - (sq * m.d)};
        m.a    = m.c;
        m.b    = m.d;
        m.c    = next_c;
        m.d    = next_d;
        high_n = high_d;
        high_d = high_r;
        low_n  = low_d;
        low_d  = low_r;
      }
      return m;
    }

    //! \brief A natural number as its limbs, least significant first, with no leading zero limb.
    using magnitude = std::vector<limb>;

    //! \brief Drops the leading zero limbs of `x`.
    //! \param[in,out] x The number.
    constexpr void normalize(magnitude& x)
    {
      x.resize(natural::normalized_size(x));
    }

    //! \brief The bits of a magnitude from `shift` up, as a limb (zero past the top).
    //! \param[in] x     The magnitude.
    //! \param[in] shift The position.
    //! \return Those bits.
    [[nodiscard]] constexpr limb bits_from(natural::const_limbs x,
                                           std::size_t          shift) noexcept
    {
      const std::size_t word {shift / limb_bits};
      if (word >= x.size()) {
        return 0;
      }
      const std::size_t offset {shift % limb_bits};
      limb              bits   {x[word] >> offset};
      if (offset != 0 && word + 1 < x.size()) {
        bits |= x[word + 1] << (limb_bits - offset);
      }
      return bits;
    }

    //! \brief One limb of a running product `p · x[i] + carry`, the carry advanced.
    //! \param[in]     p     The multiplier.
    //! \param[in]     x     The limb.
    //! \param[in,out] carry The carry in; on return, the carry out.
    //! \return The low limb.
    [[nodiscard]] constexpr limb product_limb(limb  p,
                                              limb  x,
                                              limb& carry) noexcept
    {
      const double_limb product {mul_wide(p, x)};
      const limb        low     {product.low + carry};
      carry = product.high + static_cast<limb>(low < carry);
      return low;
    }

    //! \brief In one pass, `r1 = p1 · x − q1 · y` and `r2 = p2 · y − q2 · x`, two differences the caller knows to
    //!        be nonnegative and to fit `n` limbs: the portable form, the four products as independent carry chains,
    //!        which every compiler builds and the tests compare with \ref combine_differences.
    //! \param[out] r1,r2 The differences, normalised; their storage is reused.
    //! \param[in]  x,y   The magnitudes, padded to the same size `n`.
    //! \param[in]  p1,q1 The multipliers of the first difference.
    //! \param[in]  p2,q2 The multipliers of the second.
    constexpr void combine_differences_portable(std::vector<limb>&   r1,
                                                std::vector<limb>&   r2,
                                                natural::const_limbs x,
                                                natural::const_limbs y,
                                                limb                 p1,
                                                limb                 q1,
                                                limb                 p2,
                                                limb                 q2)
    {
      const std::size_t n {x.size()};
      r1.resize(n);
      r2.resize(n);
      limb carry_p1 {0};
      limb carry_q1 {0};
      limb carry_p2 {0};
      limb carry_q2 {0};
      limb borrow_1 {0};
      limb borrow_2 {0};
      for (std::size_t i {0}; i < n; ++i) {
        const limb plus_1  {product_limb(p1, x[i], carry_p1)};
        const limb minus_1 {product_limb(q1, y[i], carry_q1)};
        const limb plus_2  {product_limb(p2, y[i], carry_p2)};
        const limb minus_2 {product_limb(q2, x[i], carry_q2)};
        r1[i] = sub_with_borrow(plus_1, minus_1, borrow_1);
        r2[i] = sub_with_borrow(plus_2, minus_2, borrow_2);
      }
      r1.resize(natural::normalized_size(r1));
      r2.resize(natural::normalized_size(r2));
    }

    //! \brief In one pass, `r1 = a · x + b · y` and `r2 = c · x + d · y`, two sums the caller knows to fit `n`
    //!        limbs: the portable form, which every compiler builds and the tests compare with \ref combine_sums.
    //! \param[out] r1,r2   The sums, normalised; their storage is reused.
    //! \param[in]  x,y     The magnitudes, padded to the same size `n`, their top limb zero.
    //! \param[in]  a,b,c,d The multipliers.
    constexpr void combine_sums_portable(std::vector<limb>&   r1,
                                         std::vector<limb>&   r2,
                                         natural::const_limbs x,
                                         natural::const_limbs y,
                                         limb                 a,
                                         limb                 b,
                                         limb                 c,
                                         limb                 d)
    {
      const std::size_t n {x.size()};
      r1.resize(n);
      r2.resize(n);
      limb carry_a {0};
      limb carry_b {0};
      limb carry_c {0};
      limb carry_d {0};
      limb carry_1 {0};
      limb carry_2 {0};
      for (std::size_t i {0}; i < n; ++i) {
        const limb ax {product_limb(a, x[i], carry_a)};
        const limb by {product_limb(b, y[i], carry_b)};
        const limb cx {product_limb(c, x[i], carry_c)};
        const limb dy {product_limb(d, y[i], carry_d)};
        r1[i] = add_with_carry(ax, by, carry_1);
        r2[i] = add_with_carry(cx, dy, carry_2);
      }
      r1.resize(natural::normalized_size(r1));
      r2.resize(natural::normalized_size(r2));
    }

    //! \brief `r1 = p1 · x − q1 · y` and `r2 = p2 · y − q2 · x`, two differences the caller knows to be nonnegative
    //!        and to fit `n` limbs, for multipliers below 2^62. With a 128-bit type, each difference runs in one
    //!        accumulator: `p · x − q · y + carry` lies within ±2^127, and its high limb, read as signed, is the next
    //!        carry.
    //! \param[out] r1,r2 The differences, normalised; their storage is reused.
    //! \param[in]  x,y   The magnitudes, padded to the same size `n`.
    //! \param[in]  p1,q1 The multipliers of the first difference.
    //! \param[in]  p2,q2 The multipliers of the second.
    constexpr void combine_differences(std::vector<limb>&   r1,
                                       std::vector<limb>&   r2,
                                       natural::const_limbs x,
                                       natural::const_limbs y,
                                       limb                 p1,
                                       limb                 q1,
                                       limb                 p2,
                                       limb                 q2)
    {
#if defined(__SIZEOF_INT128__)
      const std::size_t n {x.size()};
      r1.resize(n);
      r2.resize(n);
      limb carry_1 {0};
      limb carry_2 {0};
      for (std::size_t i {0}; i < n; ++i) {
        const uint128 sum_1 {(static_cast<uint128>(p1) * x[i]) - (static_cast<uint128>(q1) * y[i]) +
                             static_cast<uint128>(static_cast<std::int64_t>(carry_1))};
        const uint128 sum_2 {(static_cast<uint128>(p2) * y[i]) - (static_cast<uint128>(q2) * x[i]) +
                             static_cast<uint128>(static_cast<std::int64_t>(carry_2))};
        r1[i]   = static_cast<limb>(sum_1);
        r2[i]   = static_cast<limb>(sum_2);
        carry_1 = static_cast<limb>(sum_1 >> limb_bits);
        carry_2 = static_cast<limb>(sum_2 >> limb_bits);
      }
      r1.resize(natural::normalized_size(r1));
      r2.resize(natural::normalized_size(r2));
#else
      combine_differences_portable(r1, r2, x, y, p1, q1, p2, q2);
#endif
    }

    //! \brief `r1 = a · x + b · y` and `r2 = c · x + d · y`, two sums the caller knows to fit `n` limbs, for
    //!        multipliers below 2^62. With a 128-bit type, each sum runs in one accumulator, which cannot overflow.
    //! \param[out] r1,r2   The sums, normalised; their storage is reused.
    //! \param[in]  x,y     The magnitudes, padded to the same size `n`, their top limb zero.
    //! \param[in]  a,b,c,d The multipliers.
    constexpr void combine_sums(std::vector<limb>&   r1,
                                std::vector<limb>&   r2,
                                natural::const_limbs x,
                                natural::const_limbs y,
                                limb                 a,
                                limb                 b,
                                limb                 c,
                                limb                 d)
    {
#if defined(__SIZEOF_INT128__)
      const std::size_t n {x.size()};
      r1.resize(n);
      r2.resize(n);
      limb carry_1 {0};
      limb carry_2 {0};
      for (std::size_t i {0}; i < n; ++i) {
        const uint128 sum_1 {(static_cast<uint128>(a) * x[i]) + (static_cast<uint128>(b) * y[i]) + carry_1};
        const uint128 sum_2 {(static_cast<uint128>(c) * x[i]) + (static_cast<uint128>(d) * y[i]) + carry_2};
        r1[i]   = static_cast<limb>(sum_1);
        r2[i]   = static_cast<limb>(sum_2);
        carry_1 = static_cast<limb>(sum_1 >> limb_bits);
        carry_2 = static_cast<limb>(sum_2 >> limb_bits);
      }
      r1.resize(natural::normalized_size(r1));
      r2.resize(natural::normalized_size(r2));
#else
      combine_sums_portable(r1, r2, x, y, a, b, c, d);
#endif
    }

    //! \brief The state of Lehmer's algorithm: the remainders `u >= v` of Euclid's sequence and, when tracked, the
    //!        magnitudes of their cofactors, whose signs alternate along the sequence.
    struct euclid_state
    {
      magnitude u;             //!< The larger remainder.
      magnitude v;             //!< The smaller remainder.
      magnitude su;            //!< `|s|` of `u`, with `s · a ≡ u (mod b)`.
      magnitude sv;            //!< `|s|` of `v`.
      bool      odd  {false};  //!< Whether `u` stands at an odd index of the sequence: `s` of `u` is then `−|su|`.
      magnitude first;         //!< Scratch.
      magnitude second;        //!< Scratch.
    };

    //! \brief One step of Euclid's algorithm, `(u, v) ← (v, u mod v)`, with the cofactors when tracked.
    //! \param[in,out] e             The state, `v` nonzero.
    //! \param[in]     with_cofactor Whether to update the cofactors.
    constexpr void euclid_step(euclid_state& e,
                               bool          with_cofactor)
    {
      magnitude& quotient {e.first};
      magnitude& rest     {e.second};
      quotient.assign(e.u.size() - e.v.size() + 1, 0);
      rest.assign(e.v.size(), 0);
      if (e.v.size() == 1) {
        rest[0] = natural::divrem_1(quotient, e.u, e.v[0]);
      }
      else {
        natural::divrem(quotient, rest, e.u, e.v);
      }
      normalize(rest);
      std::swap(e.u, e.v);
      std::swap(e.v, rest);
      if (with_cofactor) {
        // Cofactors alternate in sign, so s_{i+2} = s_i − q · s_{i+1} adds in magnitude.
        normalize(quotient);
        magnitude next(quotient.size() + e.sv.size() + 1, 0);
        if (!e.sv.empty()) {
          const natural::limbs product {natural::limbs {next}.first(quotient.size() + e.sv.size())};
          if (quotient.size() >= e.sv.size()) {
            natural::mul(product, quotient, e.sv);
          }
          else {
            natural::mul(product, e.sv, quotient);
          }
        }
        (void)natural::add(next, next, e.su);
        normalize(next);
        std::swap(e.su, e.sv);
        std::swap(e.sv, next);
        e.odd = !e.odd;
      }
    }

    //! \brief Applies the matrix of a run of `k >= 1` certain Lehmer steps to the state: `(u, v) ← (a·u + b·v,
    //!        c·u + d·v)`. Its entries alternate in sign, `b` having that of `(−1)^(k+1)`, so each new remainder is
    //!        a difference of two products, and each new cofactor a sum in magnitude.
    //! \param[in,out] e             The state.
    //! \param[in]     m             The matrix, `m.b != 0`.
    //! \param[in]     with_cofactor Whether to update the cofactors.
    constexpr void apply_matrix(euclid_state&        e,
                                const lehmer_matrix& m,
                                bool                 with_cofactor)
    {
      const bool odd_run {m.b > 0};
      const auto a       {static_cast<limb>(odd_run ? -m.a : m.a)};
      const auto b       {static_cast<limb>(odd_run ? m.b : -m.b)};
      const auto c       {static_cast<limb>(odd_run ? m.c : -m.c)};
      const auto d       {static_cast<limb>(odd_run ? -m.d : m.d)};
      // The new remainders are later terms of the sequence, below u: they fit u's limbs.
      e.v.resize(e.u.size());
      if (odd_run) {
        combine_differences(e.first, e.second, e.v, e.u, b, a, c, d);
      }
      else {
        combine_differences(e.first, e.second, e.u, e.v, a, b, d, c);
      }
      std::swap(e.u, e.first);
      std::swap(e.v, e.second);
      if (with_cofactor) {
        // The new cofactors are below 2^62 · (|su| + |sv|): one limb more than the longer one.
        const std::size_t n {std::max(e.su.size(), e.sv.size()) + 1};
        e.su.resize(n);
        e.sv.resize(n);
        combine_sums(e.first, e.second, e.su, e.sv, a, b, c, d);
        std::swap(e.su, e.first);
        std::swap(e.sv, e.second);
        e.odd = e.odd != odd_run;
      }
    }

    //! \brief The GCD of two nonnegative integers by Lehmer's algorithm, with the coefficient of the first operand
    //!        when `with_cofactor` is set. The remainders and cofactors live in limb vectors whose storage every
    //!        step reuses.
    //! \param[in] a,b           The operands, nonnegative.
    //! \param[in] with_cofactor Whether to track the coefficient `s` with `s · a ≡ gcd (mod b)`.
    //! \return The GCD and, when tracked, `s` (otherwise 0).
    [[nodiscard]] constexpr std::pair<integer, integer> lehmer_gcd(const integer& a,
                                                                   const integer& b,
                                                                   bool           with_cofactor)
    {
      euclid_state e {.u      = magnitude(a.limbs().begin(), a.limbs().end()),
                      .v      = magnitude(b.limbs().begin(), b.limbs().end()),
                      .su     = magnitude {1},
                      .sv     = magnitude {},
                      .odd    = false,
                      .first  = magnitude {},
                      .second = magnitude {}};
      if (natural::compare(e.u, e.v) < 0) {
        // (b, a) stands at index 1 of the sequence of (a, b), after a step of quotient 0.
        std::swap(e.u, e.v);
        std::swap(e.su, e.sv);
        e.odd = true;
      }
      while (!e.v.empty()) {
        if (!with_cofactor && e.v.size() == 1) {
          // One word left for v: one reduction of u, then the machine GCD.
          return {integer {std::gcd(e.v[0], natural::mod_1(e.u, e.v[0]))}, integer {}};
        }
        lehmer_matrix m {.a = 1, .b = 0, .c = 0, .d = 1};
        if (e.u.size() > 1) {
          const std::size_t shift {((e.u.size() - 1) * limb_bits) + bit_width(e.u.back()) - 62};
          m = lehmer_steps(bits_from(e.u, shift), bits_from(e.v, shift));
        }
        if (m.b == 0) {
          // No certain step: one full Euclidean step.
          euclid_step(e, with_cofactor);
        }
        else {
          apply_matrix(e, m, with_cofactor);
        }
      }
      if (!with_cofactor) {
        return {integer::from_limbs(e.u), integer {}};
      }
      integer s {integer::from_limbs(e.su)};
      if (e.odd) {
        s = -s;
      }
      return {integer::from_limbs(e.u), std::move(s)};
    }

    //! \brief Half-GCD on fewer limbs than this runs Lehmer's steps (the base case).
    inline constexpr std::size_t hgcd_base_limbs {80};

    //! \brief The GCD runs on half-GCD while the smaller operand has more limbs than this, then on Lehmer's steps.
    inline constexpr std::size_t gcd_hgcd_limbs {700};

    //! \brief As `gcd_hgcd_limbs`, for `gcdext`, whose half-GCD also carries the matrix and a cofactor.
    inline constexpr std::size_t gcdext_hgcd_limbs {200};

    /*!
     * \brief The matrix `M` of a run of reduction steps, `(a, b) = M · (α, β)`: nonnegative entries, determinant ±1
     *        (Möller, "On Schönhage's algorithm and subquadratic integer GCD computation", Math. Comp. 77, 2008).
     */
    struct hgcd_matrix
    {
      integer m11   {1};     //!< Row 1, column 1.
      integer m12;           //!< Row 1, column 2.
      integer m21;           //!< Row 2, column 1.
      integer m22   {1};     //!< Row 2, column 2.
      bool    odd   {false}; //!< Whether the determinant is −1.
      bool    moved {false}; //!< Whether a step was taken (otherwise, the identity).
    };

    //! \brief What `hgcd` returns: the matrix and the reduced pair.
    struct hgcd_result
    {
      hgcd_matrix m; //!< The matrix.
      integer     a; //!< The larger of the reduced pair.
      integer     b; //!< The smaller.
    };

    //! \brief `M ← M · [[q, 1], [1, 0]]`, one Euclid step of quotient `q`.
    //! \param[in,out] m The matrix.
    //! \param[in]     q The quotient.
    constexpr void push_quotient(hgcd_matrix&   m,
                                 const integer& q)
    {
      integer first  {(q * m.m11) + m.m12};
      integer second {(q * m.m21) + m.m22};
      m.m12   = std::move(m.m11);
      m.m22   = std::move(m.m21);
      m.m11   = std::move(first);
      m.m21   = std::move(second);
      m.odd   = !m.odd;
      m.moved = true;
    }

    //! \brief `M ← M · N`. \param[in,out] m The matrix. \param[in] n The other.
    constexpr void push_matrix(hgcd_matrix&       m,
                               const hgcd_matrix& n)
    {
      integer m11 {(m.m11 * n.m11) + (m.m12 * n.m21)};
      integer m12 {(m.m11 * n.m12) + (m.m12 * n.m22)};
      integer m21 {(m.m21 * n.m11) + (m.m22 * n.m21)};
      integer m22 {(m.m21 * n.m12) + (m.m22 * n.m22)};
      m.m11   = std::move(m11);
      m.m12   = std::move(m12);
      m.m21   = std::move(m21);
      m.m22   = std::move(m22);
      m.odd   = m.odd != n.odd;
      m.moved = true;
    }

    //! \brief `x mod 2^count`. \param[in] x The value, above `2^count`. \param[in] count The bit count.
    //! \return The low bits.
    [[nodiscard]] constexpr integer low_bits(const integer& x,
                                             std::size_t    count)
    {
      const natural::const_limbs limbs {x.limbs()};
      const std::size_t          words {count / limb_bits};
      magnitude                  low(limbs.begin(), limbs.begin() + static_cast<std::ptrdiff_t>(words + 1));
      const auto                 bits  {static_cast<unsigned>(count % limb_bits)};
      low.back() &= (limb {1} << bits) - 1U;
      return integer::from_limbs(low);
    }

    /*!
     * \brief One half of `hgcd`: the pair's leading part from bit `p` up reduced recursively, its matrix `N`
     *        applied to the pair, then the larger first (a swap of `M`'s columns when needed). Since
     *        `(high_a, high_b) = N · (α₁, β₁)`, `N⁻¹ · (a, b) = 2^p · (α₁, β₁) + N⁻¹ · (low_a, low_b)`: the products
     *        take only the `p` low bits.
     * \param[in,out] m     The running matrix, which takes `N` when tracked.
     * \param[in,out] a     The first of the pair, `a >= b`.
     * \param[in,out] b     The second of the pair.
     * \param[in]     p     The split.
     * \param[in]     track Whether to accumulate the matrix.
     * \param[in]     base  The size below which \ref hgcd runs its base case.
     */
    constexpr void hgcd_half(hgcd_matrix& m,
                             integer&     a,
                             integer&     b,
                             std::size_t  p,
                             bool         track,
                             std::size_t  base);

    //! \brief One Euclid step `(a, b) ← (b, a mod b)`, taken only when `a mod b` stays above `floor`.
    //! \param[in,out] m     The running matrix.
    //! \param[in,out] a,b   The pair, `a >= b > floor`.
    //! \param[in]     floor The bound.
    //! \param[in]     track Whether to accumulate the matrix.
    //! \return Whether the step was taken.
    constexpr bool bounded_step(hgcd_matrix&   m,
                                integer&       a,
                                integer&       b,
                                const integer& floor,
                                bool           track)
    {
      quotient_remainder step {div_rem(a, b)};
      if (step.remainder <= floor) {
        return false;
      }
      if (track) {
        push_quotient(m, step.quotient);
      }
      m.moved = true;
      a       = std::move(b);
      b       = std::move(step.remainder);
      return true;
    }

    //! \brief The state of `hgcd_base`: the remainders `u >= v` and both columns of cofactors, so that
    //!        `(a, b) = M · (u, v)` with `M = [[tv, tu], [sv, su]]` (`s` the cofactors of `a`, `t` those of `b`).
    struct hgcd_state
    {
      magnitude u;             //!< The larger remainder.
      magnitude v;             //!< The smaller remainder.
      magnitude su;            //!< `|s|` of `u`.
      magnitude sv;            //!< `|s|` of `v`.
      magnitude tu;            //!< `|t|` of `u`.
      magnitude tv;            //!< `|t|` of `v`.
      bool      odd   {false}; //!< Whether `det M = −1`.
      bool      moved {false}; //!< Whether a step was taken.
      magnitude first;         //!< Scratch.
      magnitude second;        //!< Scratch.
    };

    //! \brief `(x, y) ← (y, q · y + x)`, the cofactors' step of a quotient `q`.
    //! \param[in,out] x,y      The cofactors.
    //! \param[in]     quotient The quotient, normalised.
    //! \param[out]    next     Scratch.
    constexpr void cofactor_step(magnitude&           x,
                                 magnitude&           y,
                                 natural::const_limbs quotient,
                                 magnitude&           next)
    {
      next.assign(quotient.size() + y.size() + 1, 0);
      if (!y.empty()) {
        const natural::limbs product {natural::limbs {next}.first(quotient.size() + y.size())};
        if (quotient.size() >= y.size()) {
          natural::mul(product, quotient, y);
        }
        else {
          natural::mul(product, y, quotient);
        }
      }
      (void)natural::add(next, next, x);
      normalize(next);
      std::swap(x, y);
      std::swap(y, next);
    }

    //! \brief The base case of `hgcd`: Lehmer's runs of certain steps, each kept only when the new `v` stays above
    //!        `floor`, then single steps; in place, as \ref lehmer_gcd, with both columns of cofactors.
    //! \param[in,out] a,b   The pair, `a >= b > floor`; on return, the reduced pair.
    //! \param[in]     floor The bound.
    //! \return The matrix of the steps.
    constexpr hgcd_matrix hgcd_base(integer&       a,
                                    integer&       b,
                                    const integer& floor)
    {
      const natural::const_limbs bound {floor.limbs()};
      hgcd_state                 e     {.u      = magnitude(a.limbs().begin(), a.limbs().end()),
                                        .v      = magnitude(b.limbs().begin(), b.limbs().end()),
                                        .su     = magnitude {1},
                                        .sv     = magnitude {},
                                        .tu     = magnitude {},
                                        .tv     = magnitude {1},
                                        .odd    = false,
                                        .moved  = false,
                                        .first  = magnitude {},
                                        .second = magnitude {}};
      magnitude                  quotient;
      magnitude                  scratch;
      while (true) {
        lehmer_matrix m {.a = 1, .b = 0, .c = 0, .d = 1};
        if (e.u.size() > 1) {
          const std::size_t shift {((e.u.size() - 1) * limb_bits) + bit_width(e.u.back()) - 62};
          m = lehmer_steps(bits_from(e.u, shift), bits_from(e.v, shift));
        }
        if (m.b != 0) {
          const bool odd_run {m.b > 0};
          const auto ma      {static_cast<limb>(odd_run ? -m.a : m.a)};
          const auto mb      {static_cast<limb>(odd_run ? m.b : -m.b)};
          const auto mc      {static_cast<limb>(odd_run ? m.c : -m.c)};
          const auto md      {static_cast<limb>(odd_run ? -m.d : m.d)};
          e.v.resize(e.u.size());
          if (odd_run) {
            combine_differences(e.first, e.second, e.v, e.u, mb, ma, mc, md);
          }
          else {
            combine_differences(e.first, e.second, e.u, e.v, ma, mb, md, mc);
          }
          normalize(e.v);
          if (natural::compare(e.second, bound) > 0) {
            std::swap(e.u, e.first);
            std::swap(e.v, e.second);
            const std::size_t ns {std::max(e.su.size(), e.sv.size()) + 1};
            e.su.resize(ns);
            e.sv.resize(ns);
            combine_sums(e.first, e.second, e.su, e.sv, ma, mb, mc, md);
            std::swap(e.su, e.first);
            std::swap(e.sv, e.second);
            const std::size_t nt {std::max(e.tu.size(), e.tv.size()) + 1};
            e.tu.resize(nt);
            e.tv.resize(nt);
            combine_sums(e.first, e.second, e.tu, e.tv, ma, mb, mc, md);
            std::swap(e.tu, e.first);
            std::swap(e.tv, e.second);
            e.odd   = e.odd != odd_run;
            e.moved = true;
            continue;
          }
        }
        // One full step, when its remainder stays above the bound.
        quotient.assign(e.u.size() - e.v.size() + 1, 0);
        e.second.assign(e.v.size(), 0);
        if (e.v.size() == 1) {
          e.second[0] = natural::divrem_1(quotient, e.u, e.v[0]);
        }
        else {
          natural::divrem(quotient, e.second, e.u, e.v);
        }
        normalize(e.second);
        if (natural::compare(e.second, bound) <= 0) {
          break;
        }
        std::swap(e.u, e.v);
        std::swap(e.v, e.second);
        normalize(quotient);
        cofactor_step(e.su, e.sv, quotient, scratch);
        cofactor_step(e.tu, e.tv, quotient, scratch);
        e.odd   = !e.odd;
        e.moved = true;
      }
      a                          = integer::from_limbs(e.u);
      b                          = integer::from_limbs(e.v);
      return hgcd_matrix {.m11   = integer::from_limbs(e.tv),
                          .m12   = integer::from_limbs(e.tu),
                          .m21   = integer::from_limbs(e.sv),
                          .m22   = integer::from_limbs(e.su),
                          .odd   = e.odd,
                          .moved = e.moved};
    }

    /*!
     * \brief Half-GCD (Möller, 2008): the matrix `M` of the steps of Euclid's algorithm on `(a, b)` that keep both
     *        remainders above `2^s`, `s = ⌊n / 2⌋ + 1` for `a` of `n` bits, applied to `(a, b)`.
     *
     *        The leading part of `(a, b)` from bit `p` up, reduced recursively above `2^s'` (`s'` that of its own
     *        size), gives a matrix whose entries are below `2^(n' − s')`; applied to the whole pair, it leaves both
     *        remainders above `2^(p + s' − 1)`, the error of the low parts being smaller. Choosing `p` so that
     *        `p + s' − 1 >= s` makes the result valid for `(a, b)` itself: once with the top half, once more after a
     *        step, and single steps finish.
     *
     *        The pair comes by value and goes back in the result: a recursive call that read, through a reference,
     *        the caller's object of the same declaration it is constructing trips MSVC's constant evaluation.
     * \param[in] a,b   The pair, `a >= b >= 0`.
     * \param[in] track Whether to return `M` (the GCD only needs the reduced pair).
     * \param[in] base  The size, in limbs, below which the base case runs.
     * \return `M` (the identity when `b <= 2^s`; when not tracked, only its `moved` flag) and `M⁻¹ · (a, b)`, the
     *         larger first.
     */
    constexpr hgcd_result hgcd(integer     a,
                               integer     b,
                               bool        track,
                               std::size_t base)
    {
      const std::size_t s     {(a.bit_length() / 2) + 1};
      const integer     floor {integer {1} << s};
      hgcd_matrix       m;
      if (b > floor) {
        if (a.limbs().size() < base) {
          m = hgcd_base(a, b, floor);
        }
        else {
          hgcd_half(m, a, b, s, track, base);
          if (bounded_step(m, a, b, floor, track)) {
            // a has n2 <= n bits; with p = 2s + 1 − n2 its leading part has 2(n2 − s) − 1 bits, so s' = n2 − s.
            hgcd_half(m, a, b, (2 * s) + 1 - a.bit_length(), track, base);
            while (bounded_step(m, a, b, floor, track)) {}
          }
        }
      }
      return hgcd_result {.m = std::move(m), .a = std::move(a), .b = std::move(b)};
    }

    constexpr void hgcd_half(hgcd_matrix& m,
                             integer&     a,
                             integer&     b,
                             std::size_t  p,
                             bool         track,
                             std::size_t  base)
    {
      integer            high_a  {a >> p};
      integer            high_b  {b >> p};
      const hgcd_result  reduced {hgcd(std::move(high_a), std::move(high_b), true, base)};
      const hgcd_matrix& n       {reduced.m};
      if (!n.moved) {
        return;
      }
      const integer low_a {low_bits(a, p)};
      const integer low_b {low_bits(b, p)};
      integer       x     {(n.m22 * low_a) - (n.m12 * low_b)};
      integer       y     {(n.m11 * low_b) - (n.m21 * low_a)};
      if (n.odd) {
        x = -x;
        y = -y;
      }
      a       = (reduced.a << p) + x;
      b       = (reduced.b << p) + y;
      m.moved = true;
      if (track) {
        push_matrix(m, n);
      }
      if (a < b) {
        std::swap(a, b);
        std::swap(m.m11, m.m12);
        std::swap(m.m21, m.m22);
        m.odd = !m.odd;
      }
    }

    //! \brief The GCD of two nonnegative integers: half-GCD and one Euclid step while the smaller has more than `top`
    //!        limbs, each round halving the size, then Lehmer's algorithm.
    //! \param[in] a,b  The operands, nonnegative.
    //! \param[in] top  The size, in limbs, down to which half-GCD runs.
    //! \param[in] base The size below which half-GCD runs its base case.
    //! \return The GCD.
    [[nodiscard]] constexpr integer subquadratic_gcd(integer     a,
                                                     integer     b,
                                                     std::size_t top  = gcd_hgcd_limbs,
                                                     std::size_t base = hgcd_base_limbs)
    {
      if (a < b) {
        std::swap(a, b);
      }
      while (b.limbs().size() > top) {
        hgcd_result reduced {hgcd(std::move(a), std::move(b), false, base)};
        a = std::move(reduced.a);
        b = std::move(reduced.b);
        integer rest {a % b};
        a = std::move(b);
        b = std::move(rest);
      }
      return lehmer_gcd(a, b, false).first;
    }

    //! \brief The GCD of two nonnegative integers with the coefficient `s` of the first, `s · a ≡ gcd (mod b)`: as
    //!        `subquadratic_gcd`, each round's matrix `M` (`(u, v) = M · (u', v')`) carrying the coefficients of `a`
    //!        in the pair by `M⁻¹ = det M · [[m22, −m12], [−m21, m11]]`, then Lehmer's algorithm, whose coefficients
    //!        of its own pair combine with them. Half-GCD's corrections are not all Euclid's steps, so the result is
    //!        one of the coefficients, which differ by multiples of `m = b / gcd`: Euclid's is the one in
    //!        `(−m/2, m/2]` (the bound `|s| <= m/2` of the extended Euclidean algorithm, `+1` at the tie `m = 2`).
    //! \param[in] a,b  The operands, nonnegative.
    //! \param[in] top  The size, in limbs, down to which half-GCD runs.
    //! \param[in] base The size below which half-GCD runs its base case.
    //! \return The GCD and `s`.
    [[nodiscard]] constexpr std::pair<integer, integer> subquadratic_gcdext(integer     a,
                                                                            integer     b,
                                                                            std::size_t top  = gcdext_hgcd_limbs,
                                                                            std::size_t base = hgcd_base_limbs)
    {
      const integer modulus {b};
      // u ≡ cu · a and v ≡ cv · a, modulo the original b.
      integer cu            {1};
      integer cv;
      if (a < b) {
        std::swap(a, b);
        std::swap(cu, cv);
      }
      while (b.limbs().size() > top) {
        hgcd_result reduced {hgcd(std::move(a), std::move(b), true, base)};
        a = std::move(reduced.a);
        b = std::move(reduced.b);
        if (reduced.m.moved) {
          integer next_u {(reduced.m.m22 * cu) - (reduced.m.m12 * cv)};
          integer next_v {(reduced.m.m11 * cv) - (reduced.m.m21 * cu)};
          if (reduced.m.odd) {
            next_u = -next_u;
            next_v = -next_v;
          }
          cu = std::move(next_u);
          cv = std::move(next_v);
        }
        quotient_remainder step {div_rem(a, b)};
        a = std::move(b);
        b = std::move(step.remainder);
        integer next {cu - (step.quotient * cv)};
        cu = std::move(cv);
        cv = std::move(next);
      }
      auto [g, s] {lehmer_gcd(a, b, true)};
      // g = s · u + t · v, t exact (t = 0 when v = 0, where g = u and s = 1).
      integer t;
      if (!b.is_zero()) {
        t = (g - (s * a)) / b;
      }
      integer coefficient {(s * cu) + (t * cv)};
      if (!modulus.is_zero()) {
        const integer period {modulus / g};
        coefficient = div_rem(coefficient, period, rounding::euclidean).remainder;
        if ((coefficient << 1U) > period) {
          coefficient -= period;
        }
      }
      return {std::move(g), std::move(coefficient)};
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
      if ((exponent & 1U) != 0) {
        return base;
      }
      return result;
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
    const natural::const_limbs x {a.limbs()};
    const natural::const_limbs y {b.limbs()};
    if (x.size() > detail::gcd_hgcd_limbs && y.size() > detail::gcd_hgcd_limbs) {
      return detail::subquadratic_gcd(abs(a), abs(b));
    }
    if (x.size() > 1 && y.size() > 1) {
      return detail::lehmer_gcd(abs(a), abs(b), false).first;
    }
    // An operand on one word (or zero): one reduction of the other, then the machine GCD; gcd(0, b) = |b|.
    const natural::const_limbs small {x.size() <= 1 ? x : y};
    const natural::const_limbs large {x.size() <= 1 ? y : x};
    if (small.empty()) {
      return integer::from_limbs(large);
    }
    return integer {std::gcd(small[0], natural::mod_1(large, small[0]))};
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
    // An if, not a conditional expression: MSVC's constant evaluation mishandles one whose operands are temporaries
    // holding integers.
    std::pair<integer, integer> found;
    if (abs_a.limbs().size() > detail::gcdext_hgcd_limbs && abs_b.limbs().size() > detail::gcdext_hgcd_limbs) {
      found = detail::subquadratic_gcdext(abs_a, abs_b);
    }
    else {
      found = detail::lehmer_gcd(abs_a, abs_b, true);
    }
    auto [g, s] {std::move(found)};
    if (g.is_zero()) {
      return bezout {};
    }
    // s · |a| ≡ g (mod |b|): t follows exactly; with |b| = 0, g = |a| and s = 1.
    integer t;
    if (!abs_b.is_zero()) {
      t = (g - (s * abs_a)) / abs_b;
    }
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

  namespace detail {

    //! \brief The window of `pow_mod_window`, in bits, for an exponent of `bits` bits: the table's `2^w`
    //!        products against one product every `w` bits. \param[in] bits The exponent's length. \return `w`.
    [[nodiscard]] constexpr std::size_t pow_window(std::size_t bits) noexcept
    {
      std::size_t window {1};
      for (const std::size_t from : {24U, 80U, 240U, 672U}) {
        window += static_cast<std::size_t>(bits >= from);
      }
      return window;
    }

    /*!
     * \brief `base^exponent` in an arithmetic modulo `n`, by fixed windows from the top: `w` squarings, then one
     *        product by the table's entry for the next `w` bits of the exponent.
     * \param[in,out] ring     The arithmetic.
     * \param[in]     base     The base, in `[0, n)`.
     * \param[in]     exponent The exponent, nonnegative.
     * \return The power, as a residue.
     */
    template <typename Ring>
    [[nodiscard]] constexpr typename Ring::residue pow_mod_window(Ring&          ring,
                                                                  const integer& base,
                                                                  const integer& exponent)
    {
      using residue = typename Ring::residue;
      const std::size_t    bits              {exponent.bit_length()};
      const std::size_t    window            {pow_window(bits)};
      std::vector<residue> table(std::size_t {1} << window);
      table[0] = ring.from(integer {1});
      table[1] = ring.from(base);
      for (std::size_t i {2}; i < table.size(); ++i) {
        table[i] = table[1];
        ring.mul(table[i], table[i - 1], table[1]);
      }
      residue result {table[0]};
      // The digits of w bits, the top one possibly shorter.
      for (std::size_t top {((bits + window - 1) / window) * window}; top > 0; top -= window) {
        std::size_t digit {0};
        for (std::size_t j {0}; j < window; ++j) {
          ring.sqr(result, result);
          digit = (digit << 1U) | static_cast<std::size_t>(exponent.test_bit(top - 1 - j));
        }
        if (digit != 0) {
          ring.mul(result, result, table[digit]);
        }
      }
      return result;
    }
  } // namespace detail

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
    // Montgomery's form for the odd moduli it serves; a product and a division otherwise.
    const integer e {abs(exponent)};
    if (modulus.is_odd() && modulus.limbs().size() <= detail::montgomery_limbs) {
      detail::montgomery_ring ring {modulus};
      return ring.value(detail::pow_mod_window(ring, b, e));
    }
    detail::division_ring ring {.modulus = modulus};
    return detail::pow_mod_window(ring, b, e);
  }

  namespace detail {
    //! \brief The size, in bits, from which `isqrt_rem` uses Zimmermann's recursive square root.
    inline constexpr std::size_t karatsuba_sqrt_bits {2048};

    /*!
     * \brief `⌊√n⌋` for `n ≥ 0` by Newton's iteration from above, which decreases strictly to it: from
     *        `(⌊√(n / 4^q)⌋ + 1) · 2^q`, `q` a quarter of `n`'s bits, past four limbs (it exceeds √n by less than
     *        `2^q`, so that one step leaves less than a unit and a second confirms it), from the leading word below.
     * \param[in] n The value. \return The root.
     */
    [[nodiscard]] constexpr integer newton_isqrt(const integer& n)
    {
      const std::size_t bits {n.bit_length()};
      if (bits <= limb_bits) {
        return integer {isqrt_limb(n.is_zero() ? limb {0} : n.limbs()[0])};
      }
      integer x {};
      if (bits >= 4 * limb_bits) {
        const std::size_t quarter {bits / 4};
        x = (newton_isqrt(n >> (2 * quarter)) + integer {1}) << quarter;
      }
      else { // n < (top + 1) · 4^half
        const std::size_t half {(bits - limb_bits + 1) / 2};
        const limb        top  {bits_from(n.limbs(), 2 * half)};
        x = integer {isqrt_limb(top) + 1} << half;
      }
      integer y {(x + (n / x)) >> 1};
      while (y < x) {
        x = std::move(y);
        y = (x + (n / x)) >> 1;
      }
      return x;
    }

    /*!
     * \brief `⌊√n⌋` and its remainder for `n ≥ 0` by Zimmermann's recursive square root ("Karatsuba Square Root",
     *        1999): `n · 4^c = a₃B³ + a₂B² + a₁B + a₀`, `B = 2^k`, normalised so that `a₃ ≥ B/4`; the root `s'` and
     *        remainder `r'` of `a₃B + a₂`, then `(q, u) = divmod(r'B + a₁, 2s')`, `s = s'B + q`, `r = uB + a₀ − q²`,
     *        corrected once when negative. About one division of half the size and one square of a quarter, against
     *        Newton's two divisions of every size.
     * \param[in] n The value. \return The root and remainder.
     */
    [[nodiscard]] constexpr root_remainder karatsuba_sqrt_rem(const integer& n)
    {
      const std::size_t bits {n.bit_length()};
      if (bits < karatsuba_sqrt_bits) {
        integer root      {newton_isqrt(n)};
        integer remainder {n - (root * root)};
        return root_remainder {.root = std::move(root), .remainder = std::move(remainder)};
      }
      const std::size_t        k     {(bits + 3) / 4};
      const std::size_t        c     {((4 * k) - bits) / 2}; // n · 4^c has 4k − 1 or 4k bits
      const integer            m     {n << (2 * c)};
      const integer            upper {m >> k};
      const integer            high  {upper >> k};
      const integer            a0    {m - (upper << k)};
      const integer            a1    {upper - (high << k)};
      const root_remainder     top   {karatsuba_sqrt_rem(high)};
      const quotient_remainder step  {div_rem((top.remainder << k) + a1, top.root << 1U)};
      integer                  s     {(top.root << k) + step.quotient};
      integer                  r     {(step.remainder << k) + a0 - (step.quotient * step.quotient)};
      if (r.is_negative()) {
        r += (s << 1U) - integer {1};
        --s;
      }
      if (c != 0) {
        s >>= c;
        r   = n - (s * s);
      }
      return root_remainder {.root = std::move(s), .remainder = std::move(r)};
    }
  } // namespace detail

  /*!
   * \brief The integer square root `⌊√n⌋`: Newton's iteration below 2048 bits, Zimmermann's recursive square root
   *        from there.
   * \param[in] n The value, nonnegative.
   * \return The root.
   * \throws std::domain_error when `n` is negative.
   */
  [[nodiscard]] constexpr integer isqrt(const integer& n)
  {
    if (n.is_negative()) {
      throw std::domain_error {"isqrt: negative argument"};
    }
    if (n.bit_length() < detail::karatsuba_sqrt_bits) {
      return detail::newton_isqrt(n);
    }
    return detail::karatsuba_sqrt_rem(n).root;
  }

  /*!
   * \brief The integer square root with its remainder.
   * \param[in] n The value, nonnegative.
   * \return `⌊√n⌋` and `n - ⌊√n⌋²`.
   * \throws std::domain_error when `n` is negative.
   */
  [[nodiscard]] constexpr root_remainder isqrt_rem(const integer& n)
  {
    if (n.is_negative()) {
      throw std::domain_error {"isqrt_rem: negative argument"};
    }
    return detail::karatsuba_sqrt_rem(n);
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
    integer       x      {integer {1} << static_cast<std::size_t>((bits + k - 1) / k)};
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

    //! \brief Half the limbs a `std::vector` can hold, the size past which `pow` and `factorial` refuse.
    //! \return It.
    [[nodiscard]] constexpr std::uint64_t result_capacity() noexcept
    {
      return static_cast<std::uint64_t>(std::vector<limb> {}.max_size() / 2);
    }

    /*!
     * \brief The product of the `count` consecutive integers from `first`: packed into words while their product
     *        fits, then multiplied by halving.
     * \param[in] first The first factor, positive. \param[in] count The factors' count, `first + count − 1` at most
     *        `2^64 − 1`.
     * \return The product; 1 for no factor.
     */
    [[nodiscard]] constexpr integer consecutive_product(std::uint64_t first,
                                                        std::uint64_t count)
    {
      std::vector<limb> factors;
      limb              word {1};
      for (std::uint64_t j {0}; j < count; ++j) { // counted, so that a last factor of 2^64 − 1 does not wrap
        const std::uint64_t i {first + j};
        if (mul_wide(word, i).high != 0) {
          factors.push_back(word);
          word = 1;
        }
        word *= i;
      }
      factors.push_back(word);
      return product_tree(factors, 0, factors.size());
    }
  } // namespace detail

  /*!
   * \brief `n!`: the factors packed into words while their product fits, then multiplied by halving.
   * \param[in] n The argument.
   * \return The factorial.
   * \throws std::length_error when the factorial has more bits than half the limbs a `std::vector` can hold.
   */
  [[nodiscard]] constexpr integer factorial(std::uint64_t n)
  {
    // n! >= (n / e)^n, so it has at least n · (bit_width(n) − 3) bits; refused past half the limbs a vector can hold,
    // as pow refuses, which also keeps the loop below from wrapping at the largest n.
    const auto width {static_cast<std::uint64_t>(std::bit_width(n))};
    if (width > 4 && n / limb_bits > detail::result_capacity() / (width - 3)) {
      throw std::length_error {"factorial: the factorial is too large"};
    }
    return detail::consecutive_product(1, n);
  }

  /*!
   * \brief The binomial coefficient `C(n, k)`, 0 for `k > n`: the product of the `s = min(k, n − k)` largest
   *        factors of `n!` divided by `s!`, both by halving.
   * \param[in] n,k The arguments.
   * \return The coefficient, below `2^n`: on a 64-bit target it always fits a vector's size, so it needs no guard
   *         as `factorial` and `pow` have; memory runs out first (`std::bad_alloc`).
   * \throws std::length_error on a 32-bit target, from `std::vector`, when the coefficient has more limbs than one can
   *         hold.
   */
  [[nodiscard]] constexpr integer binomial(std::uint64_t n,
                                           std::uint64_t k)
  {
    if (k > n) {
      return integer {};
    }
    const std::uint64_t smaller {k < n - k ? k : n - k};
    return detail::consecutive_product(n - smaller + 1, smaller) / factorial(smaller);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_INTEGER_FUNCTIONS_HPP
