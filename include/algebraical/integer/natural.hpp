/*!
 * \file natural.hpp
 * \brief The natural-number kernels: arithmetic on little-endian spans of limbs. These are addition and subtraction,
 *        products by a limb, schoolbook and Karatsuba multiplication and squaring, shifts, comparison, and division by
 *        a limb or by a span (Knuth's algorithm D with a Möller–Granlund 3-by-2 quotient estimate).
 *
 *        Its one key idea: the caller owns the memory. A kernel writes into spans the caller sized, as GMP's `mpn`
 *        layer does, so the signed `integer`, the polynomials over Z and the modular arithmetic share one set of
 *        loops. Only the subquadratic products allocate, for their temporaries. A span's length is its size; a
 *        number is *normalised* when its most significant limb is nonzero, or when the span is empty for zero.
 */
#ifndef ALGEBRAICAL_INTEGER_NATURAL_HPP
#define ALGEBRAICAL_INTEGER_NATURAL_HPP

#include <bit>
#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

#include "../core/limb.hpp"

namespace algebraical::natural {

  //! \brief A writable run of limbs, least significant first.
  using limbs = std::span<limb>;

  //! \brief A read-only run of limbs, least significant first.
  using const_limbs = std::span<const limb>;

  //! \brief The operand size, in limbs, from which `mul` uses Karatsuba's method rather than the schoolbook
  //!        product.
  inline constexpr std::size_t karatsuba_threshold {32};

  //! \brief The operand size, in limbs, from which `sqr` uses Karatsuba's method rather than the schoolbook square.
  inline constexpr std::size_t karatsuba_square_threshold {48};

  //! \brief The size of the shorter factor, in limbs, from which `mul` uses Toom's 3-way method rather than
  //!        Karatsuba's, the factors balanced enough to split in three.
  inline constexpr std::size_t toom3_threshold {128};

  //! \brief The operand size, in limbs, from which `sqr` uses Toom's 3-way method rather than Karatsuba's.
  inline constexpr std::size_t toom3_square_threshold {160};

  //! \brief The divisor size, in limbs, from which `divrem` divides by halves rather than by Knuth's algorithm D
  //!        (when the quotient is as long).
  inline constexpr std::size_t dc_division_threshold {32};

  //! \brief The size of `a` without its leading zero limbs.
  //! \param[in] a The number.
  //! \return The index past its most significant nonzero limb, 0 for zero.
  [[nodiscard]] constexpr std::size_t normalized_size(const_limbs a) noexcept
  {
    std::size_t n {a.size()};
    while (n > 0 && a[n - 1] == 0) {
      --n;
    }
    return n;
  }

  //! \brief Three-way comparison of two numbers of the same size.
  //! \param[in] a,b The numbers, `a.size() == b.size()`.
  //! \return -1, 0 or 1 as `a` is below, equal to or above `b`.
  [[nodiscard]] constexpr int compare_same_size(const_limbs a,
                                                const_limbs b) noexcept
  {
    std::size_t i {a.size()};
    while (i > 0) {
      --i;
      if (a[i] != b[i]) {
        return a[i] < b[i] ? -1 : 1;
      }
    }
    return 0;
  }

  //! \brief Three-way comparison of two normalised numbers.
  //! \param[in] a,b The numbers, both normalised.
  //! \return -1, 0 or 1 as `a` is below, equal to or above `b`.
  [[nodiscard]] constexpr int compare(const_limbs a,
                                      const_limbs b) noexcept
  {
    if (a.size() != b.size()) {
      return a.size() < b.size() ? -1 : 1;
    }
    return compare_same_size(a, b);
  }

  //! \brief `r = a + b` for a limb `b`.
  //! \param[out] r The sum's low `a.size()` limbs; may be `a` itself.
  //! \param[in]  a The number.
  //! \param[in]  b The limb.
  //! \return The carry out, 0 or 1.
  constexpr limb add_1(limbs       r,
                       const_limbs a,
                       limb        b) noexcept
  {
    limb carry {b};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const limb sum {a[i] + carry};
      carry = static_cast<limb>(sum < carry);
      r[i]  = sum;
    }
    return carry;
  }

  //! \brief `r = a + b` for two numbers of the same size.
  //! \param[out] r The sum's low `a.size()` limbs; may be `a` or `b`.
  //! \param[in]  a,b The addends, `a.size() == b.size()`.
  //! \return The carry out, 0 or 1.
  constexpr limb add_n(limbs       r,
                       const_limbs a,
                       const_limbs b) noexcept
  {
    limb carry {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      r[i] = add_with_carry(a[i], b[i], carry);
    }
    return carry;
  }

  //! \brief `r = a + b`, `a` at least as long as `b`.
  //! \param[out] r The sum's low `a.size()` limbs; may be `a` or `b`.
  //! \param[in]  a,b The addends, `a.size() >= b.size()`.
  //! \return The carry out, 0 or 1.
  constexpr limb add(limbs       r,
                     const_limbs a,
                     const_limbs b) noexcept
  {
    const limb carry {add_n(r.first(b.size()), a.first(b.size()), b)};
    return add_1(r.subspan(b.size()), a.subspan(b.size()), carry);
  }

  //! \brief `r = a - b` for a limb `b`.
  //! \param[out] r The difference's low `a.size()` limbs; may be `a` itself.
  //! \param[in]  a The number.
  //! \param[in]  b The limb.
  //! \return The borrow out, 0 or 1 (1 when `a < b`, the difference then taken modulo `2^(64 · a.size())`).
  constexpr limb sub_1(limbs       r,
                       const_limbs a,
                       limb        b) noexcept
  {
    limb borrow {b};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const limb x {a[i]};
      r[i]   = x - borrow;
      borrow = static_cast<limb>(x < borrow);
    }
    return borrow;
  }

  //! \brief `r = a - b` for two numbers of the same size.
  //! \param[out] r The difference's limbs; may be `a` or `b`.
  //! \param[in]  a,b The operands, `a.size() == b.size()`.
  //! \return The borrow out, 0 or 1.
  constexpr limb sub_n(limbs       r,
                       const_limbs a,
                       const_limbs b) noexcept
  {
    limb borrow {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      r[i] = sub_with_borrow(a[i], b[i], borrow);
    }
    return borrow;
  }

  //! \brief `r = a - b`, `a` at least as long as `b`.
  //! \param[out] r The difference's low `a.size()` limbs; may be `a` or `b`.
  //! \param[in]  a,b The operands, `a.size() >= b.size()`.
  //! \return The borrow out, 0 or 1.
  constexpr limb sub(limbs       r,
                     const_limbs a,
                     const_limbs b) noexcept
  {
    const limb borrow {sub_n(r.first(b.size()), a.first(b.size()), b)};
    return sub_1(r.subspan(b.size()), a.subspan(b.size()), borrow);
  }

  //! \brief `r = a · b` for a limb `b`.
  //! \param[out] r The product's low `a.size()` limbs; may be `a` itself.
  //! \param[in]  a The number.
  //! \param[in]  b The limb.
  //! \return The product's high limb.
  constexpr limb mul_1(limbs       r,
                       const_limbs a,
                       limb        b) noexcept
  {
    limb carry {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const double_limb product {mul_wide(a[i], b)};
      const limb        low     {product.low + carry};
      carry = product.high + static_cast<limb>(low < carry);
      r[i]  = low;
    }
    return carry;
  }

  //! \brief `r += a · b` over `a.size()` limbs of `r`, for a limb `b`.
  //! \param[in,out] r The accumulator, at least `a.size()` limbs; it must not overlap `a`.
  //! \param[in]     a The number.
  //! \param[in]     b The limb.
  //! \return The carry out of `r[a.size() - 1]`, a full limb.
  constexpr limb addmul_1(limbs       r,
                          const_limbs a,
                          limb        b) noexcept
  {
    limb carry {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const double_limb product {mul_wide(a[i], b)};
      const limb        low     {product.low + carry};
      limb              high    {product.high + static_cast<limb>(low < carry)};
      const limb        sum     {r[i] + low};
      high += static_cast<limb>(sum < low);
      r[i]  = sum;
      carry = high;
    }
    return carry;
  }

  //! \brief `r -= a · b` over `a.size()` limbs of `r`, for a limb `b`.
  //! \param[in,out] r The minuend, at least `a.size()` limbs; it must not overlap `a`.
  //! \param[in]     a The number.
  //! \param[in]     b The limb.
  //! \return The borrow out of `r[a.size() - 1]`, a full limb.
  constexpr limb submul_1(limbs       r,
                          const_limbs a,
                          limb        b) noexcept
  {
    limb borrow {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const double_limb product {mul_wide(a[i], b)};
      const limb        low     {product.low + borrow};
      limb              high    {product.high + static_cast<limb>(low < borrow)};
      const limb        x       {r[i]};
      high  += static_cast<limb>(x < low);
      r[i]   = x - low;
      borrow = high;
    }
    return borrow;
  }

  //! \brief `r = a · 2^shift`, with the bits shifted out.
  //! \param[out] r     The low `a.size()` limbs of the result; may be `a` itself.
  //! \param[in]  a     The number.
  //! \param[in]  shift The bit count, `0 < shift < 64`.
  //! \return The bits shifted out of the top limb, in the low `shift` bits.
  constexpr limb lshift(limbs       r,
                        const_limbs a,
                        unsigned    shift) noexcept
  {
    const unsigned back {static_cast<unsigned>(limb_bits) - shift};
    limb           out  {0};
    std::size_t    i    {a.size()};
    if (i > 0) {
      out = a[i - 1] >> back;
      while (i > 1) {
        --i;
        r[i] = (a[i] << shift) | (a[i - 1] >> back);
      }
      r[0] = a[0] << shift;
    }
    return out;
  }

  //! \brief `r = ⌊a / 2^shift⌋`, with the bits shifted out.
  //! \param[out] r     The `a.size()` limbs of the result; may be `a` itself.
  //! \param[in]  a     The number.
  //! \param[in]  shift The bit count, `0 < shift < 64`.
  //! \return The bits shifted out of the bottom limb, in the high `shift` bits.
  constexpr limb rshift(limbs       r,
                        const_limbs a,
                        unsigned    shift) noexcept
  {
    const unsigned    back {static_cast<unsigned>(limb_bits) - shift};
    limb              out  {0};
    const std::size_t n    {a.size()};
    if (n > 0) {
      out = a[0] << back;
      for (std::size_t i {0}; i + 1 < n; ++i) {
        r[i] = (a[i] >> shift) | (a[i + 1] << back);
      }
      r[n - 1] = a[n - 1] >> shift;
    }
    return out;
  }

  //! \brief The schoolbook product `r = a · b`.
  //! \param[out] r The product, `a.size() + b.size()` limbs; it must overlap neither operand.
  //! \param[in]  a,b The factors, `b` not empty.
  constexpr void mul_basecase(limbs       r,
                              const_limbs a,
                              const_limbs b) noexcept
  {
    r[a.size()] = mul_1(r.first(a.size()), a, b[0]);
    for (std::size_t j {1}; j < b.size(); ++j) {
      r[a.size() + j] = addmul_1(r.subspan(j), a, b[j]);
    }
  }

  //! \brief The schoolbook square `r = a²`: each cross product once, doubled, then the diagonal squares added.
  //! \param[out] r The square, `2 · a.size()` limbs; it must not overlap `a`.
  //! \param[in]  a The number, not empty.
  constexpr void sqr_basecase(limbs       r,
                              const_limbs a) noexcept
  {
    const std::size_t n {a.size()};
    for (limb& x : r.first(2 * n)) {
      x = 0;
    }
    for (std::size_t i {0}; i + 1 < n; ++i) {
      r[n + i] = addmul_1(r.subspan((2 * i) + 1), a.subspan(i + 1), a[i]);
    }
    r[(2 * n) - 1] = lshift(r.first((2 * n) - 1), r.first((2 * n) - 1), 1U);
    limb carry {0};
    for (std::size_t i {0}; i < n; ++i) {
      const double_limb square {mul_wide(a[i], a[i])};
      r[2 * i]       = add_with_carry(r[2 * i], square.low, carry);
      r[(2 * i) + 1] = add_with_carry(r[(2 * i) + 1], square.high, carry);
    }
  }

  namespace detail {

    //! \brief Adds `b` into `r`, propagating the carry through the rest of `r`.
    //! \param[in,out] r The accumulator, at least as long as `b`; the sum must fit it.
    //! \param[in]     b The addend.
    constexpr void add_into(limbs       r,
                            const_limbs b) noexcept
    {
      (void)add(r, r, b);
    }

    //! \brief Subtracts `b` from `r`, propagating the borrow through the rest of `r`.
    //! \param[in,out] r The minuend, at least as long as `b`, not below `b`.
    //! \param[in]     b The subtrahend.
    constexpr void sub_from(limbs       r,
                            const_limbs b) noexcept
    {
      (void)sub(r, r, b);
    }
  } // namespace detail

  constexpr void mul(limbs       r,
                     const_limbs a,
                     const_limbs b);

  namespace detail {

    //! \brief Karatsuba's product of `a` and `b`, sizes `h + m` and `h + k` with `0 < m, k <= h`:
    //!        `a·b = z2·B^2h + ((a0 + a1)(b0 + b1) - z0 - z2)·B^h + z0`.
    //! \param[out] r The product, `a.size() + b.size()` limbs.
    //! \param[in]  a,b The factors.
    //! \param[in]  h The split point.
    constexpr void mul_karatsuba(limbs             r,
                                 const_limbs       a,
                                 const_limbs       b,
                                 const std::size_t h)
    {
      const const_limbs a0 {a.first(h)};
      const const_limbs a1 {a.subspan(h)};
      const const_limbs b0 {b.first(h)};
      const const_limbs b1 {b.subspan(h)};
      // z0 in r[0, 2h), z2 in r[2h, …).
      mul(r.first(2 * h), a0, b0);
      mul(r.subspan(2 * h), a1, b1);
      // The sums of the halves, h + 1 limbs each.
      std::vector<limb> sa(h + 1, 0);
      std::vector<limb> sb(h + 1, 0);
      sa[h] = add(limbs {sa}.first(h), a0, a1);
      sb[h] = add(limbs {sb}.first(h), b0, b1);
      std::vector<limb> z1(2 * (h + 1), 0);
      mul(z1, sa, sb);
      sub_from(z1, r.first(2 * h));
      sub_from(z1, r.subspan(2 * h));
      add_into(r.subspan(h), limbs {z1}.first(normalized_size(z1)));
    }

    //! \brief Karatsuba's square of `a`, size `h + m` with `0 < m <= h`.
    //! \param[out] r The square, `2 · a.size()` limbs.
    //! \param[in]  a The number.
    //! \param[in]  h The split point.
    constexpr void sqr_karatsuba(limbs             r,
                                 const_limbs       a,
                                 const std::size_t h);

    //! \brief Toom's 3-way product (or square) of `a` and `b`, split in thirds of `k` limbs, evaluated at 0, 1,
    //!        −1, 2 and ∞, then interpolated by Bodrato's sequence.
    //! \param[out] r      The product, `a.size() + b.size()` limbs.
    //! \param[in]  a,b    The factors, `a.size() >= b.size() > 2k`; equal when `square`.
    //! \param[in]  k      The size of a third, `⌈a.size() / 3⌉`.
    //! \param[in]  square Whether `b` is `a`, the evaluations and products then those of a square.
    constexpr void mul_toom3(limbs             r,
                             const_limbs       a,
                             const_limbs       b,
                             const std::size_t k,
                             bool              square);
  } // namespace detail

  //! \brief The square `r = a²`: the schoolbook square below `karatsuba_square_threshold`, Karatsuba's above,
  //!        Toom's 3-way from `toom3_square_threshold`.
  //! \param[out] r The square, `2 · a.size()` limbs; it must not overlap `a`.
  //! \param[in]  a The number, not empty.
  constexpr void sqr(limbs       r,
                     const_limbs a)
  {
    if (a.size() < karatsuba_square_threshold) {
      sqr_basecase(r, a);
      return;
    }
    if (a.size() < toom3_square_threshold) {
      detail::sqr_karatsuba(r, a, (a.size() + 1) / 2);
      return;
    }
    detail::mul_toom3(r, a, a, (a.size() + 2) / 3, true);
  }

  //! \brief The product `r = a · b`: the schoolbook product while the shorter factor is below
  //!        `karatsuba_threshold`; Karatsuba's above, Toom's 3-way from `toom3_threshold` when the factors split in
  //!        three, and for factors of unequal sizes a sum of balanced products.
  //! \param[out] r The product, `a.size() + b.size()` limbs; it must overlap neither factor.
  //! \param[in]  a,b The factors, `a.size() >= b.size() >= 1`.
  //! \throws std::bad_alloc when a temporary of the subquadratic products cannot be allocated.
  constexpr void mul(limbs       r,
                     const_limbs a,
                     const_limbs b)
  {
    const std::size_t na {a.size()};
    const std::size_t nb {b.size()};
    if (nb < karatsuba_threshold) {
      mul_basecase(r, a, b);
      return;
    }
    const std::size_t k {(na + 2) / 3};
    if (nb >= toom3_threshold && nb > 2 * k) {
      detail::mul_toom3(r, a, b, k, false);
      return;
    }
    const std::size_t h {(na + 1) / 2};
    if (nb > h) {
      detail::mul_karatsuba(r, a, b, h);
      return;
    }
    // Unbalanced: a in pieces of nb limbs, each product added at its offset.
    for (limb& x : r) {
      x = 0;
    }
    std::vector<limb> piece(2 * nb, 0);
    for (std::size_t offset {0}; offset < na; offset += nb) {
      const std::size_t length {na - offset < nb ? na - offset : nb};
      const const_limbs chunk  {a.subspan(offset, length)};
      const limbs       target {limbs {piece}.first(length + nb)};
      if (length == nb) {
        mul(target, chunk, b);
      }
      else {
        mul(target, b, chunk);
      }
      detail::add_into(r.subspan(offset), target);
    }
  }

  namespace detail {

    constexpr void sqr_karatsuba(limbs             r,
                                 const_limbs       a,
                                 const std::size_t h)
    {
      const const_limbs a0 {a.first(h)};
      const const_limbs a1 {a.subspan(h)};
      sqr(r.first(2 * h), a0);
      sqr(r.subspan(2 * h), a1);
      std::vector<limb> sa(h + 1, 0);
      sa[h] = add(limbs {sa}.first(h), a0, a1);
      std::vector<limb> z1(2 * (h + 1), 0);
      sqr(z1, sa);
      sub_from(z1, r.first(2 * h));
      sub_from(z1, r.subspan(2 * h));
      add_into(r.subspan(h), limbs {z1}.first(normalized_size(z1)));
    }
  } // namespace detail

  //! \brief `q = ⌊a / d⌋` for a limb `d`, with the remainder.
  //! \param[out] q The quotient, `a.size()` limbs; may be `a` itself.
  //! \param[in]  a The dividend.
  //! \param[in]  d The divisor, nonzero.
  //! \return The remainder `a mod d`.
  constexpr limb divrem_1(limbs       q,
                          const_limbs a,
                          limb        d) noexcept
  {
    const std::size_t n {a.size()};
    if (n == 0) {
      return 0;
    }
    const auto     shift      {static_cast<unsigned>(std::countl_zero(d))};
    const limb     dn         {d << shift};
    const limb     reciprocal {reciprocal_2by1(dn)};
    limb           r          {0};
    if (shift == 0) {
      std::size_t i {n};
      while (i > 0) {
        --i;
        const limb_division step {div_2by1(r, a[i], dn, reciprocal)};
        q[i] = step.quotient;
        r    = step.remainder;
      }
      return r;
    }
    const unsigned back {static_cast<unsigned>(limb_bits) - shift};
    r = a[n - 1] >> back;
    for (std::size_t i {n - 1}; i > 0; --i) {
      const limb          u    {(a[i] << shift) | (a[i - 1] >> back)};
      const limb_division step {div_2by1(r, u, dn, reciprocal)};
      q[i] = step.quotient;
      r    = step.remainder;
    }
    const limb_division last {div_2by1(r, a[0] << shift, dn, reciprocal)};
    q[0] = last.quotient;
    return last.remainder >> shift;
  }

  //! \brief `a mod d` for a limb `d`, without the quotient.
  //! \param[in] a The dividend.
  //! \param[in] d The divisor, nonzero.
  //! \return The remainder.
  [[nodiscard]] constexpr limb mod_1(const_limbs a,
                                     limb        d) noexcept
  {
    const auto shift       {static_cast<unsigned>(std::countl_zero(d))};
    const limb dn          {d << shift};
    const limb reciprocal  {reciprocal_2by1(dn)};
    // (a · 2^shift) mod dn, from the top, then the remainder shifted back.
    limb              r    {0};
    const unsigned    back {static_cast<unsigned>(limb_bits) - shift};
    std::size_t       i    {a.size()};
    while (i > 0) {
      --i;
      const limb high {shift == 0 ? 0 : a[i] >> back};
      // r holds (prefix mod d) · 2^shift, a multiple of 2^shift at most dn - 2^shift, and high < 2^shift: the
      // shifted prefix extended by a[i] is (r + high) · 2^64 + a[i] · 2^shift modulo dn, with r + high < dn.
      const limb top {r | high};
      r = div_2by1(top, a[i] << shift, dn, reciprocal).remainder;
    }
    return r >> shift;
  }

  namespace detail {

    //! \brief The values of `a0 + a1·X + a2·X²` at 1, −1 and 2, each `k + 1` limbs, the one at −1 as a magnitude
    //!        and a sign.
    struct toom3_values
    {
      std::vector<limb> at_one;            //!< The value at 1.
      std::vector<limb> at_minus_one;      //!< The magnitude of the value at −1.
      std::vector<limb> at_two;            //!< The value at 2.
      bool              negative {false};  //!< Whether the value at −1 is negative.
    };

    //! \brief Evaluates a factor split in thirds of `k` limbs.
    //! \param[in] a The factor, more than `2k` limbs and at most `3k`.
    //! \param[in] k The size of a third.
    //! \return Its values at 1, −1 and 2.
    constexpr toom3_values toom3_evaluate(const_limbs       a,
                                          const std::size_t k)
    {
      const const_limbs a0 {a.first(k)};
      const const_limbs a1 {a.subspan(k, k)};
      const const_limbs a2 {a.subspan(2 * k)};
      toom3_values      v  {.at_one       = std::vector<limb>(k + 1, 0),
                            .at_minus_one = std::vector<limb>(k + 1, 0),
                            .at_two       = std::vector<limb>(k + 1, 0),
                            .negative     = false};
      // a0 + a2, then ± a1.
      std::vector<limb> even(k + 1, 0);
      even[k] = add(limbs {even}.first(k), a0, a2);
      (void)add(v.at_one, even, a1);
      std::vector<limb> odd(k + 1, 0);
      std::ranges::copy(a1, odd.begin());
      v.negative = compare(even, odd) < 0;
      if (v.negative) {
        (void)sub(v.at_minus_one, odd, even);
      }
      else {
        (void)sub(v.at_minus_one, even, odd);
      }
      // ((2·a2 + a1)·2) + a0, below 7·B^k.
      const limbs two {v.at_two};
      std::ranges::copy(a2, two.begin());
      (void)lshift(two, two, 1U);
      (void)add(two, two, a1);
      (void)lshift(two, two, 1U);
      (void)add(two, two, a0);
      return v;
    }

    //! \brief `r = x · y`, or `x²` when `square`.
    //! \param[out] r      The product, `x.size() + y.size()` limbs.
    //! \param[in]  x,y    The factors, of the same size.
    //! \param[in]  square Whether to square `x`.
    constexpr void toom3_point_product(limbs       r,
                                       const_limbs x,
                                       const_limbs y,
                                       bool        square)
    {
      if (square) {
        sqr(r, x);
      }
      else {
        mul(r, x, y);
      }
    }

    //! \brief `x ← x − s·y` for the signed value `s·y` (`s` = −1 when `negative`), a result the caller knows to be
    //!        nonnegative.
    //! \param[in,out] x        The minuend.
    //! \param[in]     y        The magnitude of the subtrahend, as long as `x`.
    //! \param[in]     negative Whether the subtrahend is negative.
    constexpr void sub_signed(limbs       x,
                              const_limbs y,
                              bool        negative) noexcept
    {
      if (negative) {
        (void)add(x, x, y);
      }
      else {
        (void)sub(x, x, y);
      }
    }

    constexpr void mul_toom3(limbs             r,
                             const_limbs       a,
                             const_limbs       b,
                             const std::size_t k,
                             bool              square)
    {
      const toom3_values va          {toom3_evaluate(a, k)};
      toom3_values       evaluated_b {};
      if (!square) {
        evaluated_b = toom3_evaluate(b, k);
      }
      const toom3_values& vb {square ? va : evaluated_b};
      // r(0) = a0·b0 in r[0, 2k) and r(∞) = a2·b2 in r[4k, …), the middle zero.
      toom3_point_product(r.first(2 * k), a.first(k), b.first(k), square);
      for (limb& x : r.subspan(2 * k, 2 * k)) {
        x = 0;
      }
      const limbs infinity {r.subspan(4 * k)};
      if (square) {
        sqr(infinity, a.subspan(2 * k));
      }
      else {
        mul(infinity, a.subspan(2 * k), b.subspan(2 * k));
      }
      const std::size_t width {(2 * k) + 2};
      std::vector<limb> one(width, 0);
      std::vector<limb> minus_one(width, 0);
      std::vector<limb> two(width, 0);
      toom3_point_product(one, va.at_one, vb.at_one, square);
      toom3_point_product(minus_one, va.at_minus_one, vb.at_minus_one, square);
      toom3_point_product(two, va.at_two, vb.at_two, square);
      const bool negative {va.negative != vb.negative};
      // Bodrato's interpolation, every intermediate nonnegative (c_i the product's coefficients):
      sub_signed(two, minus_one, negative);  // r(2) − r(−1) = 3·(c1 + c2 + 3c3 + 5c4)
      (void)divrem_1(two, two, 3);           // c1 + c2 + 3c3 + 5c4
      std::vector<limb> half(one);
      sub_signed(half, minus_one, negative); // r(1) − r(−1) = 2·(c1 + c3)
      (void)rshift(half, half, 1U);          // c1 + c3
      const limbs c1 {half};
      (void)sub(one, one, r.first(2 * k));   // c1 + c2 + c3 + c4
      (void)sub(two, two, one);              // 2c3 + 4c4
      (void)rshift(two, two, 1U);            // c3 + 2c4
      (void)sub(one, one, c1);               // c2 + c4
      const const_limbs c4 {infinity};
      (void)sub(two, two, c4);
      (void)sub(two, two, c4);               // c3
      (void)sub(one, one, c4);               // c2
      (void)sub(c1, c1, two);                // c1
      add_into(r.subspan(k), c1.first(normalized_size(c1)));
      add_into(r.subspan(2 * k), limbs {one}.first(normalized_size(one)));
      add_into(r.subspan(3 * k), limbs {two}.first(normalized_size(two)));
    }
  } // namespace detail

  namespace detail {

    //! \brief Knuth's algorithm D in place, on a normalised divisor: each quotient limb estimated from the top three
    //!        limbs of the running remainder by the top two of the divisor, exact but for a rare excess of one,
    //!        which one addition of the divisor corrects.
    //! \param[out]    q The quotient, `u.size() − d.size()` limbs.
    //! \param[in,out] u The dividend, its top `d.size()` limbs below `d`; on return, the remainder in its low
    //!                  `d.size()` limbs and zeros above.
    //! \param[in]     d The divisor, its top bit set, at least two limbs.
    constexpr void divrem_knuth(limbs       q,
                                limbs       u,
                                const_limbs d) noexcept
    {
      const std::size_t nb         {d.size()};
      const limb        d1         {d[nb - 1]};
      const limb        d0         {d[nb - 2]};
      const limb        reciprocal {reciprocal_3by2(d1, d0)};
      std::size_t       j          {q.size()};
      while (j > 0) {
        --j;
        const limb u2   {u[j + nb]};
        const limb u1   {u[j + nb - 1]};
        const limb u0   {u[j + nb - 2]};
        limb       qhat {limb_max};
        // (u2, u1) <= (d1, d0) holds; at equality the estimate is the largest limb.
        if (u2 != d1 || u1 != d0) {
          qhat = div_3by2(u2, u1, u0, d1, d0, reciprocal).quotient;
        }
        const limbs window {u.subspan(j, nb)};
        const limb  borrow {submul_1(window, d, qhat)};
        const limb  top    {u[j + nb]};
        u[j + nb] = top - borrow;
        if (borrow > top) {
          // The estimate exceeded the quotient limb: add the divisor back until the running remainder is
          // nonnegative.
          limb high {u[j + nb]};
          while (high != 0) {
            --qhat;
            high += add_n(window, window, d);
          }
          u[j + nb] = 0;
        }
        q[j] = qhat;
      }
    }

    //! \brief The quotient and remainder of `2n` limbs by a normalised divisor of `n` below the threshold of
    //!        division by halves: the top half reduced once if it reaches the divisor, then Knuth's algorithm D.
    //! \param[out]    q  The quotient's low `n` limbs.
    //! \param[in,out] np The dividend, `2n` limbs; on return, the remainder in its low `n` limbs.
    //! \param[in]     d  The divisor, its top bit set.
    //! \return The quotient's high limb, 0 or 1.
    constexpr limb div_qr_basecase(limbs       q,
                                   limbs       np,
                                   const_limbs d) noexcept
    {
      const std::size_t n    {d.size()};
      const limbs       high {np.subspan(n)};
      const limb        top  {static_cast<limb>(compare_same_size(high, d) >= 0)};
      if (top != 0) {
        (void)sub_n(high, high, d);
      }
      if (n == 1) {
        const limb_division step {div_2by1(np[1], np[0], d[0], reciprocal_2by1(d[0]))};
        q[0]  = step.quotient;
        np[0] = step.remainder;
        np[1] = 0;
      }
      else {
        divrem_knuth(q, np, d);
      }
      return top;
    }

    //! \brief The quotient and remainder of `2n` limbs by a normalised divisor of `n`, by halves (as GMP's
    //!        divide-and-conquer division): the top half of the quotient from the top `2·⌈n/2⌉` limbs by the top
    //!        `⌈n/2⌉` of the divisor, the product of that half by the rest of the divisor subtracted and corrected,
    //!        then the low half likewise; two products of half size per level, so the cost of one product, times
    //!        a logarithm.
    //! \param[out]    q  The quotient's low `n` limbs.
    //! \param[in,out] np The dividend, `2n` limbs; on return, the remainder in its low `n` limbs, the rest
    //!                   unspecified.
    //! \param[in]     d  The divisor, its top bit set.
    //! \return The quotient's high limb, 0 or 1.
    //! \throws std::bad_alloc when a product's buffer cannot be allocated.
    constexpr limb div_qr_n(limbs       q,
                            limbs       np,
                            const_limbs d)
    {
      const std::size_t n {d.size()};
      if (n < dc_division_threshold) {
        return div_qr_basecase(q, np, d);
      }
      const std::size_t lo {n / 2};
      const std::size_t hi {n - lo};
      std::vector<limb> product(n, 0);
      // The high half: hi limbs of quotient, corrected by the low lo limbs of the divisor.
      const limbs q_high {q.subspan(lo)};
      const limbs middle {np.subspan(lo, n)};
      limb        top    {div_qr_n(q_high, np.subspan(2 * lo, 2 * hi), d.subspan(lo))};
      mul(product, q_high, d.first(lo));
      limb borrow        {sub_n(middle, middle, product)};
      if (top != 0) {
        borrow += sub_n(np.subspan(n, lo), np.subspan(n, lo), d.first(lo));
      }
      while (borrow != 0) {
        top    -= sub_1(q_high, q_high, 1);
        borrow -= add_n(middle, middle, d);
      }
      // The low half: lo limbs of quotient, corrected by the low hi limbs of the divisor.
      const limbs q_low  {q.first(lo)};
      const limbs bottom {np.first(n)};
      const limb  carry  {div_qr_n(q_low, np.subspan(hi, 2 * lo), d.subspan(hi))};
      mul(product, d.first(hi), q_low);
      borrow = sub_n(bottom, bottom, product);
      if (carry != 0) {
        borrow += sub_n(np.subspan(lo, hi), np.subspan(lo, hi), d.first(hi));
      }
      while (borrow != 0) {
        (void)sub_1(q_low, q_low, 1);
        borrow -= add_n(bottom, bottom, d);
      }
      return top;
    }

    //! \brief The quotient and remainder of `n + c` limbs by a normalised divisor of `n`, for `c <= n`: the
    //!        quotient from the top `2c` limbs by the top `c` of the divisor, then corrected by the rest. The
    //!        dividend's top limb is below the divisor's, so the quotient fits `c` limbs and so does every estimate.
    //! \param[out]    q  The quotient, `c` limbs.
    //! \param[in,out] np The dividend, `n + c` limbs, its top limb below `d`'s; on return, the remainder in its low
    //!                   `n` limbs.
    //! \param[in]     d  The divisor, its top bit set.
    //! \throws std::bad_alloc when a product's buffer cannot be allocated.
    constexpr void div_qr_block(limbs       q,
                                limbs       np,
                                const_limbs d)
    {
      const std::size_t n {d.size()};
      const std::size_t c {q.size()};
      if (c == n) {
        (void)div_qr_n(q, np, d);
        return;
      }
      (void)div_qr_n(q, np.subspan(n - c, 2 * c), d.subspan(n - c));
      std::vector<limb> product(n, 0);
      if (c >= n - c) {
        mul(product, q, d.first(n - c));
      }
      else {
        mul(product, d.first(n - c), q);
      }
      const limbs bottom {np.first(n)};
      limb        borrow {sub_n(bottom, bottom, product)};
      while (borrow != 0) {
        (void)sub_1(q, q, 1);
        borrow -= add_n(bottom, bottom, d);
      }
    }
  } // namespace detail

  //! \brief `q = ⌊a / b⌋` and `r = a mod b` for a divisor of at least two limbs. Both are normalised (the divisor
  //!        shifted to set its top bit, the dividend with it); Knuth's algorithm D then divides while the divisor
  //!        or the quotient is short, and division by halves in blocks of the divisor's size beyond, whose cost is
  //!        that of a product.
  //! \param[out] q The quotient, `a.size() - b.size() + 1` limbs.
  //! \param[out] r The remainder, `b.size()` limbs.
  //! \param[in]  a The dividend, `a.size() >= b.size()`.
  //! \param[in]  b The divisor, normalised, `b.size() >= 2`.
  //! \throws std::bad_alloc when the normalised copies or a product's buffer cannot be allocated.
  constexpr void divrem(limbs       q,
                        limbs       r,
                        const_limbs a,
                        const_limbs b)
  {
    const std::size_t na    {a.size()};
    const std::size_t nb    {b.size()};
    const auto        shift {static_cast<unsigned>(std::countl_zero(b[nb - 1]))};
    // The divisor normalised (its top bit set) and the dividend shifted with it, one limb longer.
    std::vector<limb> d(nb, 0);
    std::vector<limb> u(na + 1, 0);
    if (shift == 0) {
      std::ranges::copy(b, d.begin());
      std::ranges::copy(a, u.begin());
    }
    else {
      (void)lshift(d, b, shift);
      u[na] = lshift(limbs {u}.first(na), a, shift);
    }
    // u < d · B^(na + 1 − nb): the quotient fits its limbs, and the top nb limbs of u are below d.
    const std::size_t qn {na + 1 - nb};
    if (nb < dc_division_threshold || qn < dc_division_threshold) {
      detail::divrem_knuth(q, u, d);
    }
    else {
      // The quotient in blocks of nb limbs from the top, the first one of qn mod nb limbs (or nb), each block's
      // remainder the top of the next one's dividend. u's top limb holds at most the shift's bits, below d's.
      std::size_t       position {qn - (((qn - 1) % nb) + 1)};
      const std::size_t first    {qn - position};
      detail::div_qr_block(q.subspan(position, first), limbs {u}.subspan(position, nb + first), d);
      while (position > 0) {
        position -= nb;
        (void)detail::div_qr_n(q.subspan(position, nb), limbs {u}.subspan(position, 2 * nb), d);
      }
    }
    if (shift == 0) {
      std::ranges::copy(limbs {u}.first(nb), r.begin());
    }
    else {
      (void)rshift(r, limbs {u}.first(nb), shift);
    }
  }
} // namespace algebraical::natural

#endif // ALGEBRAICAL_INTEGER_NATURAL_HPP
