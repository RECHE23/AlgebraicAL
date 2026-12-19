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
  } // namespace detail

  //! \brief The square `r = a²`: the schoolbook square below `karatsuba_square_threshold`, Karatsuba's above.
  //! \param[out] r The square, `2 · a.size()` limbs; it must not overlap `a`.
  //! \param[in]  a The number, not empty.
  constexpr void sqr(limbs       r,
                     const_limbs a)
  {
    if (a.size() < karatsuba_square_threshold) {
      sqr_basecase(r, a);
      return;
    }
    detail::sqr_karatsuba(r, a, (a.size() + 1) / 2);
  }

  //! \brief The product `r = a · b`: the schoolbook product while the shorter factor is below
  //!        `karatsuba_threshold`; Karatsuba's above, and for factors of unequal sizes a sum of balanced products.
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

  //! \brief `q = ⌊a / b⌋` and `r = a mod b` for a divisor of at least two limbs (Knuth's algorithm D: each quotient
  //!        limb estimated from the top three limbs of the running remainder by the top two of the divisor, exact
  //!        but for a rare excess of one, which one addition of the divisor corrects).
  //! \param[out] q The quotient, `a.size() - b.size() + 1` limbs.
  //! \param[out] r The remainder, `b.size()` limbs.
  //! \param[in]  a The dividend, `a.size() >= b.size()`.
  //! \param[in]  b The divisor, normalised, `b.size() >= 2`.
  //! \throws std::bad_alloc when the normalised copies cannot be allocated.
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
      for (std::size_t i {0}; i < nb; ++i) {
        d[i] = b[i];
      }
      for (std::size_t i {0}; i < na; ++i) {
        u[i] = a[i];
      }
    }
    else {
      (void)lshift(d, b, shift);
      u[na] = lshift(limbs {u}.first(na), a, shift);
    }
    const limb        d1         {d[nb - 1]};
    const limb        d0         {d[nb - 2]};
    const limb        reciprocal {reciprocal_3by2(d1, d0)};
    const const_limbs divisor    {d};
    std::size_t       j          {na - nb + 1};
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
      const limbs window {limbs {u}.subspan(j, nb)};
      const limb  borrow {submul_1(window, divisor, qhat)};
      const limb  top    {u[j + nb]};
      u[j + nb] = top - borrow;
      if (borrow > top) {
        // The estimate exceeded the quotient limb: add the divisor back until the running remainder is nonnegative.
        limb high {u[j + nb]};
        while (high != 0) {
          --qhat;
          high += add_n(window, window, divisor);
        }
        u[j + nb] = 0;
      }
      q[j] = qhat;
    }
    if (shift == 0) {
      for (std::size_t i {0}; i < nb; ++i) {
        r[i] = u[i];
      }
    }
    else {
      (void)rshift(r, limbs {u}.first(nb), shift);
    }
  }
} // namespace algebraical::natural

#endif // ALGEBRAICAL_INTEGER_NATURAL_HPP
