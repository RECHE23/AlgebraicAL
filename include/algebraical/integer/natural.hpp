/*!
 * \file algebraical/integer/natural.hpp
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

  //! \brief The size of the shorter factor, in limbs, from which `mul` uses Toom's 4-way method rather than
  //!        Toom's 3-way, the factors balanced enough to split in four.
  inline constexpr std::size_t toom4_threshold {400};

  //! \brief The operand size, in limbs, from which `sqr` uses Toom's 4-way method rather than Toom's 3-way.
  inline constexpr std::size_t toom4_square_threshold {480};

  //! \brief The divisor size, in limbs, from which `divrem` divides by halves rather than by Knuth's algorithm D
  //!        (when the quotient is as long).
  inline constexpr std::size_t dc_division_threshold {32};

  //! \brief The size of the shorter factor, in limbs, from which `mul` uses Schönhage–Strassen's FFT.
  inline constexpr std::size_t fft_threshold {12000};

  //! \brief The operand size, in limbs, from which `sqr` uses Schönhage–Strassen's FFT.
  inline constexpr std::size_t fft_square_threshold {14000};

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

  namespace detail {

    //! \brief \ref algebraical::natural::mul_1 in the portable form: the double-limb product and a compared carry,
    //!        which every compiler builds and the tests compare with the 128-bit form.
    //! \param[out] r The product's low `a.size()` limbs; may be `a` itself.
    //! \param[in]  a The number.
    //! \param[in]  b The limb.
    //! \return The product's high limb.
    constexpr limb mul_1_portable(limbs       r,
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

    //! \brief \ref algebraical::natural::addmul_1 in the portable form.
    //! \param[in,out] r The accumulator, at least `a.size()` limbs; it must not overlap `a`.
    //! \param[in]     a The number.
    //! \param[in]     b The limb.
    //! \return The carry out of `r[a.size() - 1]`, a full limb.
    constexpr limb addmul_1_portable(limbs       r,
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
  } // namespace detail

  //! \brief `r = a · b` for a limb `b`. With a 128-bit type, `a[i] · b + carry` runs in one accumulator, which
  //!        cannot overflow (`(2^64 − 1)² + 2^64 − 1 < 2^128`); otherwise \ref detail::mul_1_portable.
  //! \param[out] r The product's low `a.size()` limbs; may be `a` itself.
  //! \param[in]  a The number.
  //! \param[in]  b The limb.
  //! \return The product's high limb.
  constexpr limb mul_1(limbs       r,
                       const_limbs a,
                       limb        b) noexcept
  {
#if defined(__SIZEOF_INT128__)
    limb carry {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const auto sum {(static_cast<algebraical::detail::uint128>(a[i]) * b) + carry};
      r[i]  = static_cast<limb>(sum);
      carry = static_cast<limb>(sum >> limb_bits);
    }
    return carry;
#else
    return detail::mul_1_portable(r, a, b);
#endif
  }

  //! \brief `r += a · b` over `a.size()` limbs of `r`, for a limb `b`. With a 128-bit type,
  //!        `a[i] · b + r[i] + carry` runs in one accumulator, which cannot overflow
  //!        (`(2^64 − 1)² + 2 · (2^64 − 1) = 2^128 − 1`); otherwise \ref detail::addmul_1_portable.
  //! \param[in,out] r The accumulator, at least `a.size()` limbs; it must not overlap `a`.
  //! \param[in]     a The number.
  //! \param[in]     b The limb.
  //! \return The carry out of `r[a.size() - 1]`, a full limb.
  constexpr limb addmul_1(limbs       r,
                          const_limbs a,
                          limb        b) noexcept
  {
#if defined(__SIZEOF_INT128__)
    limb carry {0};
    for (std::size_t i {0}; i < a.size(); ++i) {
      const auto sum {(static_cast<algebraical::detail::uint128>(a[i]) * b) + r[i] + carry};
      r[i]  = static_cast<limb>(sum);
      carry = static_cast<limb>(sum >> limb_bits);
    }
    return carry;
#else
    return detail::addmul_1_portable(r, a, b);
#endif
  }

  //! \brief `r -= a · b` over `a.size()` limbs of `r`, for a limb `b`. It keeps the double-limb form on every
  //!        target: a 128-bit accumulator measured slower here, the subtraction's borrow breaking its chain.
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

  //! \brief The schoolbook square `r = a²`: each cross product once (the first row by `mul_1`, so nothing is
  //!        cleared first), then one pass that doubles them and adds the diagonal squares. From two to four limbs the
  //!        full product is faster, its rows longer than the triangle's.
  //! \param[out] r The square, `2 · a.size()` limbs; it must not overlap `a`.
  //! \param[in]  a The number, not empty.
  constexpr void sqr_basecase(limbs       r,
                              const_limbs a) noexcept
  {
    const std::size_t n {a.size()};
    if (n == 1) {
      const double_limb square {mul_wide(a[0], a[0])};
      r[0] = square.low;
      r[1] = square.high;
      return;
    }
    if (n <= 4) {
      mul_basecase(r, a, a);
      return;
    }
    r[0] = 0;
    r[n] = mul_1(r.subspan(1, n - 1), a.subspan(1), a[0]);
    for (std::size_t i {1}; i + 1 < n; ++i) {
      r[n + i] = addmul_1(r.subspan((2 * i) + 1, n - i - 1), a.subspan(i + 1), a[i]);
    }
    r[(2 * n) - 1] = 0;
    // r = 2r + Σ a[i]² · B^(2i): each pair of limbs doubled, the bit shifted out of it carried into the next pair.
    limb shifted {0};
    limb carry   {0};
    for (std::size_t i {0}; i < n; ++i) {
      const double_limb square {mul_wide(a[i], a[i])};
      const limb        low    {r[2 * i]};
      const limb        high   {r[(2 * i) + 1]};
      r[2 * i]       = add_with_carry((low << 1U) | shifted, square.low, carry);
      r[(2 * i) + 1] = add_with_carry((high << 1U) | (low >> (limb_bits - 1)), square.high, carry);
      shifted        = high >> (limb_bits - 1);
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
    constexpr void mul_fft(limbs       r,
                           const_limbs a,
                           const_limbs b);
  } // namespace detail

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

    //! \brief Toom's 4-way product (or square) of `a` and `b`, split in quarters of `k` limbs, evaluated at 0, ±1,
    //!        ±2, 3 and ∞, then interpolated through the even and odd parts, every intermediate nonnegative.
    //! \param[out] r      The product, `a.size() + b.size()` limbs.
    //! \param[in]  a,b    The factors, `a.size() >= b.size() > 3k`; equal when `square`.
    //! \param[in]  k      The size of a quarter, `⌈a.size() / 4⌉`.
    //! \param[in]  square Whether `b` is `a`, the evaluations and products then those of a square.
    constexpr void mul_toom4(limbs             r,
                             const_limbs       a,
                             const_limbs       b,
                             const std::size_t k,
                             bool              square);
  } // namespace detail

  //! \brief The square `r = a²`: the schoolbook square below `karatsuba_square_threshold`, Karatsuba's above,
  //!        Toom's 3-way from `toom3_square_threshold`, Toom's 4-way from `toom4_square_threshold`, Schönhage and
  //!        Strassen's from `fft_square_threshold`.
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
    if (a.size() < toom4_square_threshold) {
      detail::mul_toom3(r, a, a, (a.size() + 2) / 3, true);
      return;
    }
    if (a.size() < fft_square_threshold) {
      detail::mul_toom4(r, a, a, (a.size() + 3) / 4, true);
      return;
    }
    detail::mul_fft(r, a, a);
  }

  // Schönhage–Strassen multiplication: products modulo 2^(64n) + 1 by a negacyclic convolution, computed with a
  // fast Fourier transform over the ring Z / (2^N' + 1), where 2 is a root of unity of order 2N'; every root is a
  // power of two, so the transforms only shift, add and subtract. The pointwise products recurse while they are
  // large, and run on mul below. Residues modulo 2^(64n) + 1 take n + 1 limbs, normalised into [0, 2^(64n)]: the top
  // limb is 0, or 1 with every other limb 0. mul and sqr call it past fft_threshold and fft_square_threshold.

  namespace detail {

    //! \brief The parameters of a Schönhage–Strassen product: the tests force them low so that small operands take
    //!        every path, during compilation too.
    struct fft_config
    {
      std::size_t inner_threshold; //!< Pointwise products from this size (in limbs) recurse into the FFT.
      unsigned    max_log;         //!< The largest transform length, as its logarithm; 0 picks it by size.
    };

    //! \brief The defaults.
    inline constexpr fft_config fft_defaults {.inner_threshold = 6000, .max_log = 0};

    //! \brief The transform length, as its logarithm, for residues of `n` limbs: about `√n` pieces, so that a piece
    //!        and the inner ring grow alike (measured best from 4000 to 130000 limbs). \param[in] n The size. \return The logarithm.
    [[nodiscard]] constexpr unsigned fft_log(std::size_t n) noexcept
    {
      const auto bits {static_cast<unsigned>(std::bit_width(n))};
      return std::clamp((bits + 1U) / 2U, 2U, 16U);
    }

    //! \brief Folds the top limb into the others: `r = low − top (mod 2^(64n) + 1)`, normalised.
    //! \param[in,out] r The residue, `n + 1` limbs, its top limb any value.
    constexpr void fermat_normalize(limbs r) noexcept
    {
      const std::size_t n   {r.size() - 1};
      const limb        top {r[n]};
      if (top == 0) {
        return;
      }
      r[n] = 0;
      if (sub_1(r.first(n), r.first(n), top) != 0) {
        // low − top + 2^(64n) wrapped: the residue is one more.
        r[n] = add_1(r.first(n), r.first(n), 1);
      }
    }

    //! \brief `r = x + y (mod 2^(64n) + 1)`. \param[out] r The sum; may be `x` or `y`. \param[in] x,y The residues.
    constexpr void fermat_add(limbs       r,
                              const_limbs x,
                              const_limbs y) noexcept
    {
      (void)add_n(r, x, y);
      fermat_normalize(r);
    }

    //! \brief `r = x − y (mod 2^(64n) + 1)`. \param[out] r The difference; may be `x` or `y`.
    //! \param[in] x,y The residues.
    constexpr void fermat_sub(limbs       r,
                              const_limbs x,
                              const_limbs y) noexcept
    {
      if (sub_n(r, x, y) != 0) {
        // Wrapped modulo 2^(64(n + 1)): adding 2^(64n) + 1 there gives x − y + 2^(64n) + 1, nonnegative.
        const std::size_t n {r.size() - 1};
        r[n] += 1;
        (void)add_1(r, r, 1);
      }
      fermat_normalize(r);
    }

    //! \brief `r = −r (mod 2^(64n) + 1)`. \param[in,out] r The residue.
    constexpr void fermat_negate(limbs r) noexcept
    {
      // −r modulo 2^(64(n + 1)), then 2^(64n) + 1 added: 2^(64n) + 1 − r, from 1 to 2^(64n) + 1.
      for (limb& w : r) {
        w = ~w;
      }
      (void)add_1(r, r, 1);
      r[r.size() - 1] += 1;
      (void)add_1(r, r, 1);
      fermat_normalize(r);
    }

    /*!
     * \brief `r = x · 2^e (mod 2^(64n) + 1)`: `x · 2^e = c0 + c1 · 2^(64n)` for `e < 64n`, so `r = c0 − c1`, written
     *        in one pass and subtracted in another; from `64n` up, `2^(64n) = −1` negates.
     * \param[out] r       The product; it must not overlap `x`.
     * \param[in]  x       The residue.
     * \param[in]  e       The exponent, below `128n`.
     * \param[out] scratch At least `n + 2` limbs.
     */
    constexpr void fermat_mul_2exp(limbs       r,
                                   const_limbs x,
                                   std::size_t e,
                                   limbs       scratch) noexcept
    {
      const std::size_t n      {x.size() - 1};
      const std::size_t bits   {n * limb_bits};
      const bool        negate {e >= bits};
      if (negate) {
        e -= bits;
      }
      const std::size_t words {e / limb_bits};
      const auto        shift {static_cast<unsigned>(e % limb_bits)};
      // c0: the low n − words limbs of x, shifted, above `words` zero limbs; c1: the rest, in words + 2 limbs.
      const std::size_t kept  {n - words};
      std::fill(r.begin(), r.begin() + static_cast<std::ptrdiff_t>(words), limb {0});
      r[n] = 0;
      const limbs high {scratch.first(words + 2)};
      if (shift == 0) {
        std::ranges::copy(x.first(kept), r.begin() + static_cast<std::ptrdiff_t>(words));
        std::ranges::copy(x.subspan(kept), high.begin());
        high[words + 1] = 0;
      }
      else {
        const limb carry {lshift(r.subspan(words, kept), x.first(kept), shift)};
        high[words + 1] = lshift(high.first(words + 1), x.subspan(kept), shift);
        high[0]        |= carry;
      }
      if (sub(r, r, high) != 0) {
        // Wrapped modulo 2^(64(n + 1)): adding 2^(64n) + 1 there gives the residue.
        r[n] += 1;
        (void)add_1(r, r, 1);
      }
      fermat_normalize(r);
      if (negate) {
        fermat_negate(r);
      }
    }

    //! \brief Folds a nonnegative number of any length into a residue: `v = Σ c_j · 2^(64nj) ≡ Σ (−1)^j c_j`.
    //! \param[out] r       The residue, `n + 1` limbs.
    //! \param[in]  v       The number.
    //! \param[out] scratch `n + 1` limbs.
    constexpr void fermat_fold(limbs       r,
                               const_limbs v,
                               limbs       scratch) noexcept
    {
      const std::size_t n {r.size() - 1};
      std::ranges::fill(r, 0);
      std::ranges::fill(scratch, 0);
      bool odd {false};
      for (std::size_t offset {0}; offset < v.size(); offset += n) {
        const const_limbs chunk {v.subspan(offset, std::min(n, v.size() - offset))};
        // Each chunk is below 2^(64n): the top limb counts the carries, far below 2^64.
        (void)add(odd ? scratch : r, odd ? const_limbs {scratch} : const_limbs {r}, chunk);
        odd = !odd;
      }
      fermat_normalize(r);
      fermat_normalize(scratch);
      fermat_sub(r, r, scratch);
    }

    constexpr void mul_fermat(limbs             r,
                              const_limbs       x,
                              const_limbs       y,
                              const fft_config& config);

    //! \brief `r = x · y (mod 2^(64n) + 1)` for one pointwise product: the FFT again past the configured size,
    //!        otherwise the full product, folded.
    //! \param[out] r      The product, `n + 1` limbs; it must overlap neither factor.
    //! \param[in]  x,y    The residues; `y` may be `x`.
    //! \param[in]  config The parameters.
    constexpr void fermat_mul(limbs             r,
                              const_limbs       x,
                              const_limbs       y,
                              const fft_config& config)
    {
      const std::size_t n {x.size() - 1};
      // From 16 limbs, a transform of 4 pieces or more shrinks the ring: the recursion ends.
      if (n >= std::max<std::size_t>(config.inner_threshold, 16)) {
        mul_fermat(r, x, y, config);
        return;
      }
      if (x[n] != 0 || y[n] != 0) {
        // 2^(64n) = −1: the product is the other factor negated.
        std::ranges::copy(x[n] != 0 ? y : x, r.begin());
        fermat_negate(r);
        return;
      }
      std::vector<limb> product(2 * n, 0);
      if (x.data() == y.data()) {
        sqr(product, x.first(n));
      }
      else {
        mul(product, x.first(n), y.first(n));
      }
      std::vector<limb> scratch(n + 1, 0);
      fermat_fold(r, product, scratch);
    }

    //! \brief The plan of one transform: `K = 2^k` pieces of `m` limbs, in the ring of `inner + 1` limbs.
    struct fft_plan
    {
      unsigned    k;     //!< The logarithm of the length.
      std::size_t m;     //!< The limbs of a piece.
      std::size_t inner; //!< The limbs of the ring `Z / (2^(64·inner) + 1)`.
    };

    //! \brief The plan for residues of `n` limbs: the length divides `n` (pieces are whole limbs), and the ring holds
    //!        a coefficient of the negacyclic convolution, below `K · 2^(2·64m)` in magnitude, with its sign:
    //!        `64·inner >= 2·64m + k + 1`, a multiple of `K` (so that `θ = 2^(64·inner / K)` is a root of −1 of
    //!        order `2K`), and of the next level's own length when it recurses.
    //! \param[in] n      The size, at least 2.
    //! \param[in] config The parameters.
    //! \return The plan.
    [[nodiscard]] constexpr fft_plan plan_fft(std::size_t       n,
                                              const fft_config& config) noexcept
    {
      unsigned k               {config.max_log != 0 ? config.max_log : fft_log(n)};
      k = std::min(k, static_cast<unsigned>(std::countr_zero(n)));
      const std::size_t length {std::size_t {1} << k};
      const std::size_t m      {n / length};
      // The bits a coefficient needs, in limbs, rounded to a multiple of K / 64 limbs.
      std::size_t inner        {((2 * m * limb_bits) + k + 1 + limb_bits - 1) / limb_bits};
      std::size_t align        {std::max<std::size_t>(1, length / limb_bits)};
      if (inner >= config.inner_threshold) {
        // The next level splits it in 2^j pieces: j as wished, but no more than an eighth of it rounded up.
        unsigned j {config.max_log != 0 ? config.max_log : fft_log(inner)};
        while (j > 2 && (std::size_t {1} << j) > inner / 8) {
          --j;
        }
        align = std::max(align, std::size_t {1} << j);
      }
      inner               = ((inner + align - 1) / align) * align;
      return fft_plan {.k = k, .m = m, .inner = inner};
    }

    //! \brief The forward transform (Gentleman–Sande, decimation in frequency): natural order in, bit-reversed out.
    //! \param[in,out] a       The `K` residues, `inner + 1` limbs each, in one vector.
    //! \param[in]     plan    The plan.
    //! \param[out]    tmp     `inner + 1` limbs.
    //! \param[out]    scratch `2·inner + 2` limbs.
    constexpr void fft_forward(std::vector<limb>& a,
                               const fft_plan&    plan,
                               limbs              tmp,
                               limbs              scratch) noexcept
    {
      const std::size_t width  {plan.inner + 1};
      const std::size_t length {std::size_t {1} << plan.k};
      const std::size_t ring   {plan.inner * limb_bits};
      for (std::size_t span {length}; span >= 2; span /= 2) {
        const std::size_t half {span / 2};
        // The root of order span is 2^(2·ring / span).
        const std::size_t step {(2 * ring) / span};
        for (std::size_t start {0}; start < length; start += span) {
          for (std::size_t j {0}; j < half; ++j) {
            const limbs u {limbs {a}.subspan((start + j) * width, width)};
            const limbs v {limbs {a}.subspan((start + j + half) * width, width)};
            fermat_sub(tmp, u, v);
            fermat_add(u, u, v);
            fermat_mul_2exp(v, tmp, j * step, scratch);
          }
        }
      }
    }

    //! \brief The inverse transform (Cooley–Tukey, decimation in time) with the inverse roots: bit-reversed order
    //!        in, natural out, scaled by `K`.
    //! \param[in,out] a       The `K` residues.
    //! \param[in]     plan    The plan.
    //! \param[out]    tmp     `inner + 1` limbs.
    //! \param[out]    scratch `2·inner + 2` limbs.
    constexpr void fft_inverse(std::vector<limb>& a,
                               const fft_plan&    plan,
                               limbs              tmp,
                               limbs              scratch) noexcept
    {
      const std::size_t width  {plan.inner + 1};
      const std::size_t length {std::size_t {1} << plan.k};
      const std::size_t ring   {plan.inner * limb_bits};
      for (std::size_t span {2}; span <= length; span *= 2) {
        const std::size_t half {span / 2};
        const std::size_t step {(2 * ring) / span};
        for (std::size_t start {0}; start < length; start += span) {
          for (std::size_t j {0}; j < half; ++j) {
            const limbs u {limbs {a}.subspan((start + j) * width, width)};
            const limbs v {limbs {a}.subspan((start + j + half) * width, width)};
            // v · ω^(−j), ω^(−j) = 2^(2·ring − j·step).
            fermat_mul_2exp(tmp, v, j == 0 ? 0 : (2 * ring) - (j * step), scratch);
            fermat_sub(v, u, tmp);
            fermat_add(u, u, tmp);
          }
        }
      }
    }

    //! \brief Splits `x` (a residue of `n + 1` limbs, top limb 0) into `K` pieces of `m` limbs, the i-th weighted by
    //!        `θ^i`. \param[out] a The residues. \param[in] x The number. \param[in] plan The plan.
    //! \param[out] tmp `inner + 1` limbs. \param[out] scratch `2·inner + 2` limbs.
    constexpr void fft_split(std::vector<limb>& a,
                             const_limbs        x,
                             const fft_plan&    plan,
                             limbs              tmp,
                             limbs              scratch) noexcept
    {
      const std::size_t width  {plan.inner + 1};
      const std::size_t length {std::size_t {1} << plan.k};
      const std::size_t theta  {(plan.inner * limb_bits) >> plan.k};
      for (std::size_t i {0}; i < length; ++i) {
        const limbs piece {limbs {a}.subspan(i * width, width)};
        std::ranges::fill(tmp, 0);
        std::ranges::copy(x.subspan(i * plan.m, plan.m), tmp.begin());
        fermat_mul_2exp(piece, tmp, i * theta, scratch);
      }
    }

    /*!
     * \brief `r = x · y (mod 2^(64n) + 1)` by Schönhage–Strassen: the negacyclic convolution of the weighted pieces,
     *        through the transforms, the pointwise products, the inverse transform, the weights and `K` removed, then
     *        the signed coefficients summed back at their offsets and folded.
     * \param[out] r      The product, `n + 1` limbs; it must overlap neither factor.
     * \param[in]  x,y    The residues, `n + 1` limbs, `n` even; `y` may be `x` (the square transforms once).
     * \param[in]  config The parameters.
     */
    constexpr void mul_fermat(limbs             r,
                              const_limbs       x,
                              const_limbs       y,
                              const fft_config& config)
    {
      const std::size_t n {x.size() - 1};
      if (x[n] != 0 || y[n] != 0) {
        std::ranges::copy(x[n] != 0 ? y : x, r.begin());
        fermat_negate(r);
        return;
      }
      const fft_plan    plan   {plan_fft(n, config)};
      const std::size_t width  {plan.inner + 1};
      const std::size_t length {std::size_t {1} << plan.k};
      const std::size_t ring   {plan.inner * limb_bits};
      std::vector<limb> tmp(width, 0);
      std::vector<limb> scratch(2 * width, 0);
      std::vector<limb> a(length * width, 0);
      fft_split(a, x, plan, tmp, scratch);
      fft_forward(a, plan, tmp, scratch);
      const bool        square {x.data() == y.data()};
      std::vector<limb> b;
      if (!square) {
        b.assign(length * width, 0);
        fft_split(b, y, plan, tmp, scratch);
        fft_forward(b, plan, tmp, scratch);
      }
      for (std::size_t i {0}; i < length; ++i) {
        const limbs u {limbs {a}.subspan(i * width, width)};
        if (square) {
          fermat_mul(tmp, u, u, config);
        }
        else {
          fermat_mul(tmp, u, const_limbs {b}.subspan(i * width, width), config);
        }
        std::ranges::copy(tmp, u.begin());
      }
      fft_inverse(a, plan, tmp, scratch);
      // c_i = a_i · θ^(−i) / K = a_i · 2^(2·ring − i·ring / K − k), then summed at offset i·m by sign.
      const std::size_t total {n + width + 1};
      std::vector<limb> positive(total, 0);
      std::vector<limb> negative(total, 0);
      const std::size_t theta {ring >> plan.k};
      for (std::size_t i {0}; i < length; ++i) {
        const limbs u {limbs {a}.subspan(i * width, width)};
        fermat_mul_2exp(tmp, u, (2 * ring) - (i * theta) - plan.k, scratch);
        // A coefficient lies within ±2^(64·inner − 1): a residue past that is negative.
        const bool below_zero {(tmp[plan.inner] | (tmp[plan.inner - 1] >> (limb_bits - 1))) != 0};
        if (below_zero) {
          fermat_negate(tmp);
        }
        detail::add_into(limbs {below_zero ? negative : positive}.subspan(i * plan.m), tmp);
      }
      std::vector<limb> low(n + 1, 0);
      std::vector<limb> fold(n + 1, 0);
      fermat_fold(r, positive, fold);
      fermat_fold(low, negative, fold);
      fermat_sub(r, r, low);
    }

    /*!
     * \brief The product `r = a · b` by Schönhage–Strassen: modulo `2^(64n) + 1` for `n >= a.size() + b.size()`,
     *        rounded so that the transform splits it, where nothing wraps.
     * \param[out] r      The product, `a.size() + b.size()` limbs; it must overlap neither factor.
     * \param[in]  a,b    The factors; `b` may be `a` (a square).
     * \param[in]  config The parameters.
     */
    constexpr void mul_fft(limbs             r,
                           const_limbs       a,
                           const_limbs       b,
                           const fft_config& config)
    {
      const std::size_t size   {a.size() + b.size()};
      const unsigned    k      {config.max_log != 0 ? config.max_log : fft_log(size)};
      const std::size_t length {std::size_t {1} << k};
      const std::size_t n      {((size + length - 1) / length) * length};
      std::vector<limb> x(n + 1, 0);
      std::ranges::copy(a, x.begin());
      std::vector<limb> product(n + 1, 0);
      if (a.data() == b.data() && a.size() == b.size()) {
        mul_fermat(product, x, x, config);
      }
      else {
        std::vector<limb> y(n + 1, 0);
        std::ranges::copy(b, y.begin());
        mul_fermat(product, x, y, config);
      }
      std::ranges::copy(const_limbs {product}.first(size), r.begin());
    }

    //! \brief \ref mul_fft with the default parameters. \param[out] r The product. \param[in] a,b The factors.
    constexpr void mul_fft(limbs       r,
                           const_limbs a,
                           const_limbs b)
    {
      mul_fft(r, a, b, fft_defaults);
    }
  } // namespace detail

  //! \brief The product `r = a · b`: the schoolbook product while the shorter factor is below
  //!        `karatsuba_threshold`; Karatsuba's above, Toom's 3-way from `toom3_threshold` and 4-way from
  //!        `toom4_threshold` when the factors split in three or four, Schönhage and Strassen's from
  //!        `fft_threshold`, and for factors of unequal sizes a sum of balanced products.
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
    if (nb >= fft_threshold) {
      detail::mul_fft(r, a, b);
      return;
    }
    const std::size_t quarter {(na + 3) / 4};
    if (nb >= toom4_threshold && nb > 3 * quarter) {
      detail::mul_toom4(r, a, b, quarter, false);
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

    //! \brief `q = a / d` for an odd limb `d` that divides `a` exactly, by Hensel's division: each quotient limb is
    //!        the running limb times `d`'s inverse modulo 2^64, and the high half of its product by `d` the borrow
    //!        into the next; one multiplication per limb where a division takes several.
    //! \param[out] q The quotient, `a.size()` limbs; may be `a` itself.
    //! \param[in]  a The dividend, a multiple of `d`.
    //! \param[in]  d The divisor, odd.
    constexpr void divexact_1(limbs       q,
                              const_limbs a,
                              limb        d) noexcept
    {
      // Newton's iteration doubles the correct low bits of the inverse: d·d ≡ 1 modulo 8 gives three, five steps 96.
      limb inverse {d};
      for (int step {0}; step < 5; ++step) {
        inverse *= 2 - (d * inverse);
      }
      limb borrow {0};
      for (std::size_t i {0}; i < a.size(); ++i) {
        const limb x        {a[i]};
        const limb quotient {(x - borrow) * inverse};
        const limb carry    {static_cast<limb>(x < borrow)};
        q[i]   = quotient;
        borrow = mul_wide(quotient, d).high + carry;
      }
    }
  } // namespace detail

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
      divexact_1(two, two, 3);               // c1 + c2 + 3c3 + 5c4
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

    //! \brief The values of `a0 + a1·X + a2·X² + a3·X³` at ±1, ±2 and 3, each `k + 1` limbs, those at −1 and −2
    //!        as a magnitude and a sign.
    struct toom4_values
    {
      std::vector<limb> at_one;                  //!< The value at 1.
      std::vector<limb> at_minus_one;            //!< The magnitude of the value at −1.
      std::vector<limb> at_two;                  //!< The value at 2.
      std::vector<limb> at_minus_two;            //!< The magnitude of the value at −2.
      std::vector<limb> at_three;                //!< The value at 3.
      bool              negative_one {false};    //!< Whether the value at −1 is negative.
      bool              negative_two {false};    //!< Whether the value at −2 is negative.
    };

    //! \brief `r = |even − odd|` and `r' = even + odd`, two values of `k + 1` limbs.
    //! \param[out] sum        `even + odd`.
    //! \param[out] difference `|even − odd|`.
    //! \param[in]  even,odd   The even and odd parts, `k + 1` limbs each.
    //! \return Whether `even − odd` is negative.
    constexpr bool toom4_pair(limbs       sum,
                              limbs       difference,
                              const_limbs even,
                              const_limbs odd) noexcept
    {
      (void)add_n(sum, even, odd);
      const bool negative {compare(even, odd) < 0};
      if (negative) {
        (void)sub_n(difference, odd, even);
      }
      else {
        (void)sub_n(difference, even, odd);
      }
      return negative;
    }

    //! \brief Evaluates a factor split in quarters of `k` limbs.
    //! \param[in] a The factor, more than `3k` limbs and at most `4k`.
    //! \param[in] k The size of a quarter.
    //! \return Its values at ±1, ±2 and 3, each below 40·B^k.
    constexpr toom4_values toom4_evaluate(const_limbs       a,
                                          const std::size_t k)
    {
      const const_limbs a0 {a.first(k)};
      const const_limbs a1 {a.subspan(k, k)};
      const const_limbs a2 {a.subspan(2 * k, k)};
      const const_limbs a3 {a.subspan(3 * k)};
      toom4_values      v  {.at_one       = std::vector<limb>(k + 1, 0),
                            .at_minus_one = std::vector<limb>(k + 1, 0),
                            .at_two       = std::vector<limb>(k + 1, 0),
                            .at_minus_two = std::vector<limb>(k + 1, 0),
                            .at_three     = std::vector<limb>(k + 1, 0),
                            .negative_one = false,
                            .negative_two = false};
      // ±1: (a0 + a2) ± (a1 + a3).
      std::vector<limb> even(k + 1, 0);
      std::vector<limb> odd(k + 1, 0);
      even[k]        = add(limbs {even}.first(k), a0, a2);
      odd[k]         = add(limbs {odd}.first(k), a1, a3);
      v.negative_one = toom4_pair(v.at_one, v.at_minus_one, even, odd);
      // ±2: (a0 + 4·a2) ± 2·(a1 + 4·a3).
      std::ranges::fill(even, 0);
      std::ranges::copy(a2, even.begin());
      (void)lshift(even, even, 2U);
      (void)add(even, even, a0);
      std::ranges::fill(odd, 0);
      std::ranges::copy(a3, odd.begin());
      (void)lshift(odd, odd, 2U);
      (void)add(odd, odd, a1);
      (void)lshift(odd, odd, 1U);
      v.negative_two = toom4_pair(v.at_two, v.at_minus_two, even, odd);
      // 3: ((3·a3 + a2)·3 + a1)·3 + a0.
      const limbs three {v.at_three};
      std::ranges::copy(a3, three.begin());
      (void)mul_1(three, three, 3);
      (void)add(three, three, a2);
      (void)mul_1(three, three, 3);
      (void)add(three, three, a1);
      (void)mul_1(three, three, 3);
      (void)add(three, three, a0);
      return v;
    }

    //! \brief `x ← x − m·y` for a small limb `m`, a result the caller knows to be nonnegative.
    //! \param[in,out] x The minuend, longer than `y`.
    //! \param[in]     y The subtrahend's factor.
    //! \param[in]     m The multiplier.
    constexpr void submul_small(limbs       x,
                                const_limbs y,
                                limb        m) noexcept
    {
      const limb borrow {submul_1(x.first(y.size()), y, m)};
      (void)sub_1(x.subspan(y.size()), x.subspan(y.size()), borrow);
    }

    constexpr void mul_toom4(limbs             r,
                             const_limbs       a,
                             const_limbs       b,
                             const std::size_t k,
                             bool              square)
    {
      const toom4_values va          {toom4_evaluate(a, k)};
      toom4_values       evaluated_b {};
      if (!square) {
        evaluated_b = toom4_evaluate(b, k);
      }
      const toom4_values& vb {square ? va : evaluated_b};
      // r(0) = a0·b0 in r[0, 2k) and r(∞) = a3·b3 in r[6k, …), the middle zero.
      toom3_point_product(r.first(2 * k), a.first(k), b.first(k), square);
      for (limb& x : r.subspan(2 * k, 4 * k)) {
        x = 0;
      }
      const limbs infinity {r.subspan(6 * k)};
      if (square) {
        sqr(infinity, a.subspan(3 * k));
      }
      else {
        mul(infinity, a.subspan(3 * k), b.subspan(3 * k));
      }
      const std::size_t width {(2 * k) + 2};
      std::vector<limb> one(width, 0);
      std::vector<limb> minus_one(width, 0);
      std::vector<limb> two(width, 0);
      std::vector<limb> minus_two(width, 0);
      std::vector<limb> three(width, 0);
      toom3_point_product(one, va.at_one, vb.at_one, square);
      toom3_point_product(minus_one, va.at_minus_one, vb.at_minus_one, square);
      toom3_point_product(two, va.at_two, vb.at_two, square);
      toom3_point_product(minus_two, va.at_minus_two, vb.at_minus_two, square);
      toom3_point_product(three, va.at_three, vb.at_three, square);
      const bool        negative_one {va.negative_one != vb.negative_one};
      const bool        negative_two {va.negative_two != vb.negative_two};
      const const_limbs c0           {r.first(2 * k)};
      const const_limbs c6           {infinity.first(normalized_size(infinity))};
      // The odd parts (c_i the product's coefficients), from the differences at ±1 and ±2:
      std::vector<limb> odd_one(one);
      sub_signed(odd_one, minus_one, negative_one);                  // r(1) − r(−1) = 2·(c1 + c3 + c5)
      (void)rshift(odd_one, odd_one, 1U);                            // c1 + c3 + c5
      std::vector<limb> odd_two(two);
      sub_signed(odd_two, minus_two, negative_two);                  // r(2) − r(−2) = 4·(c1 + 4c3 + 16c5)
      (void)rshift(odd_two, odd_two, 2U);                            // c1 + 4c3 + 16c5
      // The even parts, then c2 and c4:
      (void)sub(one, one, odd_one);                                  // c0 + c2 + c4 + c6
      (void)sub(one, one, c0);
      (void)sub(one, one, c6);                                       // c2 + c4
      (void)sub(two, two, odd_two);
      (void)sub(two, two, odd_two);                                  // c0 + 4c2 + 16c4 + 64c6
      (void)sub(two, two, c0);
      submul_small(two, c6, 64);                                     // 4c2 + 16c4
      submul_small(two, limbs {one}.first(normalized_size(one)), 4); // 12c4
      (void)rshift(two, two, 2U);
      divexact_1(two, two, 3);                                       // c4
      const limbs c4 {two};
      const limbs c2 {one};
      (void)sub(c2, c2, c4);                                         // c2
      // The value at 3, its even part removed, then the odd coefficients:
      (void)sub(three, three, c0);
      submul_small(three, limbs {c2}.first(normalized_size(c2)), 9);
      submul_small(three, limbs {c4}.first(normalized_size(c4)), 81);
      submul_small(three, c6, 729);                 // 3c1 + 27c3 + 243c5
      divexact_1(three, three, 3);                  // c1 + 9c3 + 81c5
      (void)sub(three, three, odd_one);             // 8c3 + 80c5
      (void)rshift(three, three, 3U);               // c3 + 10c5
      (void)sub(odd_two, odd_two, odd_one);         // 3c3 + 15c5
      divexact_1(odd_two, odd_two, 3);              // c3 + 5c5
      (void)sub(three, three, odd_two);             // 5c5
      divexact_1(three, three, 5);                  // c5
      const limbs c5 {three};
      submul_small(odd_two, limbs {c5}.first(normalized_size(c5)), 5);
      const limbs c3 {odd_two};                     // c3
      (void)sub(odd_one, odd_one, c3);
      (void)sub(odd_one, odd_one, c5);
      const limbs c1 {odd_one};                     // c1
      add_into(r.subspan(k), c1.first(normalized_size(c1)));
      add_into(r.subspan(2 * k), c2.first(normalized_size(c2)));
      add_into(r.subspan(3 * k), c3.first(normalized_size(c3)));
      add_into(r.subspan(4 * k), c4.first(normalized_size(c4)));
      add_into(r.subspan(5 * k), c5.first(normalized_size(c5)));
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
