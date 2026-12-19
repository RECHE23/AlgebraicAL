// The word arithmetic: each primitive checked by its defining identity (a product, a division certificate, the
// bounds of a reciprocal) on chosen and random limbs, and the portable forms against the public ones, at run time and
// during compilation.
#include <array>
#include <cstddef>
#include <cstdint>

#include <algebraical/core/limb.hpp>
#include <algebraical/core/random.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::double_limb;
  using algebraical::limb;
  using algebraical::limb_max;

  constexpr limb top_bit {limb {1} << 63U};

  // A three-limb value, most significant first.
  struct triple
  {
    limb l2;
    limb l1;
    limb l0;
  };

  constexpr bool operator==(const triple& a,
                            const triple& b)
  {
    return a.l2 == b.l2 && a.l1 == b.l1 && a.l0 == b.l0;
  }

  // (d1, d0) · q + (r1, r0), as three limbs.
  constexpr triple mul_add_2x1(limb d1,
                               limb d0,
                               limb q,
                               limb r1,
                               limb r0)
  {
    const double_limb p0    {algebraical::mul_wide(d0, q)};
    const double_limb p1    {algebraical::mul_wide(d1, q)};
    limb              carry {0};
    const limb        l0    {algebraical::add_with_carry(p0.low, r0, carry)};
    limb              l1    {algebraical::add_with_carry(p0.high, p1.low, carry)};
    limb              l2    {p1.high + carry};
    carry              = 0;
    l1                 = algebraical::add_with_carry(l1, r1, carry);
    l2                += carry;
    return triple {.l2 = l2, .l1 = l1, .l0 = l0};
  }

  // The division certificate of (high, low) / d: q · d + r = (high, low) and r < d.
  constexpr bool certifies_2by1(limb                             high,
                                limb                             low,
                                limb                             d,
                                const algebraical::limb_division q)
  {
    return q.remainder < d && mul_add_2x1(0, d, q.quotient, 0, q.remainder) == triple {.l2 = 0, .l1 = high, .l0 = low};
  }

  // The certificate of (u2, u1, u0) / (d1, d0): q · d + r = u and r < d.
  constexpr bool certifies_3by2(limb                                  u2,
                                limb                                  u1,
                                limb                                  u0,
                                limb                                  d1,
                                limb                                  d0,
                                const algebraical::limb_division_3by2 q)
  {
    const bool below {q.remainder_high < d1 || (q.remainder_high == d1 && q.remainder_low < d0)};
    return below
           && mul_add_2x1(d1, d0, q.quotient, q.remainder_high, q.remainder_low)
           == triple {.l2 = u2, .l1 = u1, .l0 = u0};
  }

  // v = ⌊(2^128 - 1) / d⌋ - 2^64: (v + 2^64) · d = (v · d) + d · 2^64 fits two limbs, and adding d once more does not.
  constexpr bool is_reciprocal_2by1(limb d,
                                    limb v)
  {
    const double_limb p     {algebraical::mul_wide(v, d)};
    limb              carry {0};
    const limb        high  {algebraical::add_with_carry(p.high, d, carry)};
    if (carry != 0) {
      return false;
    }
    limb next {0};
    (void)algebraical::add_with_carry(p.low, d, next);
    (void)algebraical::add_with_carry(high, 0, next);
    return next != 0;
  }

  // v = ⌊(2^192 - 1) / (d1, d0)⌋ - 2^64: (v + 2^64) · d fits three limbs, and adding d once more does not.
  constexpr bool is_reciprocal_3by2(limb d1,
                                    limb d0,
                                    limb v)
  {
    const triple vd    {mul_add_2x1(d1, d0, v, 0, 0)};
    limb         carry {0};
    const limb   l1    {algebraical::add_with_carry(vd.l1, d0, carry)};
    const limb   l2    {algebraical::add_with_carry(vd.l2, d1, carry)};
    if (carry != 0) {
      return false;
    }
    limb next {0};
    (void)algebraical::add_with_carry(vd.l0, d0, next);
    (void)algebraical::add_with_carry(l1, d1, next);
    (void)algebraical::add_with_carry(l2, 0, next);
    return next != 0;
  }

  constexpr bool word_identities()
  {
    limb carry {1};
    if (algebraical::add_with_carry(limb_max, 0, carry) != 0 || carry != 1) {
      return false;
    }
    limb borrow {1};
    if (algebraical::sub_with_borrow(0, 0, borrow) != limb_max || borrow != 1) {
      return false;
    }
    const double_limb square {algebraical::mul_wide(limb_max, limb_max)};
    return square.high == limb_max - 1 && square.low == 1 && algebraical::bit_width(0) == 0
           && algebraical::bit_width(top_bit) == 64;
  }

  constexpr bool division_identities()
  {
    const limb d {top_bit | 12345U};
    const limb v {algebraical::reciprocal_2by1(d)};
    const limb e {top_bit | (limb {1} << 40U)};
    return is_reciprocal_2by1(d, v) && certifies_2by1(d - 1, limb_max, d, algebraical::div_2by1(d - 1, limb_max, d, v))
           && is_reciprocal_3by2(d, e, algebraical::reciprocal_3by2(d, e))
           && certifies_3by2(d - 1, 7, 9, d, e, algebraical::div_3by2(d - 1, 7, 9, d, e,
                                                                      algebraical::reciprocal_3by2(d, e)));
  }

  static_assert(word_identities());
  static_assert(division_identities());
  static_assert(algebraical::detail::mul_wide_portable(limb_max, 3).high == 2);
  static_assert(algebraical::detail::div_wide_portable(1, 0, top_bit).quotient == 2);
} // namespace

TEST(core_limb_carry_and_borrow)
{
  EXPECT(word_identities());
  limb carry {0};
  EXPECT_EQ(algebraical::add_with_carry(1, 2, carry), 3U);
  EXPECT_EQ(carry, 0U);
  EXPECT_EQ(algebraical::add_with_carry(limb_max, 1, carry), 0U);
  EXPECT_EQ(carry, 1U);
  EXPECT_EQ(algebraical::add_with_carry(limb_max, limb_max, carry), limb_max);
  EXPECT_EQ(carry, 1U);
  limb borrow {0};
  EXPECT_EQ(algebraical::sub_with_borrow(5, 3, borrow), 2U);
  EXPECT_EQ(borrow, 0U);
  EXPECT_EQ(algebraical::sub_with_borrow(3, 5, borrow), limb_max - 1);
  EXPECT_EQ(borrow, 1U);
  EXPECT_EQ(algebraical::sub_with_borrow(0, limb_max, borrow), 0U);
  EXPECT_EQ(borrow, 1U);
}

TEST(core_limb_products)
{
  algebraical::splitmix64 g {1};
  for (int k {0}; k < 20000; ++k) {
    const limb        a {k < 2 ? limb_max : g.next() >> (g.next() % 64)};
    const limb        b {g.next() >> (g.next() % 64)};
    const double_limb p {algebraical::mul_wide(a, b)};
    const double_limb q {algebraical::detail::mul_wide_portable(a, b)};
    EXPECT(p.high == q.high && p.low == q.low);
    EXPECT_EQ(p.low, a * b);
  }
}

TEST(core_limb_portable_division)
{
  algebraical::splitmix64 g {2};
  for (int k {0}; k < 50000; ++k) {
    const limb d    {top_bit | (g.next() >> (g.next() % 64))};
    const limb high {g.below(d)};
    const limb low  {g.next()};
    EXPECT(certifies_2by1(high, low, d, algebraical::detail::div_wide_portable(high, low, d)));
  }
  // Divisors whose low half is zero or all ones, which stress the two correction loops.
  for (const limb d : std::array<limb, 4> {top_bit, limb_max, top_bit | limb {0xFFFF'FFFF}, limb {0x8000'0001'0000'0000}}) {
    for (const limb high : {limb {0}, d - 1, d >> 1U}) {
      for (const limb low : {limb {0}, limb_max, top_bit}) {
        EXPECT(certifies_2by1(high, low, d, algebraical::detail::div_wide_portable(high, low, d)));
      }
    }
  }
}

TEST(core_limb_reciprocal_division)
{
  algebraical::splitmix64 g {3};
  for (int k {0}; k < 50000; ++k) {
    const limb d {top_bit | (g.next() >> (g.next() % 64))};
    const limb v {algebraical::reciprocal_2by1(d)};
    EXPECT(is_reciprocal_2by1(d, v));
    EXPECT_EQ(v, algebraical::detail::div_wide_portable(~d, limb_max, d).quotient);
    const limb high {g.below(d)};
    const limb low  {g.next()};
    EXPECT(certifies_2by1(high, low, d, algebraical::div_2by1(high, low, d, v)));
  }
  for (const limb d : {top_bit, limb_max, top_bit + 1}) {
    const limb v {algebraical::reciprocal_2by1(d)};
    for (const limb high : {limb {0}, d - 1}) {
      for (const limb low : {limb {0}, limb_max, d, d - 1}) {
        EXPECT(certifies_2by1(high, low, d, algebraical::div_2by1(high, low, d, v)));
      }
    }
  }
}

TEST(core_limb_three_by_two)
{
  algebraical::splitmix64 g {4};
  for (int k {0}; k < 50000; ++k) {
    const limb d1 {top_bit | (g.next() >> (g.next() % 64))};
    const limb d0 {g.next() >> (g.next() % 64)};
    const limb v  {algebraical::reciprocal_3by2(d1, d0)};
    EXPECT(is_reciprocal_3by2(d1, d0, v));
    // (u2, u1) < (d1, d0).
    const limb u2 {g.below(d1)};
    const limb u1 {g.next()};
    const limb u0 {g.next()};
    EXPECT(certifies_3by2(u2, u1, u0, d1, d0, algebraical::div_3by2(u2, u1, u0, d1, d0, v)));
  }
  // The last pair needs the reciprocal of d1 lowered twice by the product with d0.
  for (const limb d1 : {top_bit, limb_max, top_bit + 1, limb {0x8000'0000'0000'01D6}}) {
    for (const limb d0 : {limb {0}, limb {1}, limb_max, top_bit, limb {0xFFFF'FFFF'FFFF'FF73}}) {
      const limb v {algebraical::reciprocal_3by2(d1, d0)};
      EXPECT(is_reciprocal_3by2(d1, d0, v));
      for (const limb u2 : {limb {0}, d1 - 1}) {
        for (const limb u1 : {limb {0}, limb_max, d0}) {
          for (const limb u0 : {limb {0}, limb_max}) {
            EXPECT(certifies_3by2(u2, u1, u0, d1, d0, algebraical::div_3by2(u2, u1, u0, d1, d0, v)));
          }
        }
      }
      // (u2, u1) = (d1, d0 - 1): the largest admissible top.
      if (d0 != 0) {
        EXPECT(certifies_3by2(d1, d0 - 1, limb_max, d1, d0, algebraical::div_3by2(d1, d0 - 1, limb_max, d1, d0, v)));
      }
    }
  }
}

TEST(core_limb_compile_time)
{
  EXPECT(division_identities());
  constexpr std::array<limb, 2> widths {algebraical::bit_width(1), algebraical::bit_width(limb_max)};
  EXPECT_EQ(widths[0], 1U);
  EXPECT_EQ(widths[1], 64U);
}
