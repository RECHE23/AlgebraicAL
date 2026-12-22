// The natural-number kernels: carries through runs of all-ones limbs, the products by a limb, the shifts, Karatsuba,
// Toom-3 and Toom-4 against the schoolbook product on either side of every threshold, Hensel's exact division, and
// the divisions (Knuth's and by halves) by their certificates, with operands that force the quotient corrections.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/natural.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  namespace natural = algebraical::natural;
  using algebraical::limb;
  using algebraical::limb_max;
  using limb_vector = std::vector<limb>;

  constexpr limb top_bit {limb {1} << 63U};

  // `n` random limbs, some runs of zeros and of all ones among them.
  limb_vector random_limbs(algebraical::splitmix64& g,
                           std::size_t              n)
  {
    limb_vector out(n);
    for (limb& x : out) {
      const limb kind {g.below(8)};
      x = g.next();
      if (kind == 0) {
        x = 0;
      }
      else if (kind == 1) {
        x = limb_max;
      }
    }
    return out;
  }

  // The schoolbook product, the reference of the subquadratic ones.
  limb_vector reference_product(const limb_vector& a,
                                const limb_vector& b)
  {
    limb_vector r(a.size() + b.size(), 0);
    if (a.size() >= b.size()) {
      natural::mul_basecase(r, a, b);
    }
    else {
      natural::mul_basecase(r, b, a);
    }
    return r;
  }

  limb_vector product(const limb_vector& a,
                      const limb_vector& b)
  {
    limb_vector r(a.size() + b.size(), 0);
    natural::mul(r, a, b);
    return r;
  }

  // q · b + r, over `size` limbs.
  limb_vector recompose(const limb_vector& q,
                        const limb_vector& b,
                        const limb_vector& r,
                        std::size_t        size)
  {
    limb_vector out(q.size() + b.size(), 0);
    natural::mul_basecase(out, q.size() >= b.size() ? q : b, q.size() >= b.size() ? b : q);
    (void)natural::add(out, out, r);
    out.resize(size);
    return out;
  }

  // Divides by the span kernel (or by a limb for a one-limb divisor) and checks q · b + r = a with r < b.
  bool division_certified(const limb_vector& a,
                          const limb_vector& b)
  {
    if (b.size() == 1) {
      limb_vector q(a.size(), 0);
      const limb  r {natural::divrem_1(q, a, b[0])};
      return r < b[0] && recompose(q, b, limb_vector {r}, a.size()) == a && natural::mod_1(a, b[0]) == r;
    }
    limb_vector q(a.size() - b.size() + 1, 0);
    limb_vector r(b.size(), 0);
    natural::divrem(q, r, a, b);
    limb_vector padded {a};
    padded.resize(q.size() + b.size(), 0);
    return natural::compare_same_size(r, b) < 0 && recompose(q, b, r, padded.size()) == padded;
  }

  constexpr bool compile_time_product()
  {
    // (2^64 - 1)^2 = 2^128 - 2^65 + 1, and Karatsuba on 40 × 40 limbs agrees with the schoolbook product.
    std::vector<limb> a(40, limb_max);
    std::vector<limb> r(80, 0);
    std::vector<limb> s(80, 0);
    natural::mul(r, a, a);
    natural::mul_basecase(s, a, a);
    return r == s && r[0] == 1 && r[40] == limb_max - 1;
  }

  constexpr bool compile_time_division()
  {
    std::vector<limb> a {5, 6, 7, 8};
    std::vector<limb> b {limb_max, top_bit};
    std::vector<limb> q(3, 0);
    std::vector<limb> r(2, 0);
    natural::divrem(q, r, a, b);
    std::vector<limb> back(5, 0);
    natural::mul_basecase(back, q, b);
    (void)natural::add(back, back, r);
    return back == std::vector<limb> {5, 6, 7, 8, 0};
  }

  static_assert(compile_time_product());
  static_assert(compile_time_division());
} // namespace

TEST(integer_natural_sizes_and_comparison)
{
  EXPECT_EQ(natural::normalized_size(limb_vector {}), 0U);
  EXPECT_EQ(natural::normalized_size(limb_vector {0, 0}), 0U);
  EXPECT_EQ(natural::normalized_size(limb_vector {1, 0, 2, 0}), 3U);
  EXPECT_EQ(natural::compare_same_size(limb_vector {1, 2}, limb_vector {1, 2}), 0);
  EXPECT_EQ(natural::compare_same_size(limb_vector {9, 1}, limb_vector {1, 2}), -1);
  EXPECT_EQ(natural::compare_same_size(limb_vector {1, 3}, limb_vector {9, 2}), 1);
  EXPECT_EQ(natural::compare(limb_vector {1}, limb_vector {0, 1}), -1);
  EXPECT_EQ(natural::compare(limb_vector {0, 1}, limb_vector {1}), 1);
  EXPECT_EQ(natural::compare(limb_vector {4, 1}, limb_vector {4, 1}), 0);
}

TEST(integer_natural_addition_and_subtraction)
{
  limb_vector r(3, 0);
  EXPECT_EQ(natural::add_1(r, limb_vector {limb_max, limb_max, 5}, 1), 0U);
  EXPECT(r == (limb_vector {0, 0, 6}));
  EXPECT_EQ(natural::add_1(r, limb_vector {limb_max, limb_max, limb_max}, 2), 1U);
  EXPECT(r == (limb_vector {1, 0, 0}));
  limb_vector empty;
  EXPECT_EQ(natural::add_1(empty, empty, 7), 7U);
  EXPECT_EQ(natural::add_n(r, limb_vector {limb_max, 1, limb_max}, limb_vector {1, limb_max, 0}), 1U);
  EXPECT(r == (limb_vector {0, 1, 0}));
  EXPECT_EQ(natural::add_n(r, limb_vector {limb_max, 1, 5}, limb_vector {1, limb_max, 0}), 0U);
  EXPECT(r == (limb_vector {0, 1, 6}));
  EXPECT_EQ(natural::add(r, limb_vector {limb_max, limb_max, limb_max}, limb_vector {1}), 1U);
  EXPECT(r == (limb_vector {0, 0, 0}));
  EXPECT_EQ(natural::sub_1(r, limb_vector {0, 0, 1}, 1), 0U);
  EXPECT(r == (limb_vector {limb_max, limb_max, 0}));
  EXPECT_EQ(natural::sub_1(r, limb_vector {0, 0, 0}, 1), 1U);
  EXPECT(r == (limb_vector {limb_max, limb_max, limb_max}));
  EXPECT_EQ(natural::sub_n(r, limb_vector {0, 5, 1}, limb_vector {1, 5, 0}), 0U);
  EXPECT(r == (limb_vector {limb_max, limb_max, 0}));
  EXPECT_EQ(natural::sub(r, limb_vector {0, 0, 0}, limb_vector {1, 0}), 1U);
  EXPECT(r == (limb_vector {limb_max, limb_max, limb_max}));
  // In place.
  limb_vector x {limb_max, 3};
  EXPECT_EQ(natural::add(x, x, limb_vector {2}), 0U);
  EXPECT(x == (limb_vector {1, 4}));
}

TEST(integer_natural_products_by_a_limb)
{
  limb_vector r(2, 0);
  EXPECT_EQ(natural::mul_1(r, limb_vector {limb_max, limb_max}, limb_max), limb_max - 1);
  EXPECT(r == (limb_vector {1, limb_max}));
  limb_vector acc {limb_max, limb_max, 0};
  EXPECT_EQ(natural::addmul_1(acc, limb_vector {limb_max, limb_max}, limb_max), limb_max);
  EXPECT(acc == (limb_vector {0, limb_max, 0}));
  limb_vector minuend {0, 0, 1};
  EXPECT_EQ(natural::submul_1(minuend, limb_vector {limb_max, limb_max}, limb_max), limb_max);
  EXPECT(minuend == (limb_vector {limb_max, 0, 1}));
  // r + a·b - a·b = r on random operands.
  algebraical::splitmix64 g {11};
  for (int k {0}; k < 200; ++k) {
    const limb_vector a      {random_limbs(g, 1 + static_cast<std::size_t>(g.below(9)))};
    limb_vector       acc2   {random_limbs(g, a.size())};
    const limb_vector before {acc2};
    const limb        b      {g.next()};
    const limb        carry  {natural::addmul_1(acc2, a, b)};
    const limb        borrow {natural::submul_1(acc2, a, b)};
    EXPECT_EQ(carry, borrow);
    EXPECT(acc2 == before);
  }
  // The 128-bit accumulators against the portable forms, all-ones operands included (every carry at its largest).
  for (int k {0}; k < 200; ++k) {
    const limb_vector a    {random_limbs(g, 1 + static_cast<std::size_t>(g.below(9)))};
    const limb        b    {k % 5 == 0 ? limb_max : g.next()};
    const limb_vector r0   {random_limbs(g, a.size())};
    limb_vector       fast {r0};
    limb_vector       slow {r0};
    EXPECT_EQ(natural::mul_1(fast, a, b), natural::detail::mul_1_portable(slow, a, b));
    EXPECT(fast == slow);
    fast = r0;
    slow = r0;
    EXPECT_EQ(natural::addmul_1(fast, a, b), natural::detail::addmul_1_portable(slow, a, b));
    EXPECT(fast == slow);
  }
}

TEST(integer_natural_shifts)
{
  limb_vector r(2, 0);
  EXPECT_EQ(natural::lshift(r, limb_vector {top_bit | 1U, 1}, 1U), 0U);
  EXPECT(r == (limb_vector {2, 3}));
  EXPECT_EQ(natural::lshift(r, limb_vector {0, limb_max}, 4U), 15U);
  EXPECT_EQ(natural::rshift(r, limb_vector {3, 1}, 1U), top_bit);
  EXPECT(r == (limb_vector {top_bit | 1U, 0}));
  limb_vector empty;
  EXPECT_EQ(natural::lshift(empty, empty, 3U), 0U);
  EXPECT_EQ(natural::rshift(empty, empty, 3U), 0U);
  // In place, both ways.
  limb_vector x {1, 2, 3};
  (void)natural::lshift(x, x, 63U);
  (void)natural::rshift(x, x, 63U);
  EXPECT(x == (limb_vector {1, 2, 1}));
}

TEST(integer_natural_karatsuba_against_schoolbook)
{
  algebraical::splitmix64 g {12};
  // Balanced and unbalanced shapes on either side of the thresholds, the last piece of an unbalanced product shorter
  // than the divisor.
  const std::size_t shapes[][2] {{31, 31}, {32, 32}, {33, 32}, {63, 32}, {64, 32}, {65, 33}, {100, 40},
    {130, 64}, {200, 199}, {257, 100}, {96, 96}, {300, 33}};
  for (const auto& shape : shapes) {
    const limb_vector a {random_limbs(g, shape[0])};
    const limb_vector b {random_limbs(g, shape[1])};
    EXPECT(product(a, b) == reference_product(a, b));
  }
  // All-ones operands carry through every sum of halves.
  const limb_vector ones(150, limb_max);
  EXPECT(product(ones, ones) == reference_product(ones, ones));
}

TEST(integer_natural_toom3_against_schoolbook)
{
  algebraical::splitmix64 g {16};
  // Balanced and nearly balanced shapes past toom3_threshold, a short top third among them, and shapes that fall
  // back to Karatsuba (the shorter factor not reaching two thirds).
  const std::size_t shapes[][2] {{128, 128}, {129, 128}, {130, 129}, {200, 140}, {300, 201}, {300, 200},
    {385, 300}, {500, 499}, {700, 470}};
  for (const auto& shape : shapes) {
    const limb_vector a {random_limbs(g, shape[0])};
    const limb_vector b {random_limbs(g, shape[1])};
    EXPECT(product(a, b) == reference_product(a, b));
  }
  // The value at −1 of either sign for either factor, and all ones carrying through every evaluation.
  for (int k {0}; k < 40; ++k) {
    const std::size_t n {128 + static_cast<std::size_t>(g.below(200))};
    limb_vector       a {random_limbs(g, n)};
    limb_vector       b {random_limbs(g, n - static_cast<std::size_t>(g.below(n / 4)))};
    if (k % 2 == 0) {
      // A large middle third makes a0 − a1 + a2 negative.
      for (std::size_t i {(n + 2) / 3}; i < 2 * ((n + 2) / 3); ++i) {
        a[i] = limb_max;
      }
    }
    EXPECT(product(a, b) == reference_product(a, b));
  }
  const limb_vector ones(400, limb_max);
  EXPECT(product(ones, ones) == reference_product(ones, ones));
  for (const std::size_t n : {std::size_t {160}, std::size_t {161}, std::size_t {162}, std::size_t {400}}) {
    const limb_vector a {random_limbs(g, n)};
    limb_vector       s(2 * n, 0);
    natural::sqr(s, a);
    EXPECT(s == reference_product(a, a));
  }
  limb_vector s(800, 0);
  natural::sqr(s, ones);
  EXPECT(s == reference_product(ones, ones));
}

TEST(integer_natural_toom4_against_schoolbook)
{
  algebraical::splitmix64 g {17};
  // Toom-4 called directly with small quarters, so that every shape is quick: a short top quarter, a shorter
  // factor just past three quarters, the values at −1 and −2 of either sign (random halves, and all ones), squares.
  for (int round {0}; round < 300; ++round) {
    const std::size_t na {13 + static_cast<std::size_t>(g.below(round < 200 ? 50 : 300))};
    const std::size_t k  {(na + 3) / 4};
    if (na <= 3 * k) {
      continue;
    }
    const std::size_t nb {(3 * k) + 1 + static_cast<std::size_t>(g.below(na - (3 * k)))};
    limb_vector       a  {random_limbs(g, na)};
    limb_vector       b  {random_limbs(g, nb)};
    if (round % 7 == 0) {
      a = limb_vector(na, limb_max);
      b = limb_vector(nb, limb_max);
    }
    limb_vector r(na + nb, 0);
    natural::detail::mul_toom4(r, a, b, k, false);
    EXPECT(r == reference_product(a, b));
    limb_vector s(2 * na, 0);
    natural::detail::mul_toom4(s, a, a, k, true);
    EXPECT(s == reference_product(a, a));
  }
  // Through mul and sqr on either side of the thresholds, and a shape that splits in three but not in four.
  const std::size_t shapes[][2] {{natural::toom4_threshold, natural::toom4_threshold},
    {natural::toom4_threshold + 5, natural::toom4_threshold}, {700, 470}, {1000, 760}};
  for (const auto& shape : shapes) {
    const limb_vector a {random_limbs(g, shape[0])};
    const limb_vector b {random_limbs(g, shape[1])};
    EXPECT(product(a, b) == reference_product(a, b));
  }
  for (const std::size_t n : {natural::toom4_square_threshold - 1, natural::toom4_square_threshold + 3}) {
    const limb_vector a {random_limbs(g, n)};
    limb_vector       s(2 * n, 0);
    natural::sqr(s, a);
    EXPECT(s == reference_product(a, a));
  }
}

TEST(integer_natural_exact_division)
{
  // Hensel's exact division against the quotient's product, on multiples of small odd divisors and of large ones.
  algebraical::splitmix64 g {19};
  for (int round {0}; round < 200; ++round) {
    const limb        d {round % 3 == 0 ? (g.next() | 1U) : limb {3 + (2 * g.below(20))}};
    const limb_vector q {random_limbs(g, 1 + static_cast<std::size_t>(g.below(12)))};
    limb_vector       a(q.size() + 1, 0);
    a[q.size()] = natural::mul_1(natural::limbs {a}.first(q.size()), q, d);
    limb_vector quotient(a.size(), limb_max);
    natural::detail::divexact_1(quotient, a, d);
    EXPECT(std::equal(q.begin(), q.end(), quotient.begin()));
    EXPECT_EQ(quotient[q.size()], limb {0});
    // In place.
    natural::detail::divexact_1(a, a, d);
    EXPECT(a == quotient);
  }
}

TEST(integer_natural_squares)
{
  algebraical::splitmix64 g {13};
  for (const std::size_t n : {std::size_t {1}, std::size_t {2}, std::size_t {4}, std::size_t {5}, std::size_t {47},
                              std::size_t {48},
                              std::size_t {49}, std::size_t {97}, std::size_t {150}}) {
    const limb_vector a {random_limbs(g, n)};
    limb_vector       s(2 * n, 0);
    natural::sqr(s, a);
    EXPECT(s == reference_product(a, a));
  }
  const limb_vector ones(100, limb_max);
  limb_vector       s(200, 0);
  natural::sqr(s, ones);
  EXPECT(s == reference_product(ones, ones));
}

TEST(integer_natural_division_by_a_limb)
{
  algebraical::splitmix64 g {14};
  limb_vector             none;
  EXPECT_EQ(natural::divrem_1(none, none, 7), 0U);
  EXPECT_EQ(natural::mod_1(none, 7), 0U);
  for (int k {0}; k < 300; ++k) {
    const limb_vector a {random_limbs(g, 1 + static_cast<std::size_t>(g.below(12)))};
    const limb        d {k % 3 == 0 ? (top_bit | g.next()) : (1 + (g.next() >> g.below(64)))};
    EXPECT(division_certified(a, limb_vector {d}));
  }
  EXPECT(division_certified(limb_vector {5}, limb_vector {1}));
  EXPECT(division_certified(limb_vector {limb_max, limb_max}, limb_vector {limb_max}));
}

TEST(integer_natural_division_by_a_span)
{
  algebraical::splitmix64 g {15};
  for (int k {0}; k < 400; ++k) {
    const std::size_t nb {2 + static_cast<std::size_t>(g.below(10))};
    const std::size_t na {nb + static_cast<std::size_t>(g.below(12))};
    limb_vector       b  {random_limbs(g, nb)};
    if (b.back() == 0) {
      b.back() = 1 + g.below(1000);
    }
    if (k % 4 == 0) {
      b.back() |= top_bit;
    }
    EXPECT(division_certified(random_limbs(g, na), b));
  }
  // b = (2^63, 0, 2^64 - 1): the 3-by-2 estimate exceeds the quotient limb by one, for a = (2^64 - 1) · b - 1 and
  // for a = 2^64 · b - 1, whose top equals the divisor's (the estimate is then the largest limb).
  const limb_vector b           {limb_max, 0, top_bit};
  const limb_vector b_times_max {1, limb_max - 1, top_bit, top_bit - 1};
  limb_vector       a           {b_times_max};
  (void)natural::sub_1(a, a, 1);
  EXPECT(division_certified(a, b));
  EXPECT(division_certified(limb_vector {limb_max, limb_max - 1, 0, top_bit}, b));
  // A dividend shorter than twice the divisor and one equal to it.
  EXPECT(division_certified(b, b));
  EXPECT(division_certified(limb_vector {0, 0, 1}, limb_vector {limb_max, 1}));
}

// Division by halves: divisors and quotients past dc_division_threshold, normalised or not, quotients of every
// length modulo the divisor's (the first block shorter or full), and dividends whose top limbs repeat the
// divisor's, which drive the estimates to their largest value and through every correction.
TEST(integer_natural_division_by_halves)
{
  algebraical::splitmix64 g {17};
  for (int k {0}; k < 120; ++k) {
    const std::size_t nb {32 + static_cast<std::size_t>(g.below(150))};
    const std::size_t na {nb + 32 + static_cast<std::size_t>(g.below(3 * nb))};
    limb_vector       b  {random_limbs(g, nb)};
    if (b.back() == 0) {
      b.back() = 1 + g.below(1000);
    }
    if (k % 3 == 0) {
      b.back() |= top_bit;
    }
    limb_vector a {random_limbs(g, na)};
    if (k % 2 == 0) {
      for (std::size_t i {0}; i < nb; ++i) {
        a[na - nb + i] = b[i];
      }
      for (std::size_t i {0}; i < na - nb; ++i) {
        a[i] = k % 4 == 0 ? limb_max : a[i];
      }
    }
    EXPECT(division_certified(a, b));
  }
  // A long divisor with a short quotient (Knuth's algorithm D), and a quotient whose length is a multiple of the
  // divisor's, and all ones by all ones but the top.
  EXPECT(division_certified(random_limbs(g, 120), random_limbs(g, 100)));
  const limb_vector b(64, limb_max);
  EXPECT(division_certified(limb_vector(191, limb_max), b));
  limb_vector c(80, limb_max);
  c.back() = top_bit;
  EXPECT(division_certified(limb_vector(400, limb_max), c));
  // b · B^k − 1 by b: every block's remainder is b − 1, so the top halves of the running remainders repeat the
  // divisor's, and each estimate reaches its largest value before its correction.
  for (int k {0}; k < 24; ++k) {
    const std::size_t nb      {32 + static_cast<std::size_t>(g.below(120))};
    limb_vector       divisor {random_limbs(g, nb)};
    divisor[0]     |= 1U;
    divisor.back() |= k % 2 == 0 ? top_bit : limb {1} << g.below(63);
    limb_vector dividend(nb + 32 + static_cast<std::size_t>(g.below(2 * nb)), 0);
    for (std::size_t i {0}; i < nb; ++i) {
      dividend[dividend.size() - nb + i] = divisor[i];
    }
    (void)natural::sub_1(dividend, dividend, 1);
    EXPECT(division_certified(dividend, divisor));
  }
}

TEST(integer_natural_compile_time)
{
  EXPECT(compile_time_product());
  EXPECT(compile_time_division());
}
