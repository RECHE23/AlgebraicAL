// The functions of integers: powers, GCD by Lehmer's algorithm (Fibonacci numbers, Euclid's worst case), Bézout's
// coefficients by their identity, LCM, modular inverses and powers, square and k-th roots by their bounds, factorials
// and binomials. Reference values come from CPython.
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/functions.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  using algebraical::limb_max;

  // F(n), F(0) = 0.
  constexpr integer fibonacci(std::size_t n)
  {
    integer a {0};
    integer b {1};
    for (std::size_t k {0}; k < n; ++k) {
      integer next {a + b};
      a = std::move(b);
      b = std::move(next);
    }
    return a;
  }

  integer random_integer(algebraical::splitmix64& g,
                         std::size_t              limbs)
  {
    std::vector<limb> magnitude(static_cast<std::size_t>(g.below(limbs + 1)));
    for (limb& x : magnitude) {
      x = g.below(5) == 0 ? limb_max : g.next();
    }
    return integer::from_limbs(magnitude, g.below(2) == 0);
  }

  // The identity and the bounds gcdext promises.
  bool bezout_holds(const integer& a,
                    const integer& b)
  {
    const algebraical::bezout e {algebraical::gcdext(a, b)};
    if (e.gcd != algebraical::gcd(a, b) || e.s * a + e.t * b != e.gcd) {
      return false;
    }
    if (a.is_zero() || b.is_zero()) {
      return true;
    }
    return algebraical::abs(e.s) <= algebraical::abs(b) / e.gcd && algebraical::abs(e.t) <= algebraical::abs(a) / e.gcd;
  }

  static_assert(algebraical::gcd(fibonacci(300), fibonacci(200)) == fibonacci(100));
} // namespace

TEST(integer_functions_pow)
{
  EXPECT_EQ(algebraical::pow(integer {0}, 0), 1);
  EXPECT_EQ(algebraical::pow(integer {0}, 5), 0);
  EXPECT_EQ(algebraical::pow(integer {1}, limb_max), 1);
  EXPECT_EQ(algebraical::pow(integer {-1}, limb_max), -1);
  EXPECT_EQ(algebraical::pow(integer {-1}, 1U << 20U), 1);
  EXPECT_EQ(algebraical::pow(integer {2}, 200), integer {1} << 200);
  EXPECT_EQ(algebraical::pow(integer {-3}, 3), -27);
  EXPECT_EQ(algebraical::pow(integer {"1000000000000000000000"}, 3).to_string(), "1" + std::string(63, '0'));
  EXPECT_THROWS((void)algebraical::pow(integer {1} << 1000, std::uint64_t {1} << 62U), std::length_error);
}

TEST(integer_functions_gcd)
{
  EXPECT_EQ(algebraical::gcd(0, 0), 0);
  EXPECT_EQ(algebraical::gcd(0, -5), 5);
  EXPECT_EQ(algebraical::gcd(-12, 18), 6);
  EXPECT_EQ(algebraical::gcd(fibonacci(1000), fibonacci(999)), 1);
  EXPECT_EQ(algebraical::gcd(fibonacci(1200), fibonacci(900)), fibonacci(300));
  EXPECT_EQ(algebraical::gcd(-fibonacci(500), fibonacci(400)), fibonacci(100));
  // A large operand and a one-limb one.
  EXPECT_EQ(algebraical::gcd(algebraical::factorial(100), integer {limb_max - 58}), 1);
  EXPECT_EQ(algebraical::gcd(algebraical::factorial(100), integer {1} << 40), integer {1} << 40);
  // Past half the limbs a vector holds, refused before the loop (which would wrap at the largest n).
  EXPECT_THROWS((void)algebraical::factorial(std::numeric_limits<std::uint64_t>::max()), std::length_error);
  EXPECT_EQ(algebraical::factorial(16), integer {20922789888000});
  algebraical::splitmix64 g {31};
  for (int k {0}; k < 200; ++k) {
    const integer c {random_integer(g, 3)};
    const integer a {random_integer(g, 6) * c};
    const integer b {random_integer(g, 6) * c};
    const integer d {algebraical::gcd(a, b)};
    EXPECT(!d.is_negative());
    if (!d.is_zero()) {
      EXPECT_EQ(a % d, 0);
      EXPECT_EQ(b % d, 0);
      EXPECT_EQ(algebraical::gcd(a / d, b / d), 1);
      EXPECT_EQ(d % algebraical::abs(c), 0);
    }
  }
}

// Lehmer's kernels: the 128-bit forms against the portable ones, on random magnitudes and multipliers below 2^62
// (the differences taken in the order that keeps them nonnegative), and a run of certain steps on leading bits.
TEST(integer_functions_lehmer_kernels)
{
  namespace detail = algebraical::detail;
  algebraical::splitmix64 g {62};
  for (int round {0}; round < 200; ++round) {
    const std::size_t n {1 + static_cast<std::size_t>(g.below(12))};
    std::vector<limb> x(n);
    std::vector<limb> y(n);
    for (limb& w : x) {
      w = g.next();
    }
    for (limb& w : y) {
      w = g.next();
    }
    // x's top bit set, then x and y one limb shorter than the outputs, so that the sums and differences fit.
    x.back() |= limb {1} << 63U;
    x.push_back(0);
    y.push_back(0);
    const limb        a {g.next() >> 2U};
    const limb        b {g.next() >> 2U};
    const limb        c {g.next() >> 2U};
    const limb        d {g.next() >> 2U};
    std::vector<limb> fast_1;
    std::vector<limb> fast_2;
    std::vector<limb> slow_1;
    std::vector<limb> slow_2;
    detail::combine_sums(fast_1, fast_2, x, y, a, b, c, d);
    detail::combine_sums_portable(slow_1, slow_2, x, y, a, b, c, d);
    EXPECT(fast_1 == slow_1);
    EXPECT(fast_2 == slow_2);
    EXPECT(integer::from_limbs(fast_1) == (integer::from_limbs(x) * a) + (integer::from_limbs(y) * b));
    // Differences: big >= 2^(64n − 1) exceeds q · small, small having 70 bits fewer than y.
    const integer     big   {integer::from_limbs(x)};
    const integer     small {integer::from_limbs(y) >> 70};
    const limb        p     {1 + (g.next() >> 3U)};
    const limb        q     {g.next() >> 3U};
    std::vector<limb> big_limbs(x);
    std::vector<limb> small_limbs(small.limbs().begin(), small.limbs().end());
    small_limbs.resize(big_limbs.size());
    // r2 = p·small − 0·big >= 0.
    detail::combine_differences(fast_1, fast_2, big_limbs, small_limbs, p, q, p, 0);
    detail::combine_differences_portable(slow_1, slow_2, big_limbs, small_limbs, p, q, p, 0);
    EXPECT(fast_1 == slow_1);
    EXPECT(fast_2 == slow_2);
    EXPECT(integer::from_limbs(fast_1) == (big * p) - (small * q));
    EXPECT(integer::from_limbs(fast_2) == small * p);
  }
  // Steps on leading bits: the matrix maps the true pair to a later pair of its remainder sequence.
  for (int round {0}; round < 200; ++round) {
    limb                        u {(g.next() >> 2U) | (limb {1} << 61U)};
    limb                        v {g.next() >> (2U + g.below(40))};
    const detail::lehmer_matrix m {detail::lehmer_steps(u, v)};
    EXPECT_EQ((m.a * m.d) - (m.b * m.c), (m.b > 0) ? -1 : 1);
    const integer next_u          {(integer {u} *m.a) + (integer {v} *m.b)};
    const integer next_v          {(integer {u} *m.c) + (integer {v} *m.d)};
    EXPECT(next_u.sign() >= 0);
    EXPECT(next_v.sign() >= 0);
    EXPECT(next_v <= next_u);
    EXPECT(algebraical::gcd(next_u, next_v) == algebraical::gcd(integer {u}, integer {v}));
  }
  EXPECT_EQ(detail::small_quotient(7, 2), limb {3});
  EXPECT_EQ(detail::small_quotient(100, 7), limb {14});
}

TEST(integer_functions_gcdext)
{
  const algebraical::bezout zero  {algebraical::gcdext(0, 0)};
  EXPECT(zero.gcd == 0 && zero.s == 0 && zero.t == 0);
  const algebraical::bezout left  {algebraical::gcdext(0, -7)};
  EXPECT(left.gcd == 7 && left.s == 0 && left.t == -1);
  const algebraical::bezout right {algebraical::gcdext(-9, 0)};
  EXPECT(right.gcd == 9 && right.s == -1 && right.t == 0);
  EXPECT(bezout_holds(240, 46));
  EXPECT(bezout_holds(-240, 46));
  EXPECT(bezout_holds(240, -46));
  EXPECT(bezout_holds(fibonacci(800), fibonacci(799)));
  EXPECT(bezout_holds(fibonacci(799), fibonacci(800)));
  EXPECT(bezout_holds(algebraical::factorial(80), algebraical::factorial(60) + 1));
  algebraical::splitmix64 g {32};
  for (int k {0}; k < 200; ++k) {
    EXPECT(bezout_holds(random_integer(g, 7), random_integer(g, 7)));
  }
}

TEST(integer_functions_lcm_and_inverse)
{
  EXPECT_EQ(algebraical::lcm(0, 5), 0);
  EXPECT_EQ(algebraical::lcm(5, 0), 0);
  EXPECT_EQ(algebraical::lcm(-4, 6), 12);
  EXPECT_EQ(algebraical::lcm(fibonacci(60), fibonacci(45)), fibonacci(60) * fibonacci(45) / fibonacci(15));
  EXPECT(algebraical::mod_inverse(3, 7) == std::optional<integer> {5});
  EXPECT(algebraical::mod_inverse(-3, 7) == std::optional<integer> {2});
  EXPECT(!algebraical::mod_inverse(6, 9).has_value());
  EXPECT(algebraical::mod_inverse(5, 1) == std::optional<integer> {0});
  EXPECT_THROWS((void)algebraical::mod_inverse(3, 0), std::domain_error);
  EXPECT_THROWS((void)algebraical::mod_inverse(3, -7), std::domain_error);
  const integer p       {(integer {1} << 127) - 1};
  const integer a       {algebraical::factorial(30)};
  const auto    inverse {algebraical::mod_inverse(a, p)};
  EXPECT(inverse.has_value() && (*inverse * a) % p == 1);
}

TEST(integer_functions_pow_mod)
{
  const integer p {(integer {1} << 127) - 1};
  EXPECT_EQ(algebraical::pow_mod(3, p - 1, p), 1);
  EXPECT_EQ(algebraical::pow_mod(5, 0, 7), 1);
  EXPECT_EQ(algebraical::pow_mod(5, 3, 1), 0);
  EXPECT_EQ(algebraical::pow_mod(-2, 3, 7), 6);
  EXPECT_EQ(algebraical::pow_mod(3, -1, 7), 5);
  EXPECT_EQ(algebraical::pow_mod(3, -2, 7), 4);
  EXPECT_EQ(algebraical::pow_mod(integer {"123456789012345678901234567890123456789"},
                                 integer {"123456789012345678901234567890123456789"},
                                 integer {"987654321098765432109876543210"})
            .to_string(),
            "565138705926532704600806991729");
  EXPECT_THROWS((void)algebraical::pow_mod(2, 3, 0), std::domain_error);
  EXPECT_THROWS((void)algebraical::pow_mod(3, -1, 9), std::domain_error);
}

TEST(integer_functions_roots)
{
  EXPECT_THROWS((void)algebraical::isqrt(-1), std::domain_error);
  EXPECT_EQ(algebraical::isqrt(0), 0);
  EXPECT_EQ(algebraical::isqrt(1), 1);
  EXPECT_EQ(algebraical::isqrt(15), 3);
  EXPECT_EQ(algebraical::isqrt(16), 4);
  EXPECT_EQ(algebraical::isqrt(integer {limb_max}), 0xFFFF'FFFFU);
  EXPECT_EQ(algebraical::isqrt(integer {1} << 64), integer {1} << 32);
  EXPECT_EQ(algebraical::isqrt(integer {1} << 65), integer {"6074000999"});
  const integer big {algebraical::factorial(200)};
  const auto [root, remainder] {algebraical::isqrt_rem(big)};
  EXPECT(root * root <= big && (root + 1) * (root + 1) > big);
  EXPECT_EQ(root * root + remainder, big);
  EXPECT(!algebraical::is_perfect_square(-4));
  EXPECT(algebraical::is_perfect_square(0));
  EXPECT(algebraical::is_perfect_square(big * big));
  EXPECT(!algebraical::is_perfect_square(big * big + 1));
  EXPECT(!algebraical::is_perfect_square(17));
  EXPECT(algebraical::is_perfect_square(36) && !algebraical::is_perfect_square(20));  // both 4 modulo 16
  EXPECT(!algebraical::is_perfect_square(big * big + 16));
  EXPECT(!algebraical::is_perfect_square(7));
  // The residues 4 and 9 modulo 16 pass the filter, as squares and as non-squares.
  EXPECT(algebraical::is_perfect_square(4) && algebraical::is_perfect_square(25));
  EXPECT(!algebraical::is_perfect_square(20) && !algebraical::is_perfect_square(41));

  EXPECT_THROWS((void)algebraical::iroot(8, 0), std::domain_error);
  EXPECT_THROWS((void)algebraical::iroot(-8, 2), std::domain_error);
  EXPECT_EQ(algebraical::iroot(-27, 3), -3);
  EXPECT_EQ(algebraical::iroot(-26, 3), -2);
  EXPECT_EQ(algebraical::iroot(12345, 1), 12345);
  EXPECT_EQ(algebraical::iroot(1, 5), 1);
  EXPECT_EQ(algebraical::iroot(0, 5), 0);
  EXPECT_EQ(algebraical::iroot(1000, 10), 1);
  EXPECT_EQ(algebraical::iroot(1000, 3), 10);
  EXPECT_EQ(algebraical::iroot(999, 3), 9);
  const integer cube {algebraical::pow(integer {"98765432109876543210"}, 3)};
  EXPECT_EQ(algebraical::iroot(cube, 3), integer {"98765432109876543210"});
  EXPECT_EQ(algebraical::iroot(cube - 1, 3), integer {"98765432109876543209"});
  algebraical::splitmix64 g {33};
  for (int k {0}; k < 200; ++k) {
    const integer       n {algebraical::abs(random_integer(g, 6))};
    const std::uint64_t d {2 + g.below(9)};
    const integer       r {algebraical::iroot(n, d)};
    EXPECT(algebraical::pow(r, d) <= n && algebraical::pow(r + 1, d) > n);
    const integer s       {algebraical::isqrt(n)};
    EXPECT(s * s <= n && (s + 1) * (s + 1) > n);
  }
}

TEST(integer_functions_roots_large)
{
  // Zimmermann's recursive square root from 2048 bits, against Newton's iteration: sizes of every residue modulo 4
  // (normalised by 4^c or not), random values, squares and their neighbours (a negative remainder corrected).
  EXPECT_THROWS((void)algebraical::isqrt_rem(-1), std::domain_error);
  algebraical::splitmix64 g {57};
  for (int k {0}; k < 60; ++k) {
    integer n {algebraical::abs(random_integer(g, 200)) + (integer {1} << static_cast<std::size_t>(2048 + g.below(10000)))};
    if (k % 3 != 0) {
      const integer r {n >> (n.bit_length() / 2)};
      n = (r * r) + integer {(k % 3 == 1) ? -1 : 0};
    }
    const auto [root, remainder] {algebraical::isqrt_rem(n)};
    EXPECT(root * root + remainder == n && !remainder.is_negative() && remainder <= root * 2);
    EXPECT(root == algebraical::detail::newton_isqrt(n) && algebraical::isqrt(n) == root);
  }
}

TEST(integer_functions_factorial_and_binomial)
{
  EXPECT_EQ(algebraical::factorial(0), 1);
  EXPECT_EQ(algebraical::factorial(1), 1);
  EXPECT_EQ(algebraical::factorial(20), integer {2432902008176640000ULL});
  EXPECT_EQ(algebraical::factorial(100).to_string(),
            "93326215443944152681699238856266700490715968264381621468592963895217599993229915608941463976156518286253697"
            "920827223758251185210916864000000000000000000000000");
  EXPECT_EQ(algebraical::factorial(1000), algebraical::factorial(999) * 1000);
  EXPECT_EQ(algebraical::binomial(5, 7), 0);
  EXPECT_EQ(algebraical::binomial(5, 0), 1);
  EXPECT_EQ(algebraical::binomial(10, 3), 120);
  EXPECT_EQ(algebraical::binomial(10, 7), 120);
  EXPECT_EQ(algebraical::binomial(100, 50).to_string(), "100891344545564193334812497256");
  EXPECT_EQ(algebraical::binomial(300, 150), algebraical::factorial(300) / (algebraical::factorial(150) *
                                                                            algebraical::factorial(150)));
  // The largest n: the factors run up to 2^64 − 1 without wrapping. C(m, 2) = m (m − 1) / 2.
  constexpr std::uint64_t top {~std::uint64_t {0}};
  EXPECT_EQ(algebraical::binomial(top, 2), integer {top} *integer {top - 1} / 2);
  EXPECT_EQ(algebraical::binomial(top, top - 1), integer {top});
  EXPECT_EQ(algebraical::binomial(top, top), 1);
  // Pascal's rule on a coefficient of thousands of limbs, the products packed over many words.
  EXPECT_EQ(algebraical::binomial(20001, 7000), algebraical::binomial(20000, 6999) + algebraical::binomial(20000, 7000));
  static_assert(algebraical::binomial(30, 15) == 155117520);
}
