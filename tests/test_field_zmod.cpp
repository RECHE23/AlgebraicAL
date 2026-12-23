// The residues modulo n: the ring operators, division, inverses and powers against integer arithmetic below 40 (every
// pair of values); square roots against brute force below 300 (every value, every modulus, primes, prime powers of 2
// and of odd primes, products); roots and powers on large moduli; orders, primitive roots and logarithms through the
// residue; the errors: a modulus that is not positive, moduli that differ, a non-unit divided by; one-limb moduli,
// reduced by their reciprocal, against integer arithmetic.
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/integer/functions.hpp>
#include <algebraical/ntheory/ntheory.hpp>
#include <algebraical/rational/value.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::zmod;

  // Whether a is a square modulo n, by brute force.
  bool is_square(std::int64_t a,
                 std::int64_t n)
  {
    for (std::int64_t r {0}; r < n; ++r) {
      if ((r * r) % n == a) {
        return true;
      }
    }
    return false;
  }
} // namespace

TEST(field_zmod_construction)
{
  EXPECT_EQ(zmod {}.value(), 0);
  EXPECT_EQ(zmod {}.modulus(), 1);
  EXPECT_EQ(zmod(-1, 7).value(), 6);
  EXPECT_EQ(zmod(integer {-15}, integer {7}).value(), 6);
  EXPECT_EQ(zmod(23, 7).value(), 2);
  EXPECT_EQ(zmod(5, 1).value(), 0);
  EXPECT_EQ(zmod(rational(1, 3), 7).value(), 5);
  EXPECT_EQ(zmod(rational(-2, 5), 11).value(), 4);
  EXPECT_EQ(zmod(rational(6, 1), 4).value(), 2);
  EXPECT(zmod(0, 7).is_zero());
  EXPECT(!zmod(3, 7).is_zero());
  EXPECT(zmod(3, 7).is_unit());
  EXPECT(!zmod(6, 9).is_unit());
  EXPECT(zmod(0, 1).is_unit());
  EXPECT_EQ(zmod(3, 7).to_string(), std::string {"3 (mod 7)"});
  EXPECT_EQ(zmod(255, 256).to_string(16), std::string {"ff (mod 100)"});
  EXPECT_THROWS(zmod(1, 0), std::domain_error);
  EXPECT_THROWS(zmod(1, -5), std::domain_error);
  EXPECT_THROWS(zmod(rational(1, 3), 9), std::domain_error);
}

TEST(field_zmod_arithmetic)
{
  for (std::int64_t n {1}; n < 40; ++n) {
    for (std::int64_t a {0}; a < n; ++a) {
      const zmod x {a, n};
      EXPECT_EQ(+x, x);
      EXPECT_EQ((-x).value(), (n - a) % n);
      EXPECT_EQ(x, a + n);
      EXPECT(!(x == a + 1) || n == 1);
      for (std::int64_t b {0}; b < n; ++b) {
        const zmod y {b, n};
        EXPECT_EQ((x + y).value(), (a + b) % n);
        EXPECT_EQ((x - y).value(), (a - b + n) % n);
        EXPECT_EQ((x * y).value(), (a * b) % n);
        EXPECT_EQ((x + b).value(), (a + b) % n);
        EXPECT_EQ((x - b).value(), (a - b + n) % n);
        EXPECT_EQ((x * b).value(), (a * b) % n);
        EXPECT_EQ((integer {a} + y).value(), (a + b) % n);
        EXPECT_EQ((integer {a} - y).value(), (a - b + n) % n);
        EXPECT_EQ((integer {a} *y).value(), (a * b) % n);
        if (y.is_unit()) {
          EXPECT_EQ((x / y) * y, x);
          EXPECT_EQ((x / b) * y, x);
          EXPECT_EQ((integer {a} / y) * y, x);
          zmod z {x};
          z /= b;
          EXPECT_EQ(z * b, x);
        }
        else {
          EXPECT_THROWS(x / y, std::domain_error);
          EXPECT_THROWS(x / b, std::domain_error);
        }
      }
      if (x.is_unit()) {
        EXPECT_EQ(inverse(x) * x, 1);
        EXPECT_EQ(pow(x, -3) * pow(x, 3), 1);
      }
      else {
        EXPECT_THROWS(inverse(x), std::domain_error);
        if (x.value().is_zero()) {
          EXPECT_THROWS(inverse(x), algebraical::division_by_zero);
        }
        EXPECT_THROWS(pow(x, -1), std::domain_error);
      }
      std::int64_t power {1 % n};
      for (int e {0}; e < 8; ++e) {
        EXPECT_EQ(pow(x, e).value(), power);
        power = (power * a) % n;
      }
    }
  }
  zmod z {5, 13};
  z += integer {10};
  z -= integer {3};
  z *= integer {4};
  EXPECT_EQ(z, 9);
  EXPECT_THROWS(zmod(1, 7) + zmod(1, 11), std::domain_error);
  EXPECT_THROWS(zmod(1, 7) - zmod(1, 11), std::domain_error);
  EXPECT_THROWS(zmod(1, 7) * zmod(1, 11), std::domain_error);
  EXPECT_THROWS(zmod(1, 7) / zmod(1, 11), std::domain_error);
  EXPECT(zmod(1, 7) != zmod(1, 11));
}

TEST(field_zmod_sqrt_small)
{
  for (std::int64_t n {1}; n < 300; ++n) {
    const bool prime {algebraical::ntheory::is_prime(n)};
    for (std::int64_t a {0}; a < n; ++a) {
      const std::optional<zmod> root {sqrt(zmod {a, n})};
      EXPECT_EQ(root.has_value(), is_square(a, n));
      if (root.has_value()) {
        EXPECT_EQ(*root * *root, a);
        EXPECT(root->value() * 2 <= n);
        if (prime) {
          EXPECT_EQ(root->value(), *algebraical::ntheory::sqrt_mod(a, n));
        }
      }
    }
  }
}

TEST(field_zmod_sqrt_large)
{
  const integer p {algebraical::ntheory::next_prime(integer {1} << 100)};
  const integer q {algebraical::ntheory::next_prime(integer {1} << 70)};
  for (const integer& n : {p, p * p * p, q * p, (integer {1} << 90) * 3 * q * q, integer {1} << 130}) {
    for (std::int64_t r {2}; r < 40; r += 3) {
      const zmod                y    {(integer {r} << 64) + (integer {r} *r * r * 1000003), n};
      const zmod                x    {y * y};
      const std::optional<zmod> root {sqrt(x)};
      EXPECT(root.has_value());
      EXPECT_EQ(*root * *root, x);
    }
  }
  // 3 is no square modulo 2^130 (not 1 mod 8), nor modulo 7 · 729 (no square modulo 7), nor 3p modulo p² (an odd
  // power of p).
  EXPECT(!sqrt(zmod(3, integer {1} << 130)).has_value());
  EXPECT(!sqrt(zmod(3, 7 * 729)).has_value());
  EXPECT(!sqrt(zmod(integer {3} *p, p * p)).has_value());
}

TEST(field_zmod_group)
{
  const zmod g {3, 1000003};
  EXPECT_EQ(order(zmod(2, 1000003)), 1000002);
  EXPECT(is_primitive_root(zmod(2, 1000003)));
  EXPECT(!is_primitive_root(zmod(4, 1000003)));
  EXPECT(!is_primitive_root(zmod(6, 9)));
  EXPECT_EQ(*log(pow(g, 123456), g), 123456 % order(g));
  EXPECT(!log(zmod(3, 8), zmod(5, 8)).has_value());
  EXPECT_EQ(*log(zmod(1, 1), zmod(0, 1)), 0);
  EXPECT_THROWS(order(zmod(6, 9)), std::domain_error);
  EXPECT_THROWS(log(zmod(1, 7), zmod(1, 11)), std::domain_error);
}

TEST(field_zmod_word)
{
  // One-limb moduli, reduced by the reciprocal, against integer arithmetic: 1, small, a top bit clear and set (shift 0),
  // 2^64 − 59 (sums carry past 2^64); values near the modulus, negative, and of two limbs.
  const integer           limit {integer {1} << 64};
  algebraical::splitmix64 rng   {41};
  for (const integer& n : {integer {1}, integer {2}, integer {97}, (integer {1} << 32) + 15, (integer {1} << 61) - 1,
                           (integer {1} << 63) + 29, limit - 59, limit - 1}) {
    const auto reduce = [&](const integer& x) { return div_rem(x, n, algebraical::rounding::euclidean).remainder; };
    for (int round {0}; round < 200; ++round) {
      integer a {rng.next()};
      integer b {rng.next()};
      if (round % 4 == 0) {
        a = n - 1 - integer {rng.below(3)};
        b = n - 1;
      }
      if (round % 5 == 1) {
        a = -a;
      }
      if (round % 7 == 2) {
        b = (b << 70) + integer {rng.next()};
      }
      const zmod x {a, n};
      const zmod y {b, n};
      EXPECT_EQ(x.value(), reduce(a));
      EXPECT_EQ(y.value(), reduce(b));
      EXPECT_EQ((x + y).value(), reduce(a + b));
      EXPECT_EQ((x - y).value(), reduce(a - b));
      EXPECT_EQ((x * y).value(), reduce(a * b));
    }
    EXPECT_EQ(zmod(-n, n).value(), integer {});
  }
  // Moduli that differ: two one-limb ones, one-limb against two-limb.
  EXPECT_THROWS(static_cast<void>(zmod(1, 7) + zmod(1, 11)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(zmod(1, 7) * zmod(1, limit + 7)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(zmod(1, limit + 7) - zmod(1, 7)), std::domain_error);
  // Default residues, modulo 1, agree with explicit ones.
  EXPECT(zmod {} == zmod(0, 1) && (zmod {} *zmod {}).is_zero());
}

TEST(field_zmod_moved_from)
{
  // A residue moved from is zero modulo 1, a valid residue of its own ring, never one of a modulus 0.
  zmod       a {3, 7};
  const zmod b {std::move(a)};
  EXPECT(b == zmod(3, 7));
  EXPECT(a == zmod {} && a.modulus() == 1 && a.is_zero()); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  a += zmod {};                                            // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  EXPECT(a.is_zero());
  zmod c {5, 7};
  c = zmod {2, 11};
  EXPECT(c == zmod(2, 11));
  zmod  d     {4, 9};
  zmod& alias {d};
  d = std::move(alias); // a move into itself keeps the residue
  EXPECT(d == zmod(4, 9));
  zmod e {6, 13};
  zmod f {1, 2};
  f = std::move(e);
  EXPECT(f == zmod(6, 13) && e == zmod {}); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
}
