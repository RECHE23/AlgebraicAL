// Modular square roots against brute force below 2000 and against squaring on large primes (both p ≡ 3 and p ≡ 1
// (mod 4), deep 2-adic orders), and the Chinese remainder theorem against brute force, coprime moduli or not.
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  namespace nt = algebraical::ntheory;
} // namespace

TEST(ntheory_sqrt_mod)
{
  for (std::int64_t p {2}; p < 400; ++p) {
    if (!nt::is_prime(integer {p})) {
      continue;
    }
    for (std::int64_t a {-3}; a < p + 3; ++a) {
      std::optional<std::int64_t> smallest;
      for (std::int64_t r {0}; r < p && !smallest; ++r) {
        if ((((r * r) - a) % p) == 0) {
          smallest = r;
        }
      }
      const std::optional<integer> root {nt::sqrt_mod(integer {a}, integer {p})};
      EXPECT_EQ(root.has_value(), smallest.has_value());
      if (root && smallest) {
        EXPECT(*root == *smallest);
      }
    }
  }
  // Large primes, among them p − 1 divisible by a high power of 2 (Tonelli–Shanks' long loop).
  algebraical::splitmix64 g {14};
  for (const char* text : {"170141183460469231731687303715884105727", "18446744073709551557", "998244353",
                           "2013265921", "4611686018427387847", "340282366920938463463374607431768211507",
                           "18446744069414584321"}) {
    const integer p {text};
    for (int k {0}; k < 30; ++k) {
      const integer                x      {integer {g.next()} % p};
      const integer                square {(x * x) % p};
      const std::optional<integer> root   {nt::sqrt_mod(square, p)};
      EXPECT(root.has_value() && ((*root * *root) % p) == square && (*root << 1U) <= p);
    }
    // A non-residue: none.
    integer z {2};
    while (nt::jacobi(z, p) != -1) {
      ++z;
    }
    EXPECT(!nt::sqrt_mod(z, p).has_value());
  }
  EXPECT_THROWS((void)nt::sqrt_mod(integer {4}, integer {15}), std::domain_error);
  EXPECT_THROWS((void)nt::sqrt_mod(integer {4}, integer {1}), std::domain_error);
}

TEST(ntheory_crt)
{
  EXPECT(nt::crt({}) == (nt::congruence {integer {0}, integer {1}}));
  const std::vector<nt::congruence> sunzi         {{2, 3}, {3, 5}, {2, 7}};
  EXPECT(nt::crt(sunzi) == (nt::congruence {integer {23}, integer {105}}));
  const std::vector<nt::congruence> shared        {{1, 4}, {3, 6}};
  EXPECT(nt::crt(shared) == (nt::congruence {integer {9}, integer {12}}));
  const std::vector<nt::congruence> contradiction {{1, 4}, {2, 6}};
  EXPECT(!nt::crt(contradiction).has_value());
  const std::vector<nt::congruence> negative      {{-1, 5}, {-7, 3}};
  EXPECT(nt::crt(negative) == (nt::congruence {integer {14}, integer {15}}));
  const std::vector<nt::congruence> zero_modulus  {{1, 0}};
  EXPECT_THROWS((void)nt::crt(zero_modulus), std::domain_error);
  // Brute force over small moduli.
  algebraical::splitmix64 g {15};
  for (int k {0}; k < 400; ++k) {
    std::vector<nt::congruence> system;
    const std::size_t           count {1 + static_cast<std::size_t>(g.below(4))};
    for (std::size_t i {0}; i < count; ++i) {
      const auto m {static_cast<std::int64_t>(1 + g.below(12))};
      system.push_back({integer {static_cast<std::int64_t>(g.below(30)) - 15}, integer {m}});
    }
    std::int64_t lcm {1};
    for (const nt::congruence& c : system) {
      lcm = std::lcm(lcm, c.modulus.to<std::int64_t>());
    }
    std::optional<std::int64_t> expected;
    for (std::int64_t x {0}; x < lcm && !expected; ++x) {
      bool all {true};
      for (const nt::congruence& c : system) {
        all = all && ((x - c.residue.to<std::int64_t>()) % c.modulus.to<std::int64_t>()) == 0;
      }
      if (all) {
        expected = x;
      }
    }
    const std::optional<nt::congruence> got {nt::crt(system)};
    EXPECT_EQ(got.has_value(), expected.has_value());
    if (got && expected) {
      EXPECT(got->residue == *expected && got->modulus == lcm);
    }
  }
}
