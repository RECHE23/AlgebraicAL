// The multiplicative group modulo n: orders, primitive roots and discrete logarithms against brute force below 40
// (every value and base, coprime to n or not); logarithms on large primes by baby steps and giant steps and by
// Pollard's rho, on prime powers, twice prime powers, powers of two and products of primes; the rho's own ways out.
#include <cstdint>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>

#include <algebraical/integer/functions.hpp>
#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::pow_mod;
  namespace nt = algebraical::ntheory;

  // The least prime k · q + 1, k ≥ from, k even.
  integer prime_above_multiple(const integer& q,
                               integer        k = integer {2})
  {
    while (!nt::is_prime((k * q) + 1)) {
      k += 2;
    }
    return (k * q) + 1;
  }

  // An element of order q modulo the prime p, q | p − 1.
  integer element_of_order(const integer& q,
                           const integer& p)
  {
    return pow_mod(*nt::primitive_root(p), (p - 1) / q, p);
  }

  // x with x ≡ a (mod m) and x ≡ b (mod n), m and n coprime.
  integer joined(const integer& a,
                 const integer& m,
                 const integer& b,
                 const integer& n)
  {
    const std::vector<nt::congruence> system {{a, m}, {b, n}};
    return nt::crt(system).value().residue;
  }
} // namespace

TEST(ntheory_multiplicative_brute_force)
{
  for (std::int64_t n {1}; n < 40; ++n) {
    std::int64_t phi {0};
    for (std::int64_t a {1}; a <= n; ++a) {
      phi += static_cast<std::int64_t>(std::gcd(a, n) == 1);
    }
    std::optional<std::int64_t> least_root;
    for (std::int64_t a {0}; a < n; ++a) {
      if (std::gcd(a, n) == 1) {
        std::int64_t order {1};
        for (std::int64_t x {a % n}; x != 1 % n; x = (x * a) % n) {
          ++order;
        }
        EXPECT_EQ(nt::multiplicative_order(integer {a}, integer {n}), integer {order});
        EXPECT_EQ(nt::multiplicative_order(integer {a - n}, integer {n}), integer {order});
        EXPECT_EQ(nt::is_primitive_root(integer {a}, integer {n}), order == phi);
        if (order == phi && !least_root) {
          least_root = a;
        }
      }
      else {
        EXPECT(!nt::is_primitive_root(integer {a}, integer {n}));
        EXPECT_THROWS((void)nt::multiplicative_order(integer {a}, integer {n}), std::domain_error);
      }
      for (std::int64_t b {0}; b < n; ++b) {
        std::optional<std::int64_t> least;
        std::int64_t                power {1 % n};
        for (std::int64_t x {0}; x < (2 * n) + 8 && !least; ++x) {
          if (power == a) {
            least = x;
          }
          power = (power * b) % n;
        }
        const std::optional<integer> log {nt::discrete_log(integer {a}, integer {b}, integer {n})};
        EXPECT_EQ(log.has_value(), least.has_value());
        if (log && least) {
          EXPECT(*log == *least);
        }
      }
    }
    const std::optional<integer> root {nt::primitive_root(integer {n})};
    if (n == 1) {
      EXPECT(root == integer {0});
    }
    else {
      EXPECT_EQ(root.has_value(), least_root.has_value());
      if (root && least_root) {
        EXPECT(*root == *least_root);
      }
    }
  }
  // Negative values and bases reduce first.
  EXPECT(nt::discrete_log(integer {-1}, integer {-2}, integer {7}) == integer {3});
}

TEST(ntheory_multiplicative_large)
{
  // Safe primes 2q + 1: q below 2^32 on baby steps and giant steps, above it on the rho.
  for (const unsigned bits : {20U, 34U}) {
    integer q {nt::next_prime(integer {1} << bits)};
    while (!nt::is_prime((2 * q) + 1)) {
      q = nt::next_prime(q);
    }
    const integer p {(2 * q) + 1};
    const integer g {*nt::primitive_root(p)};
    EXPECT(nt::is_primitive_root(g, p));
    EXPECT_EQ(nt::multiplicative_order(g * g, p), q);
    const integer x {(integer {987654321} << 3U) % (p - 1)};
    EXPECT(nt::discrete_log(pow_mod(g, x, p), g, p) == x);
    // In the subgroup of the squares: the logarithm modulo q.
    EXPECT(nt::discrete_log(pow_mod(g, x << 1U, p), g * g, p) == x % q);
    // A non-square is no power of a square.
    EXPECT(!nt::discrete_log(g, g * g, p));
  }
  // The rho on a smaller prime, the limit lowered.
  const integer q {10007};
  const integer p {prime_above_multiple(q)};
  const integer g {*nt::primitive_root(p)};
  const integer x {((p - 1) / 2) - 5};
  EXPECT(nt::detail::discrete_log(pow_mod(g, x, p), g, p, 1000) == x);

  // p^3 and 2 p^3, p = 1009: cyclic; 2^20 and 3 · 2^20: not.
  const integer cube {pow(integer {1009}, 3)};
  for (const integer& n : {cube, cube * 2}) {
    const std::optional<integer> root {nt::primitive_root(n)};
    EXPECT(root.has_value() && nt::is_primitive_root(*root, n));
    EXPECT_EQ(nt::multiplicative_order(*root, n), nt::totient(n));
    const integer y {nt::totient(n) - 12345};
    EXPECT(nt::discrete_log(pow_mod(*root, y, n), *root, n) == y);
  }
  const integer two_20 {integer {1} << 20U};
  for (const integer& n : {two_20, two_20 * 3, integer {1009} *integer {1013}}) {
    EXPECT(!nt::primitive_root(n));
    EXPECT(nt::discrete_log(pow_mod(integer {5}, integer {77777}, n), integer {5}, n) == integer {77777} %
           nt::multiplicative_order(integer {5}, n));
  }
  // Modulo 16, 3 generates {1, 3, 9, 11}: 5 and 7 are not in it.
  EXPECT(!nt::discrete_log(integer {5}, integer {3}, integer {16}));
  EXPECT(!nt::discrete_log(integer {7}, integer {3}, integer {16}));
  // Modulo 15, 2^x ≡ 14 asks x odd (modulo 3) and x ≡ 2 (mod 4): the orders contradict each other.
  EXPECT(!nt::discrete_log(integer {14}, integer {2}, integer {15}));
  // A base sharing a factor with a large modulus: 6^x modulo 2^70 · 3^5 · 1009.
  const integer n {(integer {1} << 70U) * integer {243} *integer {1009}};
  // 6 has order 252 modulo 1009: 6^500 = 6^248, past the 88 powers tried one by one.
  EXPECT(nt::discrete_log(pow_mod(integer {6}, integer {500}, n), integer {6}, n) == integer {248});
  EXPECT(nt::discrete_log(pow_mod(integer {6}, integer {3}, n), integer {6}, n) == integer {3});
  EXPECT(!nt::discrete_log(integer {5}, integer {6}, n));
}

TEST(ntheory_multiplicative_rho)
{
  const integer q {1009};
  const integer p {prime_above_multiple(q)};
  // g ≡ an element of order q modulo p and 1 modulo r, h the other way round: the group of order q² modulo p r is
  // not cyclic, every collision has v = v', and the walk gives up.
  const integer other {prime_above_multiple(q, ((p - 1) / q) + 2)};
  const integer n     {p * other};
  const integer g     {joined(element_of_order(q, p), p, integer {1}, other)};
  const integer h     {joined(integer {1}, p, element_of_order(q, other), other)};
  EXPECT(!nt::detail::rho_log(g, h, q, n, nullptr));
  // h = −g, of order 2q: never a power of g.
  const integer gp {element_of_order(q, p)};
  EXPECT(!nt::detail::rho_log(gp, p - gp, q, p, nullptr));
  // And found.
  EXPECT(nt::detail::rho_log(gp, pow_mod(gp, integer {777}, p), q, p, nullptr) == integer {777});
}

TEST(ntheory_multiplicative_domain)
{
  for (const integer& n : {integer {0}, integer {-5}}) {
    EXPECT_THROWS((void)nt::multiplicative_order(integer {1}, n), std::domain_error);
    EXPECT_THROWS((void)nt::is_primitive_root(integer {1}, n), std::domain_error);
    EXPECT_THROWS((void)nt::primitive_root(n), std::domain_error);
    EXPECT_THROWS((void)nt::discrete_log(integer {1}, integer {2}, n), std::domain_error);
  }
}
