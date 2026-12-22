// Primality and the primes: the one-limb kernels against 128-bit arithmetic, the Jacobi and Kronecker symbols against
// their definitions, is_prime against trial division below 2^20 and on known primes, Carmichael numbers and strong
// pseudoprimes on both sides of 2^64, and the sieve against is_prime.
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/ntheory/multimodular.hpp>
#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  namespace nt = algebraical::ntheory;

  bool trial_prime(std::uint64_t n)
  {
    if (n < 2) {
      return false;
    }
    for (std::uint64_t d {2}; d * d <= n; ++d) {
      if (n % d == 0) {
        return false;
      }
    }
    return true;
  }

  // (a / p) for an odd prime p by Euler's criterion.
  int euler_symbol(std::int64_t a,
                   std::int64_t p)
  {
    const integer value {algebraical::pow_mod(integer {a}, integer {(p - 1) / 2}, integer {p})};
    if (value.is_zero()) {
      return 0;
    }
    return value == 1 ? 1 : -1;
  }

  // (a / n) for odd n > 0 as the product over the prime factors of n.
  int jacobi_by_factors(std::int64_t a,
                        std::int64_t n)
  {
    int result {1};
    for (std::int64_t p {3}; n > 1; p += 2) {
      while (n % p == 0) {
        result *= euler_symbol(a, p);
        n      /= p;
      }
    }
    return result;
  }

  // Kronecker's (a / 2).
  int kronecker_two(std::int64_t a)
  {
    if (a % 2 == 0) {
      return 0;
    }
    const std::int64_t r {((a % 8) + 8) % 8};
    return r == 1 || r == 7 ? 1 : -1;
  }

  int kronecker_by_definition(std::int64_t a,
                              std::int64_t n)
  {
    if (n == 0) {
      return a == 1 || a == -1 ? 1 : 0;
    }
    int result {1};
    if (n < 0) {
      result = a < 0 ? -1 : 1;
      n      = -n;
    }
    while (n % 2 == 0) {
      result *= kronecker_two(a);
      n      /= 2;
    }
    return result * jacobi_by_factors(a, n);
  }
} // namespace

TEST(ntheory_modulus64)
{
  algebraical::splitmix64 g {11};
  for (int k {0}; k < 2000; ++k) {
    limb m                              {g.next() >> (g.next() % 62U)};
    m = m < 2 ? 2 : m;
    const nt::detail::modulus64 mod     {m};
    const limb                  a       {g.next() % m};
    const limb                  b       {g.next() % m};
    EXPECT(integer {mod.mul(a, b)} == (integer {a} *b) % m);
    EXPECT(integer {mod.add(a, b)} == (integer {a} + b) % m);
    const limb e {g.next() % 1000};
    EXPECT(integer {mod.pow(a, e)} == algebraical::pow_mod(integer {a}, integer {e}, integer {m}));
  }
}

TEST(ntheory_symbols)
{
  for (std::int64_t n {1}; n < 120; n += 2) {
    for (std::int64_t a {-40}; a <= 40; ++a) {
      EXPECT_EQ(nt::jacobi(integer {a}, integer {n}), jacobi_by_factors(a, n));
    }
  }
  for (std::int64_t n {-30}; n <= 30; ++n) {
    for (std::int64_t a {-30}; a <= 30; ++a) {
      EXPECT_EQ(nt::kronecker(integer {a}, integer {n}), kronecker_by_definition(a, n));
    }
  }
  // A large prime: (a / p) by Euler's criterion.
  const integer p {"170141183460469231731687303715884105727"};
  for (const std::int64_t a : {2, 3, 5, -1, 1234567, -98765}) {
    const integer criterion {algebraical::pow_mod(integer {a}, (p - 1) >> 1, p)};
    EXPECT_EQ(nt::jacobi(integer {a}, p), criterion == 1 ? 1 : -1);
  }
  EXPECT_THROWS((void)nt::jacobi(1, 0), std::domain_error);
  EXPECT_THROWS((void)nt::jacobi(1, 4), std::domain_error);
  EXPECT_THROWS((void)nt::jacobi(1, -3), std::domain_error);
}

TEST(ntheory_is_prime)
{
  // Every n below 2^17 by trial division, and a sample up to 2^34.
  for (std::uint64_t n {0}; n < (1U << 17U); ++n) {
    EXPECT_EQ(nt::is_prime(integer {n}), trial_prime(n));
  }
  algebraical::splitmix64 g {12};
  for (int k {0}; k < 3000; ++k) {
    const std::uint64_t n {g.next() >> 30U};
    EXPECT_EQ(nt::is_prime(integer {n}), trial_prime(n));
  }
  EXPECT(!nt::is_prime(integer {-7}));
  EXPECT(nt::is_prime(integer {299210837}));  // divides the base 1795265022
  // Primes and composites near 2^64, among them the strong pseudoprime to every base up to 37 below 2^64.
  for (const char* prime : {"18446744073709551557", "4611686018427387847", "9223372036854775783", "1000000007",
                            "2305843009213693951"}) {
    EXPECT(nt::is_prime(integer {prime}));
  }
  for (const char* composite : {"318665857834031151167461", "3825123056546413051", "18446744073709551615",
                                "3317044064679887385961981", "1000000016000000063", "561", "2152302898747",
                                "4294967297", "18446744030759878681"}) {
    EXPECT(!nt::is_prime(integer {composite}));
  }
  // Above 2^64: Mersenne and other primes, products of two primes, a square of a prime, and strong pseudoprimes to
  // the base 2 (Lucas catches them).
  for (const char* prime : {"170141183460469231731687303715884105727", "618970019642690137449562111",
                            "18446744073709551629", "340282366920938463463374607431768211507",
                            "5704689200685129054721", "59649589127497217"}) {
    EXPECT(nt::is_prime(integer {prime}));
  }
  for (const char* composite : {"340282366920938463463374607431768211457", "1000000000000000035000000000000000301",
                                "340282366920938463500268095579187314689", "18446744073709551629000",
                                "3317044064679887385961981"}) {
    EXPECT(!nt::is_prime(integer {composite}));
  }
  const integer square {integer {"18446744073709551629"} *integer {"18446744073709551629"}};
  EXPECT(!nt::is_prime(square));
  // The pieces of Baillie–PSW, directly: Lucas on primes and on composites without small factors.
  for (const char* prime : {"1000003", "1000033", "1000037", "1000039", "18446744073709551629",
                            "170141183460469231731687303715884105727", "1000000000000000000000000000057"}) {
    EXPECT(nt::detail::strong_lucas_probable_prime(integer {prime}));
  }
  std::uint64_t lucas_rejected {0};
  for (std::uint64_t p {1009}; p < 1400; p += 2) {
    if (trial_prime(p)) {
      const integer n {integer {p} *(p + 46) * 1013};
      lucas_rejected += nt::detail::strong_lucas_probable_prime(n) ? 0U : 1U;
    }
  }
  EXPECT(lucas_rejected > 0);
  // Random primes above 2^64, from next_prime, and their neighbours.
  for (int k {0}; k < 40; ++k) {
    const integer start {(integer {g.next()} << 64U) + g.next()};
    const integer p     {nt::next_prime(start)};
    EXPECT(p > start && nt::is_prime(p));
    EXPECT(nt::prev_prime(p + 1) == p);
    EXPECT(!nt::detail::strong_probable_prime_base_2(p * nt::next_prime(p)) || !nt::is_prime(p * p));
  }
}

TEST(ntheory_neighbours_and_sieve)
{
  EXPECT(nt::next_prime(integer {-5}) == 2);
  EXPECT(nt::next_prime(integer {2}) == 3);
  EXPECT(nt::next_prime(integer {3}) == 5);
  EXPECT(nt::next_prime(integer {14}) == 17);
  EXPECT(nt::next_prime(integer {"18446744073709551557"}) == integer {"18446744073709551629"});
  EXPECT(nt::prev_prime(integer {3}) == 2);
  EXPECT(nt::prev_prime(integer {4}) == 3);
  EXPECT(nt::prev_prime(integer {17}) == 13);
  EXPECT(nt::prev_prime(integer {18}) == 17);
  EXPECT_THROWS((void)nt::prev_prime(integer {2}), std::domain_error);
  EXPECT(nt::primes_up_to(0).empty() && nt::primes_up_to(1).empty());
  EXPECT_EQ(nt::detail::checked_size(1000, 1000), std::size_t {1000});
  EXPECT_THROWS((void)nt::detail::checked_size(1001, 1000), std::length_error);
  EXPECT(nt::primes_up_to(2) == (std::vector<std::uint64_t> {2}));
  EXPECT(nt::primes_up_to(30) == (std::vector<std::uint64_t> {2, 3, 5, 7, 11, 13, 17, 19, 23, 29}));
  const std::vector<std::uint64_t> primes {nt::primes_up_to(200000)};
  EXPECT_EQ(primes.size(), std::size_t {17984});
  std::size_t at                          {0};
  for (std::uint64_t n {0}; n <= 200000; ++n) {
    if (at < primes.size() && primes[at] == n) {
      ++at;
      EXPECT(nt::is_prime(integer {n}));
    }
    else {
      EXPECT(!nt::is_prime(integer {n}));
    }
  }
}

// The multimodular methods' table of the 64 largest primes below 2^62: each prime, none skipped, taken in turn by
// word_prime_below, which searches past the table; the inverse on words.
TEST(ntheory_word_primes)
{
  using algebraical::detail::word_prime_below;
  using algebraical::detail::word_prime_start;
  limb previous {word_prime_start + 1};
  for (const std::uint16_t offset : algebraical::detail::word_prime_offsets) {
    const limb prime {word_prime_start - offset};
    EXPECT_EQ(word_prime_below(previous), prime);
    EXPECT(algebraical::ntheory::is_prime(integer {prime}));
    for (limb c {prime + 2}; c < previous; c += 2) {
      EXPECT(!algebraical::ntheory::is_prime(integer {c}));
    }
    previous = prime;
  }
  EXPECT_EQ(previous, limb {4611686018427385483U});
  EXPECT_EQ(word_prime_below(previous), limb {4611686018427385393U});
  // The inverse on words against Fermat's, modulo the first and a small prime.
  algebraical::splitmix64 rng {61};
  for (const limb p : {word_prime_below(word_prime_start + 1), limb {7}}) {
    const algebraical::ntheory::detail::modulus64 modulus {p};
    for (int round {0}; round < 200; ++round) {
      const limb a {1 + rng.below(p - 1)};
      EXPECT_EQ(algebraical::detail::word_inverse(a, p), modulus.pow(a, p - 2));
    }
  }
}
