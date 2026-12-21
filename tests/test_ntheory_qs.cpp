// The quadratic sieve: its one-word helpers against brute force, the multiplier and the parameters, then factors of
// semiprimes from 20 to 40 digits, with a multiplier above 1, a factor caught in the factor base, tiny parameters
// (the A window widened, the dependencies failing and more relations gathered), and factor's choice between ECM and
// the sieve.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  namespace nt = algebraical::ntheory;
  namespace qs = algebraical::ntheory::detail;

  // A semiprime of two primes near 10^(digits / 2) and 3 · 10^(digits / 2).
  integer semiprime(std::uint64_t digits,
                    std::uint64_t salt)
  {
    const integer half {algebraical::pow(integer {10}, digits / 2)};
    return nt::next_prime(half + (salt * 7919)) * nt::next_prime((half * 3) + (salt * 104729));
  }

  bool proper(const integer& f,
              const integer& n)
  {
    return f > 1 && f < n && (n % f).is_zero();
  }

  constexpr bool compile_time_qs()
  {
    const integer           n      {integer {1009} *1013};
    const qs::qs_parameters params {.primes = 14, .multiplier = 10, .half_width = 32, .slack = 10.0, .skip = 5};
    const integer           f      {qs::quadratic_sieve(n, 1, params, 4, 1)};
    return f == 1009 || f == 1013;
  }

  static_assert(compile_time_qs());
} // namespace

TEST(ntheory_qs_helpers)
{
  EXPECT(qs::qs_log2(1.0) == 0.0);
  EXPECT(qs::qs_log2(1024.0) == 10.0);
  EXPECT(qs::qs_log2(3.0) > 1.584 && qs::qs_log2(3.0) < 1.586);
  for (const std::uint64_t p : nt::primes_up_to(400)) {
    if (p == 2) {
      continue;
    }
    for (std::uint64_t a {1}; a < p; ++a) {
      EXPECT_EQ((qs::qs_inverse(a, p) * a) % p, std::uint64_t {1});
      if (qs::qs_pow(a, (p - 1) / 2, p) == 1) {
        const std::uint64_t root {qs::qs_sqrt(a, p)};
        EXPECT_EQ((root * root) % p, a);
      }
    }
  }
  EXPECT_EQ(qs::qs_pow(5, 0, 1), std::uint64_t {0});
  // The multipliers: squarefree, below 75.
  for (std::uint64_t salt {0}; salt < 20; ++salt) {
    const std::uint64_t k {qs::qs_multiplier(semiprime(30, salt))};
    EXPECT(k >= 1 && k <= 73);
  }
  // The parameters: the first row below 64 bits, interpolated between rows, the last past 280.
  EXPECT_EQ(qs::qs_parameters_for(40).primes, std::size_t {50});
  EXPECT_EQ(qs::qs_parameters_for(82).primes, std::size_t {100});
  EXPECT_EQ(qs::qs_parameters_for(82).half_width, std::uint64_t {4096});
  EXPECT_EQ(qs::qs_parameters_for(400).primes, std::size_t {40000});
}

TEST(ntheory_qs_semiprimes)
{
  for (const std::uint64_t digits : {20U, 24U, 30U, 36U, 40U}) {
    for (std::uint64_t salt {0}; salt < 3; ++salt) {
      const integer n {semiprime(digits, salt)};
      EXPECT(proper(qs::quadratic_sieve(n), n));
    }
  }
  // The multiplier 37, a sieved prime with its single root 0.
  const integer           n      {semiprime(30, 7)};
  const qs::qs_parameters params {qs::qs_parameters_for((n * 37).bit_length())};
  EXPECT(proper(qs::quadratic_sieve(n, 37, params), n));
}

TEST(ntheory_qs_edges)
{
  // A factor of n among the factor base's primes is returned as found.
  const integer big {nt::next_prime(integer {1} << 80U)};
  EXPECT_EQ(qs::quadratic_sieve(integer {1013} *big), integer {1013});
  // Tiny parameters: a factor base of 30 primes, so few that the A window is used up and widened, and one relation
  // past the columns, so that dependencies often fail and more relations are gathered.
  for (std::uint64_t salt {0}; salt < 6; ++salt) {
    const integer           n      {semiprime(20, salt)};
    const qs::qs_parameters params {.primes = 30, .multiplier = 30, .half_width = 1024};
    EXPECT(proper(qs::quadratic_sieve(n, 1, params, 1, salt), n));
  }
  // A target whose square root sits below the first sieved prime falls back to the whole sieved factor base, where the
  // multiplier 37 sits with root 0 and is skipped when choosing A.
  const integer           small    {integer {10007} *10009};
  const qs::qs_parameters fallback {.primes = 30, .multiplier = 30, .half_width = 128};
  for (std::uint64_t seed {0}; seed < 4; ++seed) {
    EXPECT(proper(qs::quadratic_sieve(small, 37, fallback, 4, seed), small));
  }
}

// Parameters too small for the value are an error, not a read past the factor base or a search that never ends; a
// half width that is not a multiple of 16 is rounded up.
TEST(ntheory_qs_parameters)
{
  const integer           small     {integer {1009} *1013};
  const integer           large     {nt::next_prime(integer {1} << 60) * nt::next_prime(integer {1} << 61)};
  const qs::qs_parameters skipped   {.primes = 14, .multiplier = 10, .half_width = 32, .slack = 10.0, .skip = 1000};
  const qs::qs_parameters narrow    {.primes = 12, .multiplier = 10, .half_width = 16, .slack = 10.0, .skip = 5};
  const qs::qs_parameters exhausted {.primes = 8, .multiplier = 2, .half_width = 16, .slack = 0.0, .skip = 3};
  EXPECT_THROWS(qs::quadratic_sieve(small, 1, skipped, 4, 1), std::invalid_argument);
  EXPECT_THROWS(qs::quadratic_sieve(large, 1, narrow, 4, 1), std::invalid_argument);
  EXPECT_THROWS(qs::quadratic_sieve(small, 1, exhausted, 4, 1), std::invalid_argument);
  for (const std::uint64_t half_width : {0U, 20U, 40U}) {
    const qs::qs_parameters up      {.primes = 14, .multiplier = 10, .half_width = half_width, .slack = 10.0, .skip = 5};
    const integer           f       {qs::quadratic_sieve(small, 1, up, 4, 1)};
    EXPECT(f == 1009 || f == 1013);
  }
}

TEST(ntheory_qs_factor)
{
  // Up to 165 bits the sieve alone; then ECM first (a factor of 12 digits in a number of 200 bits); past 290 bits
  // ECM alone.
  const integer                      balanced {semiprime(44, 1)};
  const std::vector<nt::prime_power> two      {nt::factor(balanced)};
  EXPECT(two.size() == 2 && two[0].prime * two[1].prime == balanced);
  const integer                      small    {nt::next_prime(integer {100000000000})};
  const integer                      large    {nt::next_prime(integer {1} << 165U)};
  const std::vector<nt::prime_power> pretest  {nt::factor(small * large)};
  EXPECT(pretest.size() == 2 && pretest[0].prime == small && pretest[1].prime == large);
  const integer                      huge     {nt::next_prime(integer {1} << 290U)};
  const std::vector<nt::prime_power> alone    {nt::factor(small * huge)};
  EXPECT(alone.size() == 2 && alone[0].prime == small && alone[1].prime == huge);
  // Two primes of 84 bits, past the reach of ECM's first level: the sieve after the pretest fails (at 168 bits).
  const integer                      p     {nt::next_prime((integer {1} << 84U) + 12345)};
  const integer                      q     {nt::next_prime((integer {1} << 84U) + 987654321)};
  const std::vector<nt::prime_power> after {nt::factor(p * q)};
  EXPECT(after.size() == 2 && after[0].prime == p && after[1].prime == q);
}

TEST(ntheory_qs_compile_time)
{
  EXPECT(compile_time_qs());
}
