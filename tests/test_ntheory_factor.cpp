// Factorisation: every n below 2^15 by trial division, products of chosen primes on one limb and above (squares,
// repeated factors, many small factors without one below 1000), perfect powers, and the arithmetic functions against
// their definitions.
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  namespace nt = algebraical::ntheory;

  std::vector<nt::prime_power> trial_factor(std::uint64_t n)
  {
    std::vector<nt::prime_power> out;
    for (std::uint64_t p {2}; p * p <= n; ++p) {
      std::uint64_t e {0};
      while (n % p == 0) {
        n /= p;
        ++e;
      }
      if (e != 0) {
        out.push_back({integer {p}, e});
      }
    }
    if (n > 1) {
      out.push_back({integer {n}, 1});
    }
    return out;
  }

  integer product_of(const std::vector<nt::prime_power>& factors)
  {
    integer out {1};
    for (const nt::prime_power& f : factors) {
      out *= algebraical::pow(f.prime, f.exponent);
    }
    return out;
  }

  // n's factorisation is ascending, of primes, and multiplies back to n.
  bool well_factored(const integer& n)
  {
    const std::vector<nt::prime_power> factors {nt::factor(n)};
    for (std::size_t k {0}; k < factors.size(); ++k) {
      if (!nt::is_prime(factors[k].prime) || factors[k].exponent == 0 ||
          (k > 0 && !(factors[k - 1].prime < factors[k].prime))) {
        return false;
      }
    }
    return product_of(factors) == n;
  }
} // namespace

TEST(ntheory_factor_small)
{
  EXPECT(nt::factor(integer {1}).empty());
  for (std::uint64_t n {2}; n < (1U << 15U); ++n) {
    EXPECT(nt::factor(integer {n}) == trial_factor(n));
  }
  EXPECT_THROWS((void)nt::factor(integer {0}), std::domain_error);
  EXPECT_THROWS((void)nt::factor(integer {-6}), std::domain_error);
}

TEST(ntheory_factor_products)
{
  // Chosen factorisations: one-limb semiprimes, a prime square and cube, repeats split apart by rho.
  const std::vector<std::vector<nt::prime_power>> cases {
    {{integer {1000003}, 1}, {integer {1000033}, 1}},
    {{integer {1009}, 2}, {integer {1013}, 1}},
    {{integer {1000003}, 2}},
    {{integer {2}, 3}, {integer {1000037}, 3}},
    {{integer {3}, 1}, {integer {1009}, 1}, {integer {1013}, 1}, {integer {1019}, 1}, {integer {1021}, 1},
      {integer {1031}, 1}, {integer {1033}, 1}, {integer {1039}, 1}},
    {{integer {1009}, 1}, {integer {4294967311}, 2}},
    {{integer {4294967291}, 1}, {integer {4294967311}, 1}},
    {{integer {1000003}, 1}, {integer {1000033}, 1}, {integer {"18446744073709551629"}, 1}},
    {{integer {65537}, 1}, {integer {"170141183460469231731687303715884105727"}, 2}},
    {{integer {1048583}, 1}, {integer {1048589}, 2}, {integer {1048601}, 1}, {integer {1048609}, 3}}};
  for (const auto& expected : cases) {
    EXPECT(nt::factor(product_of(expected)) == expected);
  }
  EXPECT(nt::factor(integer {"600851475143"}) ==
         (std::vector<nt::prime_power> {{integer {71}, 1}, {integer {839}, 1}, {integer {1471}, 1},
            {integer {6857}, 1}}));
  // Random products of primes up to 30 bits, many without a factor below 1000, on one limb and on several.
  algebraical::splitmix64 g {13};
  for (int k {0}; k < 250; ++k) {
    integer   n     {1};
    const int count {1 + static_cast<int>(g.below(6))};
    for (int i {0}; i < count; ++i) {
      const std::uint64_t bits {10 + g.below(21)};
      n *= nt::next_prime(integer {g.next() >> (64U - bits)});
    }
    EXPECT(well_factored(n));
  }
  // Many primes just above 1000: rho's cycles close together, through its backtracking and its retries.
  for (int k {0}; k < 120; ++k) {
    integer   n     {1};
    const int count {2 + static_cast<int>(g.below(7))};
    for (int i {0}; i < count; ++i) {
      n *= nt::next_prime(integer {1000 + g.below(1500)});
    }
    EXPECT(well_factored(n));
  }
}

TEST(ntheory_rho_rings)
{
  // Both arithmetics give the same sequences, so the same factor: on products of primes just above 1000, where the
  // cycles close together and rho backtracks and retries.
  // 1013 · 1109, 1013 · 1117 and 1021 · 1039 need a second c (found by simulating the sequence).
  for (const std::uint64_t n : {std::uint64_t {1123417}, std::uint64_t {1131521}, std::uint64_t {1060819}}) {
    const integer factor {nt::detail::rho(nt::detail::integer_ring {integer {n}})};
    EXPECT(factor > 1 && factor < n && (integer {n} % factor).is_zero());
  }
  // The primes from 1009 to 1297, from a table (a next_prime inlined here trips GCC's -Warray-bounds, wrongly).
  std::vector<std::uint64_t> primes {nt::primes_up_to(1300)};
  std::erase_if(primes, [](std::uint64_t p) { return p < 1000; });
  algebraical::splitmix64 g         {16};
  for (int k {0}; k < 300; ++k) {
    integer   n     {1};
    const int count {2 + static_cast<int>(g.below(4))};
    for (int i {0}; i < count; ++i) {
      n *= primes[static_cast<std::size_t>(g.below(primes.size()))];
    }
    if (nt::perfect_power(n).exponent > 1) {
      continue;
    }
    const algebraical::limb limb_factor {nt::detail::rho(nt::detail::limb_ring {nt::detail::modulus64 {n.to<algebraical::limb>()}})};
    const integer           factor      {nt::detail::rho(nt::detail::integer_ring {n})};
    EXPECT(factor == limb_factor && factor > 1 && factor < n && (n % factor).is_zero());
  }
}

TEST(ntheory_perfect_powers)
{
  EXPECT(nt::perfect_power(integer {2}).exponent == 1);
  const nt::integer_power p {nt::perfect_power(integer {1} << 60U)};
  EXPECT(p.base == 2 && p.exponent == 60);
  const nt::integer_power q {nt::perfect_power(algebraical::pow(integer {"1000000007"}, 6))};
  EXPECT(q.base == integer {"1000000007"} && q.exponent == 6);
  const nt::integer_power r {nt::perfect_power(algebraical::pow(integer {6}, 15) + 1)};
  EXPECT(r.exponent == 1);
  const nt::integer_power s {nt::perfect_power(algebraical::pow(integer {3}, 1009))};
  EXPECT(s.base == 3 && s.exponent == 1009);
  const nt::integer_power t {nt::perfect_power(integer {1} << 1031U)};
  EXPECT(t.base == 2 && t.exponent == 1031);
  for (std::uint64_t n {2}; n < 3000; ++n) {
    const nt::integer_power u {nt::perfect_power(integer {n})};
    EXPECT(algebraical::pow(u.base, u.exponent) == n);
    // The exponent is the largest: the base itself is no perfect power.
    EXPECT(u.base < 4 || nt::perfect_power(u.base).exponent == 1);
  }
  EXPECT_THROWS((void)nt::perfect_power(integer {1}), std::domain_error);
}

TEST(ntheory_arithmetic_functions)
{
  for (std::int64_t n {1}; n < 400; ++n) {
    std::int64_t coprime {0};
    for (std::int64_t k {1}; k <= n; ++k) {
      coprime += std::gcd(k, n) == 1 ? 1 : 0;
    }
    EXPECT(nt::totient(integer {n}) == coprime);
    std::vector<integer> expected;
    for (std::int64_t d {1}; d <= n; ++d) {
      if (n % d == 0) {
        expected.emplace_back(d);
      }
    }
    EXPECT(nt::divisors(integer {n}) == expected);
    // Möbius by its defining sum: Σ_{d | n} μ(d) is 1 for n = 1 and 0 otherwise.
    int sum {0};
    for (const integer& d : expected) {
      sum += nt::moebius(d);
    }
    EXPECT_EQ(sum, n == 1 ? 1 : 0);
  }
  EXPECT_EQ(nt::moebius(integer {30}), -1);
  EXPECT_EQ(nt::moebius(integer {6}), 1);
  EXPECT_EQ(nt::moebius(integer {12}), 0);
  EXPECT(nt::totient(integer {"170141183460469231731687303715884105727"}) ==
         integer {"170141183460469231731687303715884105726"});
  EXPECT_THROWS((void)nt::totient(integer {0}), std::domain_error);
}
