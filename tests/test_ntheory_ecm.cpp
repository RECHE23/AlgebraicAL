// The elliptic-curve method: Montgomery's arithmetic against integer arithmetic for moduli of one to eight limbs;
// single curves on crafted moduli, so that each way out is taken (a factor of the curve's denominator, the whole
// modulus, a factor in stage 1, after walking a batch again, in stage 2, in the normalisation of either step set);
// the levels; factor on products of primes past one limb; and the same during compilation.
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <algebraical/ntheory/ecm.hpp>
#include <algebraical/ntheory/factor.hpp>
#include <algebraical/ntheory/montgomery.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  namespace ntheory = algebraical::ntheory;
  namespace detail  = algebraical::ntheory::detail;

  integer random_integer(algebraical::splitmix64& g,
                         std::size_t              limbs)
  {
    std::vector<limb> magnitude(limbs);
    for (limb& x : magnitude) {
      x = g.below(6) == 0 ? ~limb {0} : g.next();
    }
    return integer::from_limbs(magnitude);
  }

  // A proper factor of n, or nothing: what a curve may return.
  bool proper(const std::optional<integer>& found,
              const integer&                n)
  {
    return !found || (*found > 1 && *found < n && n % *found == 0);
  }

  constexpr bool compile_time_ecm()
  {
    // 13 · (2^64 + 13): every curve's order modulo 13 is at most 21, so B1 = 25 ends stage 1 at infinity there.
    const integer                large {(integer {1} << 64) + 13};
    const integer                n     {large * 13};
    const std::optional<integer> found {detail::ecm_try(n, integer {11}, {.b1 = 25, .b2 = 30})};
    detail::montgomery_ring      ring  {large};
    std::vector<limb>            x     {ring.from(integer {123456789})};
    ring.mul(x, x, x);
    return found && *found == 13 && ring.value(x) == integer {123456789} *123456789;
  }

  static_assert(compile_time_ecm());
} // namespace

TEST(ntheory_ecm_montgomery)
{
  algebraical::splitmix64 g {20261222};
  for (int round {0}; round < 400; ++round) {
    const integer           n {random_integer(g, 1 + g.below(8)) | 1};
    if (n < 3) {
      continue;
    }
    detail::montgomery_ring ring {n};
    EXPECT(ring.modulus() == n);
    const integer     a          {random_integer(g, 9) % n};
    const integer     b          {random_integer(g, 9) % n};
    std::vector<limb> x          {ring.from(a)};
    std::vector<limb> y          {ring.from(b)};
    std::vector<limb> out(ring.size(), 0);
    ring.mul(out, x, y);
    EXPECT_EQ(ring.value(out), (a * b) % n);
    ring.sqr(out, x);
    EXPECT_EQ(ring.value(out), (a * a) % n);
    ring.add(out, x, y);
    EXPECT_EQ(ring.value(out), (a + b) % n);
    ring.sub(out, x, y);
    EXPECT_EQ(ring.value(out), algebraical::div_rem(a - b, n, algebraical::rounding::euclidean).remainder);
    // n − 1 squared: the largest product, every carry through.
    std::vector<limb> top {ring.from(n - 1)};
    ring.mul(top, top, top);
    EXPECT_EQ(ring.value(top), integer {1});
  }
}

TEST(ntheory_ecm_curves)
{
  // σ = 6: u = 31, v = 24. With 3 · 37, 3 divides v: the curve's denominator gives 3. With 3 · 31, both primes
  // divide u³v: the denominator gives the whole modulus, and the curve nothing.
  EXPECT(detail::ecm_try(integer {111}, integer {6}, {.b1 = 10, .b2 = 100}) == integer {3});
  EXPECT(!detail::ecm_try(integer {93}, integer {6}, {.b1 = 10, .b2 = 100}));
  // Orders modulo 1009 are at most 1073 and those modulo 1013 at most 1077: B1 = 1100 ends stage 1 at infinity
  // modulo 1009 (a factor), or modulo both, where the batch is walked again prime by prime to tell them apart.
  const integer large                {(integer {1} << 89) - 1}; // prime
  EXPECT(detail::ecm_try(large * 1009, integer {7}, {.b1 = 1100, .b2 = 2000}) == integer {1009});
  const std::optional<integer> apart {detail::ecm_try(integer {1009 * 1013}, integer {7}, {.b1 = 1100, .b2 = 2000})};
  EXPECT(apart == integer {1009} || apart == integer {1013});
  // Many primes just above 1000 at once, every order smooth: still one factor at a time.
  const integer many {integer {1009} *1013 * 1019 * 1021 * 1031 * 1033 * 1039 * 1049};
  for (std::uint64_t sigma {6}; sigma < 12; ++sigma) {
    EXPECT(proper(detail::ecm_try(many, integer {sigma}, {.b1 = 2000, .b2 = 200000}), many));
  }
  // Small primes against tiny bounds, over many curves: factors in stage 2, in either normalisation, or none; each
  // answer a proper factor.
  std::size_t found {0};
  for (const std::uint64_t p : {7U, 11U, 13U, 17U, 19U, 23U, 29U, 31U, 37U, 41U, 43U, 47U, 53U, 59U, 61U, 67U}) {
    const integer n {large * p};
    for (std::uint64_t sigma {6}; sigma < 40; ++sigma) {
      for (const detail::ecm_bounds bounds : {detail::ecm_bounds {.b1 = 1, .b2 = 40}, detail::ecm_bounds {.b1 = 2, .b2 = 400},
                                              detail::ecm_bounds {.b1 = 3, .b2 = 2000}}) {
        const std::optional<integer> factor {detail::ecm_try(n, integer {sigma}, bounds)};
        EXPECT(proper(factor, n));
        found += factor ? std::size_t {1} : std::size_t {0};
      }
    }
  }
  EXPECT(found > 100);
}

TEST(ntheory_ecm_levels)
{
  // A first level too small to find a 40-bit factor, then one that does.
  const integer                        p      {ntheory::next_prime(integer {1} << 40)};
  const integer                        q      {ntheory::next_prime(integer {1} << 70)};
  const std::vector<detail::ecm_level> levels {{{.b1 = 5, .b2 = 30}, 1}, {{.b1 = 2000, .b2 = 250000}, 25}};
  const integer                        found  {detail::ecm(p * q, levels)};
  EXPECT(found == p || found == q);
}

TEST(ntheory_ecm_factor)
{
  // Products of two and three primes of 40 bits and more: past one limb, the elliptic-curve method.
  algebraical::splitmix64 g {5};
  for (int round {0}; round < 4; ++round) {
    const integer                           p     {ntheory::next_prime(random_integer(g, 1) >> 24U)};
    const integer                           q     {ntheory::next_prime(random_integer(g, 1) >> 22U)};
    const integer                           r     {ntheory::next_prime(random_integer(g, 2) >> 30U)};
    const std::vector<ntheory::prime_power> two   {ntheory::factor(p * q)};
    EXPECT(two.size() == 2 && two[0].prime * two[1].prime == p * q);
    const std::vector<ntheory::prime_power> three {ntheory::factor(p * q * r)};
    EXPECT(three.size() == 3 && three[0].prime * three[1].prime * three[2].prime == p * q * r);
  }
  // A square of a 45-bit prime times another: the perfect power found first, then ECM on the rest.
  const integer                           s     {ntheory::next_prime(integer {1} << 45)};
  const integer                           t     {ntheory::next_prime(integer {1} << 50)};
  const std::vector<ntheory::prime_power> mixed {ntheory::factor(s * s * t * t * t)};
  EXPECT(mixed.size() == 2 && mixed[0] == (ntheory::prime_power {s, 2}) && mixed[1] == (ntheory::prime_power {t, 3}));
}

TEST(ntheory_ecm_compile_time)
{
  EXPECT(compile_time_ecm());
}
