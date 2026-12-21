// The number-theory layer during compilation: results checked by the compiler.
#include <cstdint>
#include <vector>

#include <algebraical/ntheory/ntheory.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  namespace nt = algebraical::ntheory;

  // 2^61 − 1 is prime, 2^59 − 1 = 179951 · 3203431780337 is not.
  constexpr bool mersenne()
  {
    const integer                      m59     {(integer {1} << 59U) - 1};
    const std::vector<nt::prime_power> factors {nt::factor(m59)};
    return nt::is_prime((integer {1} << 61U) - 1) && !nt::is_prime(m59) && factors.size() == 2 &&
           factors[0].prime == 179951 && factors[1].prime == integer {3203431780337};
  }

  // 168 primes below 1000; the CRT; a square root modulo 998244353 = 119 · 2^23 + 1 (Tonelli–Shanks' long loop).
  constexpr bool small_results()
  {
    const std::vector<nt::congruence> system {{2, 3}, {3, 5}, {2, 7}};
    const integer                     p      {998244353};
    return nt::primes_up_to(1000).size() == 168 && nt::crt(system)->residue == 23 &&
           nt::sqrt_mod(integer {100}, p) == integer {10} && nt::totient(integer {1000000}) == 400000;
  }

  // 7681 = 15 · 2^9 + 1 has the least primitive root 17: the logarithm of 17^1234 back, by Pohlig–Hellman over 2^9,
  // 3 and 5.
  constexpr bool logarithm()
  {
    const integer p {7681};
    return nt::primitive_root(p) == integer {17} &&
           nt::discrete_log(algebraical::pow_mod(integer {17}, integer {1234}, p), integer {17}, p) == integer {1234};
  }

  // A base sharing a factor with the modulus; an order.
  constexpr bool orders()
  {
    return nt::discrete_log(integer {8}, integer {2}, integer {12}) == integer {3} &&
           nt::multiplicative_order(integer {2}, integer {1009}) == integer {504};
  }

  static_assert(mersenne());
  static_assert(small_results());
  static_assert(logarithm());
  static_assert(orders());
} // namespace

TEST(ntheory_compile_time)
{
  EXPECT(mersenne());
  EXPECT(small_results());
  EXPECT(logarithm());
  EXPECT(orders());
}
