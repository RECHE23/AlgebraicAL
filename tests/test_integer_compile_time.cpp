// The integer layer during compilation: results that need every algorithm of the layer, each checked by the compiler.
#include <cstdint>
#include <string>
#include <utility>

#include <algebraical/integer/integer.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;

  // 100! has 158 digits, and its digit sum is 648.
  constexpr bool factorial_100_digits()
  {
    const std::string digits {algebraical::factorial(100).to_string()};
    std::uint64_t     sum    {0};
    for (const char c : digits) {
      sum += static_cast<std::uint64_t>(c - '0');
    }
    return digits.size() == 158 && sum == 648;
  }

  // 2^89 - 1 is a strong probable prime to the base 3 (one Miller–Rabin round, by modular powers).
  constexpr bool mersenne_89_strong_probable_prime()
  {
    const integer     p {(integer {1} << 89) - 1};
    const integer     m {p - 1};
    const std::size_t s {m.trailing_zeros()};
    const integer     d {m >> s};
    for (const int base : {3}) {
      integer x      {algebraical::pow_mod(base, d, p)};
      bool    passes {x == 1 || x == m};
      for (std::size_t r {1}; r < s && !passes; ++r) {
        x      = algebraical::pow_mod(x, 2, p);
        passes = x == m;
      }
      if (!passes) {
        return false;
      }
    }
    return true;
  }

  // gcd(F(180), F(120)) = F(60), and Bézout's identity for consecutive Fibonacci numbers.
  constexpr bool fibonacci_gcd()
  {
    integer a    {0};
    integer b    {1};
    integer f120 {};
    for (int k {0}; k < 180; ++k) {
      if (k == 120) {
        f120 = a;
      }
      integer next {a + b};
      a = std::move(b);
      b = std::move(next);
    }
    const algebraical::bezout e {algebraical::gcdext(a, b)};
    return algebraical::gcd(a, f120) == 1548008755920ULL && e.gcd == 1 && e.s * a + e.t * b == 1;
  }

  // A radix round trip through base 7 and a square root of a 300-bit square.
  constexpr bool radix_and_roots()
  {
    const integer x {"314159265358979323846264338327950288419716939937510582097494459"};
    const integer y {x * x};
    return integer {y.to_string(7), 7} == y && algebraical::isqrt(y) == x && algebraical::iroot(y * x, 3) == x;
  }

  static_assert(factorial_100_digits());
  static_assert(mersenne_89_strong_probable_prime());
  static_assert(fibonacci_gcd());
  static_assert(radix_and_roots());
} // namespace

TEST(integer_compile_time_results_hold_at_run_time)
{
  EXPECT(factorial_100_digits());
  EXPECT(mersenne_89_strong_probable_prime());
  EXPECT(fibonacci_gcd());
  EXPECT(radix_and_roots());
}
