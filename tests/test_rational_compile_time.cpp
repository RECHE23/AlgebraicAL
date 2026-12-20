// The rational layer during compilation: results checked by the compiler.
#include <algebraical/rational/rational.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;

  // H(30) = 9304682830147 / 2329089562800, the 30th harmonic number.
  constexpr bool harmonic_30()
  {
    rational sum;
    for (int k {1}; k <= 30; ++k) {
      sum += rational(1, k);
    }
    return sum == rational(integer {9304682830147}, integer {2329089562800});
  }

  // The best approximations of 0.1 (the double) and the correctly rounded way back.
  constexpr bool approximations()
  {
    // A double variable, not the literal: on x87 (32-bit x86) a literal in an expression keeps a long double's
    // precision.
    constexpr double point_one {0.1};
    const rational   tenth     {rational::from_double(point_one)};
    return algebraical::limit_denominator(tenth, 1000000) == rational(1, 10) && tenth.to_double() == point_one
           && rational {"0.1"}.to_double() == point_one && algebraical::simplest_between(rational(31, 10), rational(32, 10))
           == rational(16, 5);
  }

  static_assert(harmonic_30());
  static_assert(approximations());
} // namespace

TEST(rational_compile_time)
{
  EXPECT(harmonic_30());
  EXPECT(approximations());
}
