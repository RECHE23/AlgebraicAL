// The rational type: canonical construction, text (fractions, decimal notation) and doubles (exact in, correctly
// rounded out, ties to even, through the subnormals and the overflow), Henrici's sum and product by their results,
// and the order. Reference values come from CPython's fractions.Fraction.
#include <bit>
#include <cmath>
#include <compare>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <algebraical/core/random.hpp>
#include <algebraical/rational/rational.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;

  // 2^k as a rational.
  rational two_to(std::int64_t k)
  {
    return algebraical::pow(rational {2}, k);
  }

  double from_bits(std::uint64_t bits)
  {
    return std::bit_cast<double>(bits);
  }
} // namespace

TEST(rational_value_construction)
{
  const rational zero;
  EXPECT(zero.is_zero() && zero.denominator() == 1 && zero.sign() == 0 && zero.is_integer());
  EXPECT(rational(6, -4) == rational(-3, 2));
  EXPECT(rational(6, -4).numerator() == -3 && rational(6, -4).denominator() == 2);
  EXPECT(rational(0, -7) == zero);
  EXPECT(rational(5, 7).numerator() == 5);
  EXPECT(rational(integer {12}) == 12);
  EXPECT_THROWS((void)rational(1, 0), std::domain_error);
}

// A value moved from is zero, 0/1, not 0/0: equal to 0, written "0", and still arithmetic; and a value moved into
// itself is kept.
TEST(rational_value_moves)
{
  // The state moved from is what is tested.
  // NOLINTBEGIN(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  for (const rational& x : {rational(-5, 3), rational(integer {1} << 200, 7), rational {4}}) {
    rational from {x};
    rational to   {std::move(from)};
    EXPECT_EQ(to, x);
    EXPECT_EQ(from, 0);
    EXPECT_EQ(from.denominator(), 1);
    EXPECT_EQ(from.to_string(), std::string {"0"});
    EXPECT_EQ(from + 1, 1);
    rational other {x};
    to = rational {3};
    to = std::move(other);
    EXPECT_EQ(to, x);
    EXPECT_EQ(other.denominator(), 1);
    rational& alias {to};
    to = std::move(alias);
    EXPECT_EQ(to, x);
  }
  // NOLINTEND(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  static_assert(std::is_nothrow_move_constructible_v<rational> && std::is_nothrow_move_assignable_v<rational>);
}

TEST(rational_value_text)
{
  EXPECT(rational {"-6/4"} == rational(-3, 2));
  EXPECT(rational("ff/10", 16) == rational(255, 16));
  EXPECT(rational {"42"} == 42);
  EXPECT(rational("z", 36) == 35);
  EXPECT(rational {"-1.25"} == rational(-5, 4));
  EXPECT(rational {".5"} == rational(1, 2));
  EXPECT(rational {"+3."} == 3);
  EXPECT(rational {"6.02e23"} == rational {integer {"602000000000000000000000"}});
  EXPECT(rational {"1E-9"} == rational(1, 1000000000));
  EXPECT(rational {"25e-2"} == rational(1, 4));
  EXPECT(rational {"-0.0"}.is_zero());
  EXPECT(rational {"1.5e+2"} == 150);
  EXPECT_THROWS((void)rational {"1/-2"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1/+2"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1/0"}, std::domain_error);
  EXPECT_THROWS((void)rational {"1/"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"."}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"-."}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1.2.3"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"e5"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1e"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1e-"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1e5x"}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1e5 "}, std::invalid_argument);
  EXPECT_THROWS((void)rational {"1e1234567890123456789"}, std::invalid_argument);
  // Leading zeros of an exponent do not count against its 18 digits; zero takes any exponent without a power of ten.
  EXPECT(rational {"1e0000000000000000000003"} == 1000);
  EXPECT(rational {"5e-00"} == 5);
  EXPECT(rational {"0e999999999999999999"}.is_zero());
  EXPECT(rational {"-0.000e-999999999999999999"}.is_zero());
  EXPECT_THROWS((void)rational {"--1.5"}, std::invalid_argument);
  EXPECT_THROWS((void)rational("1.5", 16), std::invalid_argument);
  EXPECT_EQ(rational(-3, 2).to_string(), "-3/2");
  EXPECT_EQ(rational(255, 16).to_string(16), "ff/10");
  EXPECT_EQ(rational {7}.to_string(), "7");
}

TEST(rational_value_doubles)
{
  EXPECT(rational::from_double(0.1).to_string() == "3602879701896397/36028797018963968");
  EXPECT(rational::from_double(-2.5) == rational(-5, 2));
  EXPECT(rational::from_double(0.0).is_zero());
  // Far past the double's range, an infinity or a zero of the value's sign, without a shift by the length.
  EXPECT(rational(integer {1} << 10000000, 3).to_double() == std::numeric_limits<double>::infinity());
  EXPECT(rational(-(integer {1} << 10000000), 3).to_double() == -std::numeric_limits<double>::infinity());
  EXPECT(rational(integer {3}, integer {1} << 10000000).to_double() == 0.0);
  EXPECT(std::signbit(rational(integer {-3}, integer {1} << 10000000).to_double()));
  EXPECT(rational(integer {1}, integer {1} << 1076).to_double() == 0.0);
  EXPECT(rational(integer {1}, integer {1} << 1075).to_double() == 0.0);
  EXPECT(rational(integer {1}, (integer {1} << 1075) + 1).to_double() == 0.0); // e = -1076, at the bound
  EXPECT(rational(integer {3}, integer {1} << 1075).to_double() == 2 * std::numeric_limits<double>::denorm_min());
  EXPECT(rational(integer {1} << 1024, 1).to_double() == std::numeric_limits<double>::infinity());
  EXPECT(rational((integer {1} << 1025) - 1, 2).to_double() == std::numeric_limits<double>::infinity());
  EXPECT(rational::from_double(-0.0).is_zero());
  EXPECT(rational::from_double(1e300) == rational {integer::from_double(1e300)});
  EXPECT(rational::from_double(from_bits(1)) == two_to(-1074));
  EXPECT_THROWS((void)rational::from_double(std::numeric_limits<double>::infinity()), std::domain_error);
  EXPECT_THROWS((void)rational::from_double(std::numeric_limits<double>::quiet_NaN()), std::domain_error);
  // Round trips of every kind of double: normal, subnormal, either sign.
  algebraical::splitmix64 g {5};
  for (int k {0}; k < 2000; ++k) {
    std::uint64_t bits {g.next()};
    if (k % 4 == 0) {
      bits &= (std::uint64_t {1} << 52U) - 1;  // a subnormal
    }
    const double x {from_bits(bits)};
    if (!std::isfinite(x)) {
      continue;
    }
    EXPECT(rational::from_double(x).to_double() == x);
  }
  EXPECT_EQ(rational(1, 3).to_double(), 1.0 / 3.0);
  EXPECT_EQ(rational(-2, 3).to_double(), -2.0 / 3.0);
  EXPECT_EQ(rational {0}.to_double(), 0.0);
  // Ties to even: 1 + 2^-53 rounds down to 1, 1 + 3·2^-53 up to 1 + 2^-51; just past a tie rounds up.
  EXPECT_EQ((rational {1} + two_to(-53)).to_double(), 1.0);
  EXPECT_EQ((rational {1} + (rational {3} *two_to(-53))).to_double(), 1.0 + 0x1p-51);
  EXPECT_EQ((rational {1} + two_to(-53) + two_to(-200)).to_double(), 1.0 + 0x1p-52);
  // The subnormals: 2^-1075 ties to 0, 3·2^-1076 rounds to 2^-1074, 2^-1076 and below vanish.
  EXPECT_EQ(two_to(-1075).to_double(), 0.0);
  EXPECT_EQ((rational {3} *two_to(-1076)).to_double(), 0x1p-1074);
  EXPECT_EQ(two_to(-1076).to_double(), 0.0);
  EXPECT_EQ(two_to(-5000).to_double(), 0.0);
  EXPECT_EQ((rational {-1} *two_to(-1074)).to_double(), -0x1p-1074);
  EXPECT_EQ(rational(1, 3).to_double() > 0.0, true);
  EXPECT_EQ((two_to(-1022) / 3).to_double(), 0x1p-1022 / 3.0);
  // The top: the largest double, the tie above it (to infinity, its mantissa being odd), and beyond.
  const double largest {std::numeric_limits<double>::max()};
  EXPECT_EQ(rational::from_double(largest).to_double(), largest);
  EXPECT_EQ((two_to(1024) - two_to(970)).to_double(), std::numeric_limits<double>::infinity());
  EXPECT_EQ((two_to(1024) - two_to(971)).to_double(), largest);
  EXPECT_EQ(two_to(1024).to_double(), std::numeric_limits<double>::infinity());
  EXPECT_EQ((-two_to(5000)).to_double(), -std::numeric_limits<double>::infinity());
  EXPECT_EQ(rational(integer {"123456789012345678901234567890"}, 7).to_double(), 123456789012345678901234567890.0 / 7.0);
}

TEST(rational_value_arithmetic)
{
  const rational a {1, 6};
  const rational b {1, 10};
  EXPECT(a + b == rational(4, 15));                           // gcd of the denominators 2, gcd(t, g) 1
  EXPECT(a - a == 0);                                         // t = 0
  EXPECT(rational(1, 4) + rational(1, 4) == rational(1, 2));  // gcd(t, g) = 2
  EXPECT(rational(1, 3) + rational(1, 5) == rational(8, 15)); // coprime denominators
  EXPECT(rational(1, 3) - 1 == rational(-2, 3));
  EXPECT(rational(4, 9) * rational(3, 8) == rational(1, 6));
  EXPECT(rational(4, 9) * 0 == 0);
  EXPECT(0 * rational(4, 9) == 0);
  EXPECT(rational(4, 9) / rational(-2, 3) == rational(-2, 3));
  EXPECT(rational(4, 9) / 4 == rational(1, 9));
  EXPECT_THROWS((void)(rational(1, 2) / 0), std::domain_error);
  EXPECT_THROWS((void)reciprocal(rational {}), std::domain_error);
  EXPECT(reciprocal(rational(-2, 3)) == rational(-3, 2));
  EXPECT(-rational(2, 3) == rational(-2, 3));
  EXPECT(+rational(2, 3) == rational(2, 3));
  rational x {1, 2};
  x += rational(1, 3);
  EXPECT(x == rational(5, 6));
  x -= 1;
  EXPECT(x == rational(-1, 6));
  x *= rational(-3, 2);
  EXPECT(x == rational(1, 4));
  x /= rational(1, 8);
  EXPECT(x == 2);
  EXPECT_THROWS(x /= 0, std::domain_error);
  // Random sums and products against cross-multiplied references.
  algebraical::splitmix64 g {6};
  for (int k {0}; k < 300; ++k) {
    // Built from the built-in values, not by copying integers: GCC 14 warns, wrongly, on that inlined copy.
    const auto     pi {static_cast<std::int64_t>(g.next() >> 33U) - (std::int64_t {1} << 30)};
    const auto     qi {static_cast<std::int64_t>(1 + (g.next() >> 40U))};
    const auto     ri {static_cast<std::int64_t>(g.next() >> 33U) - (std::int64_t {1} << 30)};
    const auto     si {static_cast<std::int64_t>(1 + (g.next() >> 40U))};
    const rational u  {pi, qi};
    const rational v  {ri, si};
    const integer  p  {pi};
    const integer  q  {qi};
    const integer  r  {ri};
    const integer  s  {si};
    EXPECT(u + v == rational((p * s) + (r * q), q * s));
    EXPECT(u - v == rational((p * s) - (r * q), q * s));
    EXPECT(u * v == rational(p * r, q * s));
    EXPECT(algebraical::gcd(u.numerator(), u.denominator()) == 1);
  }
}

TEST(rational_value_order)
{
  EXPECT(rational(-1, 2) < rational(1, 3));
  EXPECT(rational(1, 3) > rational {});
  EXPECT(rational(1, 7) < rational(2, 7));
  EXPECT(rational(2, 7) < rational(1, 3));
  EXPECT(rational(-2, 7) > rational(-1, 3));
  EXPECT((rational(2, 4) <=> rational(1, 2)) == std::strong_ordering::equal);
  EXPECT(rational(1, 2) != rational(1, 3));
  EXPECT(rational(1, 2) != rational(2, 3));
  EXPECT(rational(3, 1) == 3);
  EXPECT(integer {3} == rational(6, 2));
}
