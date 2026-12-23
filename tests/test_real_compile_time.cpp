// The real layer during compilation: results checked by the compiler, one fact to each assertion.
#include <numbers>
#include <string>

#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  // A double variable, not the literal: on x87 (32-bit x86) a literal in an expression keeps a long double's
  // precision.
  constexpr double point_one {0.1};
  constexpr double cosh_one  {1.5430806348152437}; // cosh 1 to nearest

  // The special functions: Γ(5) = 4! exactly, erf of a small half (through Ziv's loop) and of 6 (settled as 1), erfc
  // of −6 (2).
  constexpr bool special_functions()
  {
    const bigfloat half {rational(1, 2)};
    return gamma(bigfloat {integer {5}}, 24) == bigfloat {integer {24}} &&
           erf(half, 8) == bigfloat {rational(133, 256)} && erf(bigfloat {integer {6}}, 24) == bigfloat {integer {1}} &&
           erfc(bigfloat {integer {-6}}, 24) == bigfloat {integer {2}};
  }

  // ln Γ at its exact cases (elsewhere its ln(2π) passes Clang's default million steps: -fconstexpr-steps raises it)
  // and ψ(64) to 8 bits, through Ziv's loop (alone: Clang counts the steps of one constant expression).
  constexpr bool log_gamma()
  {
    return lgamma(bigfloat {integer {1}}, 8).is_zero() && lgamma(bigfloat {integer {2}}, 8).is_zero() &&
           lgamma(bigfloat {integer {-3}}, 8).is_infinite();
  }

  constexpr bool digamma_value()
  {
    return digamma(bigfloat {integer {64}}, 8) == bigfloat {rational(133, 32)};
  }

  // The elementary functions to 53 bits: the doubles' π, ln 2 and e, and ln 2 again as a logarithm.
  constexpr bool constants()
  {
    return algebraical::real::pi() == bigfloat {std::numbers::pi} &&
           algebraical::real::log_two() == bigfloat {std::numbers::ln2};
  }

  constexpr bool exponential()
  {
    return exp(bigfloat {integer {1}}, 53) == bigfloat {std::numbers::e};
  }

  constexpr bool arctangent()
  {
    return atan(bigfloat {integer {1}}, 53) == bigfloat {std::numbers::pi / 4};
  }

  constexpr bool arcsine()
  {
    return asin(bigfloat {integer {1}}, 53) == bigfloat {std::numbers::pi / 2};
  }

  constexpr bool hyperbolic()
  {
    return tanh(bigfloat {integer {100}}, 53) == bigfloat {integer {1}} &&
           cosh(bigfloat {integer {1}}, 53) == bigfloat {cosh_one};
  }

  constexpr bool enclosure()
  {
    using algebraical::real::ball;
    const ball third {algebraical::rational(1, 3), 64};
    const ball one   {third * ball(integer {3}, 64)};
    return one.contains(bigfloat {integer {1}}) && !one.is_exact() &&
           exp(ball {bigfloat {integer {1}}}, 53).contains(bigfloat {std::numbers::e, 53});
  }

  constexpr bool logarithm()
  {
    return log(bigfloat {integer {2}}, 53) == bigfloat {std::numbers::ln2};
  }

  // 1/3 to 53 bits is the double's.
  constexpr bool third_mantissa()
  {
    const bigfloat third {bigfloat {integer {1}} / bigfloat {integer {3}}};
    return third.mantissa() == integer {6004799503160661} && third.exponent() == -54;
  }

  // ⌊√(2^129)⌋ and its remainder, two limbs each: the square root's kernel at 64 bits.
  constexpr bool root_kernel()
  {
    const algebraical::root_remainder root {algebraical::isqrt_rem(integer {2} << 128U)};
    const integer                     unit {integer {1} << 64U};
    return root.root == unit + integer {std::uint64_t {7640891576956012808U}} &&
           root.remainder == unit + integer {std::uint64_t {18031263587332419520U}};
  }

  // √2 to 64 bits, rounded down and up.
  constexpr bool root_down()
  {
    const bigfloat low {sqrt(bigfloat {integer {2}, 64}, 64, rounding_mode::toward_negative)};
    return low.mantissa() == integer {std::uint64_t {3260954456333195553U}} && low.exponent() == -61;
  }

  constexpr bool root_up()
  {
    const bigfloat high {sqrt(bigfloat {integer {2}, 64}, 64, rounding_mode::toward_positive)};
    return high.mantissa() == integer {std::uint64_t {13043817825332782213U}} && high.exponent() == -63;
  }

  // Their squares, to 64 bits, bracket 2: 2 − 2^−63 and 2 + 2^−62.
  constexpr bool squares()
  {
    const bigfloat low  {bigfloat::from_parts(integer {std::uint64_t {3260954456333195553U}}, -61, 64)};
    const bigfloat high {bigfloat::from_parts(integer {std::uint64_t {13043817825332782213U}}, -63, 64)};
    const bigfloat down {low * low};
    const bigfloat up   {high * high};
    return down.mantissa() == integer {std::uint64_t {18446744073709551615U}} && down.exponent() == -63 &&
           up.mantissa() == integer {std::uint64_t {9223372036854775809U}} && up.exponent() == -62;
  }

  constexpr bool order()
  {
    const bigfloat two  {integer {2}, 64};
    const bigfloat down {bigfloat::from_parts(integer {std::uint64_t {18446744073709551615U}}, -63, 64)};
    const bigfloat up   {bigfloat::from_parts(integer {std::uint64_t {9223372036854775809U}}, -62, 64)};
    return down < two && up > two && two > down && two < up;
  }

  // One unit apart.
  constexpr bool root_gap()
  {
    const bigfloat low  {bigfloat::from_parts(integer {std::uint64_t {3260954456333195553U}}, -61, 64)};
    const bigfloat high {bigfloat::from_parts(integer {std::uint64_t {13043817825332782213U}}, -63, 64)};
    return sub(high, low, 64) == bigfloat::from_parts(integer {1}, -63);
  }

  // Sums: of one sign, of two, past the cut (a sticky bit), and the integers' cancellation beneath.
  constexpr bool sum_same_sign()
  {
    return add(bigfloat {integer {3}}, bigfloat {integer {5}}, 53) == bigfloat {integer {8}};
  }

  constexpr bool sum_signs()
  {
    return add(bigfloat {integer {3}}, bigfloat {integer {-5}}, 53) == bigfloat {integer {-2}} &&
           add(bigfloat {integer {8}}, bigfloat {integer {-5}}, 53) == bigfloat {integer {3}};
  }

  constexpr bool sum_far()
  {
    return add(bigfloat {integer {1}}, bigfloat::from_parts(integer {1}, -200), 10, rounding_mode::toward_positive) ==
           bigfloat::from_parts(integer {513}, -9);
  }

  constexpr bool cancellation_integers()
  {
    const integer ma  {std::uint64_t {13043817825332782213U}};
    const integer mb  {integer {std::uint64_t {3260954456333195553U}} << 2U};
    integer       sum {ma};
    sum -= mb;
    integer negated   {-ma};
    negated += mb;
    return sum == integer {1} && negated == integer {-1};
  }

  constexpr bool cancellation_fields()
  {
    const bigfloat low  {bigfloat::from_parts(integer {std::uint64_t {3260954456333195553U}}, -61, 64)};
    const bigfloat high {bigfloat::from_parts(integer {std::uint64_t {13043817825332782213U}}, -63, 64)};
    const bigfloat gap  {sub(high, low, 64)};
    return gap.is_finite() && !gap.is_zero() && gap.mantissa() == integer {1} && gap.exponent() == -63;
  }

  constexpr bool equal_parts()
  {
    return bigfloat::from_parts(integer {1}, -63) == bigfloat::from_parts(integer {1}, -63, 64);
  }

  // The double 0.1, decoded exactly: 3602879701896397 · 2^−55.
  constexpr bool from_double()
  {
    const bigfloat tenth {point_one};
    return tenth.mantissa() == integer {3602879701896397} && tenth.exponent() == -55;
  }

  constexpr bool to_double()
  {
    return bigfloat {point_one}.to_double() == point_one;
  }

  constexpr bool decimal_read()
  {
    return bigfloat::from_string("0.1") == bigfloat {point_one};
  }

  constexpr bool decimal_read_exact()
  {
    return bigfloat::from_string("1.5") == bigfloat {rational(3, 2)};
  }

  constexpr bool decimal_written()
  {
    return bigfloat(rational(1, 3)).to_string(5) == std::string {"3.3333e-1"};
  }

  constexpr bool decimal_written_one()
  {
    return bigfloat {integer {1}}.to_string() == std::string {"1e0"};
  }

  constexpr bool specials()
  {
    return (bigfloat::infinity() - bigfloat::infinity()).is_nan() && bigfloat::zero(true).to_string() == "-0";
  }

  static_assert(special_functions());
  static_assert(log_gamma());
  static_assert(digamma_value());
  static_assert(constants());
  static_assert(exponential());
  static_assert(logarithm());
  static_assert(arctangent());
  static_assert(arcsine());
  static_assert(hyperbolic());
  static_assert(enclosure());
  static_assert(third_mantissa());
  static_assert(root_kernel());
  static_assert(root_down());
  static_assert(root_up());
  static_assert(squares());
  static_assert(order());
  static_assert(root_gap());
  static_assert(sum_same_sign());
  static_assert(sum_signs());
  static_assert(sum_far());
  static_assert(cancellation_integers());
  static_assert(cancellation_fields());
  static_assert(equal_parts());
  static_assert(from_double());
  static_assert(to_double());
  static_assert(decimal_read());
  static_assert(decimal_read_exact());
  static_assert(decimal_written());
  static_assert(decimal_written_one());
  static_assert(specials());
} // namespace

TEST(real_compile_time)
{
  EXPECT(special_functions());
  EXPECT(constants());
  EXPECT(exponential());
  EXPECT(logarithm());
  EXPECT(arctangent());
  EXPECT(arcsine());
  EXPECT(hyperbolic());
  EXPECT(enclosure());
  EXPECT(third_mantissa());
  EXPECT(root_kernel());
  EXPECT(root_down());
  EXPECT(root_up());
  EXPECT(squares());
  EXPECT(order());
  EXPECT(root_gap());
  EXPECT(sum_same_sign());
  EXPECT(sum_signs());
  EXPECT(sum_far());
  EXPECT(cancellation_integers());
  EXPECT(cancellation_fields());
  EXPECT(equal_parts());
  EXPECT(from_double());
  EXPECT(to_double());
  EXPECT(decimal_read());
  EXPECT(decimal_read_exact());
  EXPECT(decimal_written());
  EXPECT(decimal_written_one());
  EXPECT(specials());
}
