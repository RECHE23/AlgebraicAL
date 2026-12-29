// Intervals of two doubles: construction (exact doubles, subnormal ones widened, refused bounds), the outward moves
// at every operation, the whole line for a divisor holding 0 and for overflowing bounds, the square root of a bound
// left slightly negative, the conversions to and from balls and rationals, the compile-time evaluation, and a
// campaign that checks every operation of random intervals at their bounds against exact rationals. fuzz/real.py
// checks many more points.
#include <array>
#include <cfenv>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

#include <algebraical/core/random.hpp>
#include <algebraical/real/interval.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::interval;

  constexpr double infinity {std::numeric_limits<double>::infinity()};
  constexpr double least    {std::numeric_limits<double>::min()};
  constexpr double largest  {std::numeric_limits<double>::max()};

  // A value the compiler cannot see: Clang folds a condition made of constants, and coverage needs the run.
  double opaque(double x)
  {
    volatile double hidden {x};
    return hidden;
  }

#if defined(__x86_64__) || defined(_M_X64)
  // The processor's modes: flush-to-zero with denormals-are-zero, then each alone.
  constexpr std::array<unsigned int, 3> flush_modes {0x8040U, 0x8000U, 0x0040U};

  unsigned int control()
  {
    return _mm_getcsr();
  }

  void set_control(unsigned int word)
  {
    _mm_setcsr(word);
  }

#define ALGEBRAICAL_TEST_FLUSH 1
#elif defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
  // One bit flushes both the results and the operands.
  constexpr std::array<std::uint64_t, 1> flush_modes {std::uint64_t {1} << 24U};

  std::uint64_t control()
  {
    std::uint64_t word {0};
    asm volatile ("mrs %0, fpcr" : "=r" (word));
    return word;
  }

  void set_control(std::uint64_t word)
  {
    asm volatile ("msr fpcr, %0" : : "r" (word));
  }

#define ALGEBRAICAL_TEST_FLUSH 1
#endif

  rational exact(double x)
  {
    return rational::from_double(x);
  }

  // Whether the interval holds the rational: its bounds compared exactly, an infinite bound holding everything.
  bool holds(const interval& x,
             const rational& q)
  {
    return (x.lower() == -infinity || exact(x.lower()) <= q) && (x.upper() == infinity || q <= exact(x.upper()));
  }

  // A random double: a sign, 53 random bits and an exponent in [-span, span]; now and then 0, a power of two or a
  // number near 1.
  double draw(algebraical::splitmix64& random,
              int                      span)
  {
    const std::uint64_t word {random.next()};
    const auto          kind {word % 8};
    if (kind == 0) {
      return 0.0;
    }
    const double sign {(word >> 8U) % 2 == 0 ? 1.0 : -1.0};
    if (kind == 1) {
      return sign * bigfloat::from_parts(integer {1}, static_cast<std::int64_t>(random.next() % 41) - 20, 1).to_double();
    }
    if (kind == 2) {
      return sign * (1.0 + (static_cast<double>(random.next() >> 11U) * 0x1p-80));
    }
    const auto mantissa {static_cast<std::int64_t>(random.next() >> 11U)};
    const auto exponent {static_cast<std::int64_t>(random.next() % static_cast<std::uint64_t>((2 * span) + 1)) - span - 52};
    return sign * bigfloat::from_parts(integer {mantissa}, exponent, 53).to_double();
  }

  interval random_interval(algebraical::splitmix64& random,
                           int                      span)
  {
    const double a {draw(random, span)};
    const double b {random.next() % 3 == 0 ? a : draw(random, span)};
    return a < b ? interval(a, b) : interval(b, a);
  }
} // namespace

// Evaluated by the compiler: the bounds of 1/3 and of √2 hold the values, the sum of exact doubles moved outward.
static_assert((interval {1.0} + interval {2.0}).contains(3.0));
static_assert((interval {1.0} / interval {3.0}).lower() < 1.0 / 3.0 && 1.0 / 3.0 < (interval {1.0} / interval {3.0}).upper());
static_assert(sqrt(interval {2.0}).lower() * sqrt(interval {2.0}).lower() < 2.0);
static_assert(sqrt(interval {2.0}).upper() * sqrt(interval {2.0}).upper() > 2.0);
static_assert((interval {1.0} / interval(-1.0, 1.0)).is_entire());
static_assert(square(interval(-2.0, 3.0)).lower() == 0.0);

TEST(real_interval_construction)
{
  const interval zero  {};
  EXPECT(zero.lower() == 0.0 && zero.upper() == 0.0 && zero.contains_zero());
  const interval third {opaque(0.25)};
  EXPECT(third.lower() == 0.25 && third.upper() == 0.25 && third.width() == 0.0);
  // A subnormal double widened to a normal bound, so that a denormals-are-zero mode cannot misread it.
  const interval tiny          {opaque(least / 4)};
  EXPECT(tiny.lower() == 0.0 && tiny.upper() == least);
  const interval negative_tiny {opaque(-least / 4)};
  EXPECT(negative_tiny.lower() == -least && negative_tiny.upper() == 0.0);
  const interval bounds        {opaque(-least / 8), opaque(least / 8)};
  EXPECT(bounds.lower() == -least && bounds.upper() == least);
  EXPECT_THROWS(static_cast<void>(interval {opaque(infinity)}), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval {opaque(std::numeric_limits<double>::quiet_NaN())}), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval(opaque(2.0), opaque(1.0))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval(opaque(infinity), opaque(infinity))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval(opaque(-infinity), opaque(-infinity))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval(opaque(std::numeric_limits<double>::quiet_NaN()), opaque(1.0))),
                std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(interval(opaque(1.0), opaque(std::numeric_limits<double>::quiet_NaN()))),
                std::invalid_argument);
  EXPECT(interval(opaque(-infinity), opaque(infinity)).is_entire() && interval::entire().is_entire());
  EXPECT(!interval(opaque(1.0), opaque(infinity)).is_entire() && !interval(opaque(-infinity), opaque(1.0)).is_entire());
  EXPECT(interval(opaque(1.0), opaque(2.0)).contains(1.5) && !interval(opaque(1.0), opaque(2.0)).contains(2.5));
  EXPECT(!interval(opaque(1.0), opaque(2.0)).contains(0.5) && !interval(opaque(1.0), opaque(2.0)).contains_zero());
  EXPECT(!interval(opaque(-2.0), opaque(-1.0)).contains_zero());
  EXPECT(interval(opaque(-3.0), opaque(2.0)).magnitude() == 3.0 && interval(opaque(-1.0), opaque(2.0)).magnitude() == 2.0);
  EXPECT(!algebraical::real::subnormals_flushed());
}

TEST(real_interval_arithmetic)
{
  const interval one   {opaque(1.0)};
  const interval three {opaque(3.0)};
  // Exact operands, rounded results: each bound one ulp out.
  const interval third {one / three};
  EXPECT(holds(third, rational(integer {1}, integer {3})) && third.width() > 0.0);
  EXPECT(third.width() < 1e-15);
  const interval sum {one + three};
  EXPECT(sum.lower() < 4.0 && sum.upper() > 4.0 && sum.width() < 1e-14);
  // A term 0 is exact.
  EXPECT(one + interval {} == one && interval {} + three == three);
  EXPECT(three - interval {} == three);
  EXPECT(-interval(opaque(1.0), opaque(2.0)) == interval(-2.0, -1.0));
  // A factor 0 gives 0 exactly, ∞ · 0 included.
  EXPECT(interval {} *interval(opaque(1.0), opaque(infinity)) == interval {});
  const interval spread {interval(opaque(-2.0), opaque(3.0)) * interval(opaque(-5.0), opaque(7.0))};
  EXPECT(holds(spread, rational {integer {-15}}) && holds(spread, rational {integer {21}}) && spread.upper() < 22.0);
  // The overflow: an infinite bound, the lower one the largest double.
  const interval huge             {interval {opaque(largest)} + interval {opaque(largest)}};
  EXPECT(huge.lower() == largest && huge.upper() == infinity);
  const interval product          {interval {opaque(largest)} *interval {opaque(2.0)}};
  EXPECT(product.lower() == largest && product.upper() == infinity);
  const interval negative_product {interval {opaque(-largest)} *interval {opaque(2.0)}};
  EXPECT(negative_product.lower() == -infinity && negative_product.upper() == -largest);
  // The underflow: a product or a difference below 2^−1022 bounded by 0 and ±2^−1022.
  const interval underflow          {interval {opaque(least)} *interval {opaque(0.25)}};
  EXPECT(underflow.lower() == 0.0 && underflow.upper() == least);
  const interval negative_underflow {interval {opaque(-least)} *interval {opaque(0x1p-60)}};
  EXPECT(negative_underflow.lower() == -least && negative_underflow.upper() == least); // the zero's sign not trusted
  const interval cancel             {interval {opaque(least * 1.5)} - interval {opaque(least)}};
  EXPECT(cancel.lower() == 0.0 && cancel.upper() == least);
  // Division: by an interval holding 0, the whole line; two infinite bounds left out.
  EXPECT((one / interval(opaque(-1.0), opaque(1.0))).is_entire() && (one / interval {}).is_entire());
  const interval unbounded {interval(opaque(1.0), opaque(infinity)) / interval(opaque(1.0), opaque(infinity))};
  EXPECT(unbounded.lower() <= 0.0 && unbounded.upper() == infinity && unbounded.lower() >= -least);
  EXPECT(interval {} / three == interval {});
  const interval negative {interval(opaque(-infinity), opaque(-1.0)) / interval(opaque(1.0), opaque(infinity))};
  EXPECT(negative.lower() == -infinity && negative.upper() <= least && holds(negative, rational {integer {-1}}));
  EXPECT((interval::entire() + one).is_entire() && (interval::entire() * three).is_entire());
  EXPECT((interval::entire() - one).is_entire());
}

TEST(real_interval_functions)
{
  // The square root: a lower bound left slightly negative taken as 0; a negative interval refused.
  const interval root {sqrt(interval(opaque(-1e-300), opaque(4.0)))};
  EXPECT(root.lower() == 0.0 && root.upper() > 2.0 && root.upper() < 2.0 + 1e-15);
  const interval two  {sqrt(interval {opaque(2.0)})};
  EXPECT(exact(two.lower()) * exact(two.lower()) < rational {integer {2}});
  EXPECT(exact(two.upper()) * exact(two.upper()) > rational {integer {2}});
  EXPECT(sqrt(interval {}) == interval {});
  EXPECT(sqrt(interval(opaque(-1.0), opaque(0.0))) == interval {});
  EXPECT(sqrt(interval(opaque(4.0), opaque(infinity))).upper() == infinity);
  EXPECT_THROWS(static_cast<void>(sqrt(interval(opaque(-2.0), opaque(-1.0)))), std::domain_error);
  // The square: its lower bound at least 0, and 0 when the interval holds 0; tighter than x · x.
  EXPECT(square(interval(opaque(-2.0), opaque(3.0))).lower() == 0.0);
  EXPECT(square(interval(opaque(-2.0), opaque(3.0))).upper() > 9.0);
  EXPECT((interval(opaque(-2.0), opaque(3.0)) * interval(opaque(-2.0), opaque(3.0))).lower() < -6.0);
  const interval squared {square(interval(opaque(-3.0), opaque(-2.0)))};
  EXPECT(squared.lower() < 4.0 && squared.lower() > 3.9 && squared.upper() > 9.0);
  EXPECT(square(interval(opaque(2.0), opaque(3.0))).lower() > 3.9);
  EXPECT(square(interval {opaque(0x1p-600)}).lower() == 0.0 && square(interval {opaque(0x1p-600)}).upper() == least);
  EXPECT(square(interval {}) == interval {});
  // The absolute value and the hull, exact.
  EXPECT(abs(interval(opaque(-3.0), opaque(2.0))) == interval(0.0, 3.0));
  EXPECT(abs(interval(opaque(-3.0), opaque(-2.0))) == interval(2.0, 3.0));
  EXPECT(abs(interval(opaque(2.0), opaque(3.0))) == interval(2.0, 3.0));
  EXPECT(hull(interval {opaque(1.0)}, interval {opaque(-2.0)}) == interval(-2.0, 1.0));
  EXPECT(hull(interval {opaque(-2.0)}, interval {opaque(1.0)}) == interval(-2.0, 1.0));
}

TEST(real_interval_conversions)
{
  // A rational: exact when it is a double, else one ulp each way; a subnormal one widened; an overflowing one
  // unbounded.
  EXPECT(interval::enclosing(rational(integer {3}, integer {4})) == interval(0.75, 0.75));
  const interval third {interval::enclosing(rational(integer {1}, integer {3}))};
  EXPECT(holds(third, rational(integer {1}, integer {3})) && third.width() < 2e-16);
  const interval tiny  {interval::enclosing(exact(least) / rational {integer {1024}})};
  EXPECT(tiny.lower() == 0.0 && tiny.upper() == least);
  const interval huge  {interval::enclosing(exact(largest) * rational {integer {4}})};
  EXPECT(huge.lower() == largest && huge.upper() == infinity);
  // A ball: its ends rounded outward; exact ends kept; an indeterminate ball the whole line.
  const ball     b          {bigfloat {integer {5}}, bigfloat {0.5}};
  EXPECT(interval::enclosing(b) == interval(4.5, 5.5));
  const ball     third_ball {rational(integer {1}, integer {3}), 200};
  const interval from_ball  {interval::enclosing(third_ball)};
  EXPECT(holds(from_ball, rational(integer {1}, integer {3})) && from_ball.width() < 1e-15);
  EXPECT(interval::enclosing(ball {bigfloat {integer {0}}}) == interval {});
  EXPECT(interval::enclosing(ball::indeterminate(64)).is_entire());
  // A ball beyond the double range: its ends outward, to the least normal or the largest double and past it.
  const interval below_range {interval::enclosing(ball {bigfloat::from_parts(integer {3}, -1060, 2), bigfloat {}})};
  EXPECT(below_range.lower() == 0.0 && below_range.upper() == least);
  const interval vanishing   {interval::enclosing(ball {bigfloat::from_parts(integer {3}, -1090, 2), bigfloat {}})};
  EXPECT(vanishing.lower() == -least && vanishing.upper() == least); // the double 0: its sign not trusted
  const interval above_range {interval::enclosing(ball {bigfloat::from_parts(integer {3}, 1100, 2), bigfloat {}})};
  EXPECT(above_range.lower() == largest && above_range.upper() == infinity);
  // To a ball: holding both bounds; an infinite bound indeterminate.
  const ball back {interval(opaque(1.0), opaque(2.0)).to_ball()};
  EXPECT(back.contains(bigfloat {1.0}) && back.contains(bigfloat {2.0}) && back.contains(bigfloat {1.5}));
  const ball wide {interval(opaque(-0x1p-1000), opaque(0x1p1000)).to_ball(64)};
  EXPECT(wide.contains(bigfloat {-0x1p-1000}) && wide.contains(bigfloat {0x1p1000}));
  EXPECT(!interval(opaque(1.0), opaque(infinity)).to_ball().is_finite());
  // A midpoint of 2 bits, rounded away from the middle: the radius to the farther bound.
  const ball coarse {interval(opaque(1.0), opaque(1.5)).to_ball(2)};
  EXPECT(coarse.contains(bigfloat {1.0}) && coarse.contains(bigfloat {1.5}));
  const ball other  {interval(opaque(1.0), opaque(1.75)).to_ball(2)};
  EXPECT(other.contains(bigfloat {1.0}) && other.contains(bigfloat {1.75}));
  EXPECT(!interval(opaque(-infinity), opaque(1.0)).to_ball().is_finite());
}

TEST(real_interval_campaign)
{
  // Random intervals over a wide range of exponents, every operation checked at the bounds of its operands (the
  // extremes of + − × ÷ and of the square and the root lie there) against exact rationals.
  algebraical::splitmix64 random  {20261229};
  std::size_t             checked {0};
  for (int round {0}; round < 4000; ++round) {
    const int      span       {round % 2 == 0 ? 30 : 1020};
    const interval x          {random_interval(random, span)};
    const interval y          {random_interval(random, span)};
    const interval sum        {x + y};
    const interval difference {x - y};
    const interval product    {x * y};
    const interval quotient   {x / y};
    const interval squared    {square(x)};
    for (const double a : {x.lower(), x.upper()}) {
      for (const double b : {y.lower(), y.upper()}) {
        EXPECT(holds(sum, exact(a) + exact(b)));
        EXPECT(holds(difference, exact(a) - exact(b)));
        EXPECT(holds(product, exact(a) * exact(b)));
        if (!y.contains_zero()) {
          EXPECT(holds(quotient, exact(a) / exact(b)));
        }
        checked += 4;
      }
      EXPECT(holds(squared, exact(a) * exact(a)));
      EXPECT(squared.lower() >= 0.0);
      if (a >= 0) {
        const interval root {sqrt(x)};
        EXPECT(root.lower() >= 0.0);
        EXPECT(root.lower() == 0.0 || exact(root.lower()) * exact(root.lower()) <= exact(a));
        EXPECT(root.upper() == infinity || exact(a) <= exact(root.upper()) * exact(root.upper()));
      }
    }
  }
  EXPECT(checked == 64000);
}

TEST(real_interval_enclosing_below_the_normal_range)
{
  // Just below 2^-1022, a value of more bits than a subnormal double holds rounds to 2^-1022, normal but on the wrong
  // side of it.
  const rational unit  {integer {1}, integer {1} << 1076U};
  const rational value {exact(least) - unit};
  const ball     low   {bigfloat {value, 60}, bigfloat {}};
  const ball     high  {bigfloat {-value, 60}, bigfloat {}};
  EXPECT(low.midpoint().to_double() == least); // the nearest double
  EXPECT(interval::enclosing(low) == interval(opaque(0.0), opaque(least)));
  EXPECT(interval::enclosing(high) == interval(opaque(-least), opaque(0.0)));
  EXPECT(!(interval {opaque(1.0)} == interval {opaque(2.0)}) && !(interval(opaque(1.0), opaque(2.0)) == interval {opaque(1.0)}));
  // From the other side, the normal bound is kept.
  EXPECT(interval::enclosing(ball {bigfloat {opaque(least)}, bigfloat {}}) == interval {opaque(least)});
}

TEST(real_interval_root_of_the_largest)
{
  // Rounded down or toward zero, no square passes the largest double: the search for a root above must still end.
  const int saved {std::fegetround()};
  for (const int mode : {FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO}) {
    EXPECT(std::fesetround(mode) == 0);
    for (const double x : {largest, largest / 2, 1.0}) {
      const interval root  {sqrt(interval(opaque(1.0), opaque(x)))};
      const interval alone {sqrt(interval {opaque(x)})};
      const double   low   {opaque(alone.lower())};
      const double   high  {opaque(root.upper())};
      static_cast<void>(std::fesetround(saved));
      EXPECT(exact(low) * exact(low) <= exact(x) && exact(x) <= exact(high) * exact(high));
      EXPECT(high <= low * (1 + 0x1p-49)); // tight, not only right
      static_cast<void>(std::fesetround(mode));
    }
  }
  static_cast<void>(std::fesetround(saved));
}

TEST(real_interval_contains_a_subnormal)
{
  for (const double tiny : {opaque(std::numeric_limits<double>::denorm_min()), opaque(least / 2)}) {
    EXPECT(!interval {}.contains(tiny) && !interval {}.contains(-tiny));
    EXPECT(interval(opaque(0.0), opaque(least)).contains(tiny) && !interval(opaque(0.0), opaque(least)).contains(-tiny));
    EXPECT(interval(opaque(-least), opaque(0.0)).contains(-tiny) && !interval(opaque(-least), opaque(0.0)).contains(tiny));
    EXPECT(!interval {opaque(1.0)}.contains(tiny) && !interval {opaque(-1.0)}.contains(-tiny));
    EXPECT(!interval {opaque(-1.0)}.contains(tiny) && !interval {opaque(1.0)}.contains(-tiny));
  }
}

TEST(real_interval_flushed)
{
  // The processor's flush-to-zero and denormals-are-zero modes, as a library built with -ffast-math sets them: the
  // bounds stay right (looser near 0), and subnormals_flushed tells. Where the modes cannot be set, nothing to do.
#if defined(__x86_64__) || defined(_M_X64)
  // The subnormal operands made before the modes are set, which would flush them.
  const double       quarter            {opaque(least / 4)};
  const double       negative_quarter   {opaque(-least / 4)};
  const double       half_more          {opaque(least * 1.5)};
  const unsigned int saved              {_mm_getcsr()};
  _mm_setcsr(saved | 0x8040U);
  const bool              flushed       {algebraical::real::subnormals_flushed()};
  const interval          tiny          {quarter};
  const interval          negative_tiny {negative_quarter};
  const interval          underflow     {interval {opaque(least)} *interval {opaque(0.25)}};
  const interval          cancel        {interval {half_more} - interval {opaque(least)}};
  const interval          rational_tiny {interval::enclosing(exact(least) / rational(integer {1024}))};
  algebraical::splitmix64 random        {7};
  std::size_t             wrong         {0};
  for (int round {0}; round < 2000; ++round) {
    const interval x        {random_interval(random, 1020)};
    const interval y        {random_interval(random, 1020)};
    const interval product  {x * y};
    const interval sum      {x + y};
    const interval quotient {x / y};
    for (const double a : {x.lower(), x.upper()}) {
      for (const double b : {y.lower(), y.upper()}) {
        wrong += holds(product, exact(a) * exact(b)) ? 0U : 1U;
        wrong += holds(sum, exact(a) + exact(b)) ? 0U : 1U;
        wrong += y.contains_zero() || holds(quotient, exact(a) / exact(b)) ? 0U : 1U;
      }
    }
  }
  _mm_setcsr(saved | 0x0040U); // denormals-are-zero alone
  const bool denormals {algebraical::real::subnormals_flushed()};
  _mm_setcsr(saved);
  EXPECT(flushed && denormals && wrong == 0);
  EXPECT(tiny.lower() == 0.0 && tiny.upper() == least);
  EXPECT(negative_tiny.lower() == -least && negative_tiny.upper() == 0.0);
  EXPECT(holds(underflow, exact(least) / rational(integer {4})) && underflow.upper() == least);
  EXPECT(holds(cancel, exact(least) / rational(integer {2})) && cancel.upper() == least);
  EXPECT(holds(rational_tiny, exact(least) / rational(integer {1024})));
#endif
}

TEST(real_interval_flushed_enclosing)
{
  // Under each flushing mode, the rationals and the balls of 53 bits from 2^-1022 to 2^-960, whose last place is itself
  // subnormal below 2^-970, stay enclosed as tightly; a subnormal double lies in no interval that stops at 0.
#if defined(ALGEBRAICAL_TEST_FLUSH)
  const double tiny  {opaque(std::numeric_limits<double>::denorm_min())};
  const auto   saved {control()};
  for (const auto mode : flush_modes) {
    algebraical::splitmix64 random {11};
    std::size_t             wrong  {0};
    std::size_t             wide   {0};
    set_control(saved | mode);
    const bool inside              {interval {}.contains(tiny) || !interval(0.0, least).contains(tiny)};
    for (int exponent {-1022}; exponent <= -960; ++exponent) {
      for (int round {0}; round < 8; ++round) {
        // 1.f of 53 bits times 2^exponent, exactly a double; a third of its last place more is not one.
        const integer  mantissa {static_cast<std::int64_t>((random.next() >> 12U) | (std::uint64_t {1} << 52U))};
        const integer  scale    {integer {1} << static_cast<std::size_t>(52 - exponent)};
        const integer  sign     {round % 2 == 0 ? 1 : -1};
        const rational whole    {sign * mantissa, scale};
        const rational between  {sign * ((mantissa * integer {3}) + integer {1}), scale * integer {3}};
        const interval same     {interval::enclosing(whole)};
        const interval around   {interval::enclosing(between)};
        const interval of_ball  {interval::enclosing(ball {bigfloat {whole, 53}, bigfloat {}})};
        wrong += holds(same, whole) && holds(around, between) && holds(of_ball, whole) ? 0U : 1U;
        wide  += same.lower() == same.upper() && of_ball == same ? 0U : 1U;
      }
    }
    set_control(saved);
    EXPECT(!inside);
    EXPECT(wrong == 0);
    EXPECT(wide == 0);
  }
#endif
}
