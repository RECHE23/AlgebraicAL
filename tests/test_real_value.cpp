// The binary floating-point numbers: the four operations, the square root, the roundings to a precision and to an
// integer, against an exact reference written here (the exact rational result, rounded by the definition of each
// mode) on random operands of every size; the special values of IEEE 754 (NaN, the infinities, the signed zeros) in
// every operation; ties, exact results, sums of operands far apart, exact cancellations; the conversions from and to
// integers, rationals, doubles (subnormal, overflowing on rounding) and decimal text (exact, and through Ziv's loop
// far out), the comparisons, and the errors: precisions out of range, exponents past ±2^61, malformed text.
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  constexpr rounding_mode modes[] {rounding_mode::nearest_even,    rounding_mode::nearest_away,
                                   rounding_mode::toward_zero,     rounding_mode::toward_positive,
                                   rounding_mode::toward_negative, rounding_mode::away_from_zero};

  rational power_of_two(std::int64_t e)
  {
    const integer unit {integer {1} << static_cast<std::size_t>(e < 0 ? -e : e)};
    return e < 0 ? rational(integer {1}, unit) : rational {unit};
  }

  // ⌊x⌋ of a positive rational.
  integer floor_of(const rational& x)
  {
    return x.numerator() / x.denominator();
  }

  bool reference_carry(rounding_mode   mode,
                       bool            negative,
                       const integer&  kept,
                       const rational& dropped)
  {
    const rational half {integer {1}, integer {2}};
    switch (mode) {
      case rounding_mode::nearest_even:
        return dropped > half || (dropped == half && kept.is_odd());
      case rounding_mode::nearest_away:
        return dropped >= half;
      case rounding_mode::toward_zero:
        return false;
      case rounding_mode::toward_positive:
        return !dropped.is_zero() && !negative;
      case rounding_mode::toward_negative:
        return !dropped.is_zero() && negative;
      default:
        return !dropped.is_zero();
    }
  }

  // The exact value q, nonzero, rounded to p bits by the definition of the mode.
  rational reference(const rational& q,
                     std::size_t     p,
                     rounding_mode   mode)
  {
    const bool     negative {q.sign() < 0};
    const rational a        {negative ? -q : q};
    auto           t        {static_cast<std::int64_t>(a.numerator().bit_length()) -
                             static_cast<std::int64_t>(a.denominator().bit_length())};
    if (a < power_of_two(t)) {
      --t;
    }
    const std::int64_t lowest {t - static_cast<std::int64_t>(p) + 1};
    const rational     scaled {a / power_of_two(lowest)};
    integer            kept   {floor_of(scaled)};
    if (reference_carry(mode, negative, kept, scaled - rational {kept})) {
      ++kept;
    }
    const rational out {rational {kept} *power_of_two(lowest)};
    return negative ? -out : out;
  }

  // A random finite nonzero value of up to `bits` bits, its exponent in [−span, span].
  bigfloat random_value(algebraical::splitmix64& rng,
                        std::size_t              bits,
                        std::int64_t             span)
  {
    const std::size_t length {1 + static_cast<std::size_t>(rng.below(bits))};
    integer           m      {1};
    while (m.bit_length() < length) {
      m = (m << 1U) + integer {rng.below(2)};
    }
    const auto e {static_cast<std::int64_t>(rng.below(static_cast<std::uint64_t>(2 * span) + 1)) - span};
    return bigfloat::from_parts(rng.below(2) == 0 ? m : -m, e, length);
  }

  // A value the compiler cannot see: Clang folds a condition made of constants, and coverage needs the run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  std::size_t random_precision(algebraical::splitmix64& rng)
  {
    constexpr std::size_t choices[] {1, 2, 3, 7, 24, 53, 64, 113, 200};
    return choices[rng.below(9)];
  }

  rounding_mode random_mode(algebraical::splitmix64& rng)
  {
    return modes[rng.below(6)];
  }
} // namespace

TEST(real_value_arithmetic)
{
  algebraical::splitmix64 rng {71};
  for (int trial {0}; trial < 600; ++trial) {
    const std::size_t   p    {random_precision(rng)};
    const rounding_mode mode {random_mode(rng)};
    const bigfloat      x    {random_value(rng, 150, 200)};
    bigfloat            y    {random_value(rng, 150, 200)};
    if (trial % 5 == 0) { // far below x: its bits only as a sticky one
      y = bigfloat::from_parts(y.mantissa(), x.exponent() - 400 - static_cast<std::int64_t>(rng.below(600)), y.precision());
    }
    const rational qx  {x.to_rational()};
    const rational qy  {y.to_rational()};
    const rational sum {qx + qy};
    if (!sum.is_zero()) {
      EXPECT(add(x, y, p, mode).to_rational() == reference(sum, p, mode));
      EXPECT(sub(y, -x, p, mode).to_rational() == reference(sum, p, mode));
    }
    EXPECT(mul(x, y, p, mode).to_rational() == reference(qx * qy, p, mode));
    EXPECT(div(x, y, p, mode).to_rational() == reference(qx / qy, p, mode));
    EXPECT(round(x, p, mode).to_rational() == reference(qx, p, mode));
    // The square root: s = √|x| rounded lies on the side of √|x| the mode says, within a unit (half a unit to
    // nearest), u the unit above s and d the one below (half of u at a power of two).
    const bigfloat     s    {sqrt(x < bigfloat {} ? -x : x, p, mode)};
    const rational     a    {qx.sign() < 0 ? -qx : qx};
    const rational     q    {s.to_rational()};
    const std::int64_t unit {s.exponent() + static_cast<std::int64_t>(s.mantissa().bit_length()) -
                             static_cast<std::int64_t>(p)};
    const rational     u    {power_of_two(unit)};
    const rational     d    {s.mantissa() == integer {1} ? power_of_two(unit - 1) : u};
    const rational     two  {2};
    if (mode == rounding_mode::toward_zero || mode == rounding_mode::toward_negative) {
      EXPECT(q * q <= a && (q + u) * (q + u) > a);
    }
    else if (mode == rounding_mode::toward_positive || mode == rounding_mode::away_from_zero) {
      EXPECT(q * q >= a && (q - d) * (q - d) < a);
    }
    else {
      EXPECT((q - d / two) * (q - d / two) <= a && (q + u / two) * (q + u / two) >= a);
    }
  }
  // Exact results, and ties of every mode: 1 + 2^−p is half a unit past 1 at p bits.
  for (const rounding_mode mode : modes) {
    for (const std::size_t p : {std::size_t {1}, std::size_t {4}, std::size_t {53}}) {
      const bigfloat one  {integer {1}, p};
      const bigfloat tie  {bigfloat::from_parts(integer {1}, -static_cast<std::int64_t>(p), 1)};
      const rational sum  {rational {1} + power_of_two(-static_cast<std::int64_t>(p))};
      EXPECT(add(one, tie, p, mode).to_rational() == reference(sum, p, mode));
      EXPECT(add(-one, -tie, p, mode).to_rational() == reference(-sum, p, mode));
      EXPECT(sqrt(bigfloat {integer {4}}, p, mode) == bigfloat {integer {2}});
      EXPECT(mul(bigfloat {integer {3}}, bigfloat {integer {5}}, 8, mode) == bigfloat {integer {15}});
    }
  }
  // Exact cancellation: +0, but −0 toward −∞.
  const bigfloat a {integer {7}};
  EXPECT(add(a, -a, 53).is_zero() && !add(a, -a, 53).is_negative());
  EXPECT(add(a, -a, 53, rounding_mode::toward_negative).is_negative());
  EXPECT((a - a).is_zero());
  EXPECT(a + a == bigfloat {integer {14}} && a * a == bigfloat {integer {49}} && a / a == bigfloat {integer {1}});
  // An operand so far below that it is entirely past the cut.
  const bigfloat tiny {bigfloat::from_parts(integer {5}, -10000, 3)};
  EXPECT(add(a, tiny, 10, rounding_mode::toward_positive) == bigfloat::from_parts(integer {897}, -7, 10));
  EXPECT(add(a, -tiny, 10, rounding_mode::toward_negative) == bigfloat::from_parts(integer {895}, -7, 10));
  EXPECT(add(tiny, a, 10) == a);
  // A deep cancellation: 1 − (1 − 437 · 2^−243), b longer than the precision and next to a, is exact, b's low bits
  // the whole result (they were once taken for a sticky bit).
  const bigfloat one  {integer {1}};
  const bigfloat near {sub(one, bigfloat::from_parts(integer {437}, -243, 9), 243)};
  for (const rounding_mode mode : modes) {
    EXPECT(sub(one, near, 224, mode) == bigfloat::from_parts(integer {437}, -243, 9));
    EXPECT(add(-near, one, 9, mode) == bigfloat::from_parts(integer {437}, -243, 9));
  }
}

TEST(real_value_specials)
{
  const std::size_t p    {opaque(53)};
  const bigfloat    nan  {bigfloat::nan(p)};
  const bigfloat    pinf {bigfloat::infinity(false, p)};
  const bigfloat    ninf {bigfloat::infinity(true, p)};
  const bigfloat    pz   {bigfloat::zero(false, p)};
  const bigfloat    nz   {bigfloat::zero(true, p)};
  const bigfloat    one  {integer {1}, p};
  const bigfloat    two  {integer {-2}, p};
  EXPECT(nan.is_nan() && !nan.is_finite() && !nan.is_infinite() && !nan.is_zero());
  EXPECT(pinf.is_infinite() && !pinf.is_finite() && ninf.is_negative() && !pinf.is_negative());
  EXPECT(pz.is_zero() && pz.is_finite() && nz.is_negative() && one.is_finite() && !one.is_zero());
  EXPECT(one.mantissa() == integer {1} && two.mantissa() == integer {-1} && two.exponent() == 1);
  EXPECT(pinf.mantissa().is_zero() && pinf.exponent() == 0);
  // Sums.
  EXPECT(add(nan, one, p).is_nan() && add(one, nan, p).is_nan() && add(pinf, ninf, p).is_nan());
  EXPECT(add(pinf, pinf, p) == pinf && add(pinf, one, p) == pinf && add(one, ninf, p) == ninf);
  EXPECT(add(pz, pz, p).is_zero() && !add(pz, pz, p).is_negative());
  EXPECT(add(nz, nz, p).is_negative() && !add(pz, nz, p).is_negative());
  EXPECT(add(pz, nz, p, rounding_mode::toward_negative).is_negative());
  EXPECT(add(pz, two, p) == two && add(one, nz, p) == one);
  EXPECT(add(pz, bigfloat(integer {7}, p), 2) == bigfloat(integer {8}, p));
  // Products.
  EXPECT(mul(nan, one, p).is_nan() && mul(one, nan, p).is_nan() && mul(pinf, pz, p).is_nan() &&
         mul(nz, ninf, p).is_nan());
  EXPECT(mul(pinf, two, p) == ninf && mul(two, ninf, p) == pinf);
  EXPECT(mul(pz, two, p).is_negative() && mul(two, nz, p).is_zero() && !mul(two, nz, p).is_negative());
  // Quotients.
  EXPECT(div(nan, one, p).is_nan() && div(one, nan, p).is_nan() && div(pinf, ninf, p).is_nan() &&
         div(pz, nz, p).is_nan());
  EXPECT(div(pinf, two, p) == ninf && div(two, pz, p) == ninf && div(one, nz, p) == ninf);
  EXPECT(div(pz, two, p).is_negative() && div(two, ninf, p).is_zero() && !div(two, ninf, p).is_negative());
  // Square roots.
  EXPECT(sqrt(nan, p).is_nan() && sqrt(two, p).is_nan() && sqrt(ninf, p).is_nan() && !sqrt(two, p).is_negative());
  EXPECT(sqrt(pinf, p) == pinf && sqrt(nz, p).is_negative() && sqrt(nz, p).is_zero() && sqrt(pz, p).is_zero());
  EXPECT(sqrt(bigfloat::from_parts(integer {1}, 1, 1), 300) == sqrt(bigfloat(integer {2}, p), 300));
  EXPECT(sqrt(bigfloat::from_parts((integer {1} << 400U) + integer {1}, 0, 401), 2) ==
         bigfloat::from_parts(integer {1}, 200, 2));
  // Roundings keep the specials.
  EXPECT(round(nan, 10).is_nan() && round(ninf, 10) == ninf && round(nz, 10).is_negative());
  EXPECT(round(bigfloat(integer {7}, p), 2) == bigfloat(integer {8}, p) && round(one, 7).precision() == 7);
  // Comparisons.
  EXPECT((nan <=> one) == std::partial_ordering::unordered && (one <=> nan) == std::partial_ordering::unordered);
  EXPECT(nan != nan && pz == nz && ninf < two && two < pz && pz < one && one < pinf && ninf < pinf);
  EXPECT(two < bigfloat(integer {-1}, p) && bigfloat(integer {-3}, p) < two && bigfloat(integer {3}, p) > one);
  EXPECT(bigfloat(integer {3}, p) > bigfloat(integer {2}, p) && bigfloat(integer {2}, p) < bigfloat(integer {3}, p));
  EXPECT(bigfloat::from_parts(integer {5}, -1, 3) > bigfloat(integer {2}, p) && pinf == pinf && ninf == ninf + one);
  EXPECT(-pinf == ninf && one > ninf && !(pinf < pinf));
  EXPECT((-nan).is_nan());
}

TEST(real_value_conversions)
{
  // Integers and rationals.
  EXPECT(bigfloat {integer {}}.is_zero() && bigfloat {rational {}}.is_zero());
  EXPECT(bigfloat(integer {255}, 4).to_rational() == rational {256});
  EXPECT(bigfloat(integer {255}, 4, rounding_mode::toward_zero).to_rational() == rational {240});
  EXPECT(bigfloat(rational(-1, 3), 4).to_rational() == rational(-11, 32));
  EXPECT(bigfloat(rational(1, 3), 4, rounding_mode::toward_positive).to_rational() == rational(11, 32));
  EXPECT(bigfloat {rational(3, 4)}.to_rational() == rational(3, 4) && bigfloat {integer {6}}.to_rational() == 6);
  EXPECT(bigfloat::from_parts(integer {}, 5, opaque(53)).is_zero() && bigfloat::from_parts(integer {-6}, 3) == bigfloat {integer {-48}});
  EXPECT_THROWS(static_cast<void>(bigfloat::nan().to_rational()), std::domain_error);
  EXPECT(bigfloat::zero(true).to_rational().is_zero());
  // To integers.
  for (const rounding_mode mode : modes) {
    for (const std::int64_t n : {-7, -5, -3, 3, 5, 7}) { // halves
      const rational half {integer {n}, integer {2}};
      const integer  kept {(n < 0 ? -n : n) / 2};
      integer        out  {kept};
      if (reference_carry(mode, n < 0, kept, rational(integer {1}, integer {2}))) {
        ++out;
      }
      EXPECT(bigfloat {half}.to_integer(mode) == (n < 0 ? -out : out));
    }
  }
  EXPECT(bigfloat {rational(7, 3)}.to_integer() == 2 && bigfloat {integer {40}}.to_integer() == 40);
  EXPECT(bigfloat::zero(false, opaque(53)).to_integer() == 0 && bigfloat::from_parts(integer {1}, -100).to_integer() == 0);
  EXPECT_THROWS(static_cast<void>(bigfloat::infinity().to_integer()), std::domain_error);
  // Doubles, both ways. Double variables, not literals: on x87 (32-bit x86) a literal in an expression keeps a long
  // double's precision.
  constexpr double third {1.0 / 3.0};
  constexpr double least {5e-324};
  for (const double d : {0.1, -2.5, 1e300, 5e-324, -1.5e-310, 1.7976931348623157e308, 3.0}) {
    EXPECT(bigfloat {d}.to_double() == d);
    EXPECT(bigfloat {d}.to_rational() == rational::from_double(d));
  }
  EXPECT(bigfloat(0.1, 4).to_rational() == rational(integer {13}, integer {128}));
  EXPECT(bigfloat {std::numeric_limits<double>::quiet_NaN()}.is_nan());
  EXPECT(bigfloat {-std::numeric_limits<double>::infinity()} == bigfloat::infinity(true));
  EXPECT(bigfloat {-0.0}.is_zero() && bigfloat {-0.0}.is_negative() && !bigfloat {0.0}.is_negative());
  EXPECT(bigfloat::nan().to_double() != bigfloat::nan().to_double());
  EXPECT(bigfloat::infinity(true).to_double() == -std::numeric_limits<double>::infinity());
  EXPECT(bigfloat::zero(true, opaque(53)).to_double() == 0.0 && bigfloat {rational(1, 3)}.to_double() == third);
  // Past the largest double, or rounding up to 2^1024; below half the least subnormal; a subnormal tie.
  EXPECT(bigfloat::from_parts(integer {1}, 1024).to_double() == std::numeric_limits<double>::infinity());
  EXPECT(bigfloat::from_parts((integer {1} << 54U) - integer {1}, 970, 54).to_double() ==
         std::numeric_limits<double>::infinity());
  EXPECT(bigfloat::from_parts(integer {-1}, -1076).to_double() == 0.0);
  EXPECT(bigfloat::from_parts(integer {3}, -1076).to_double() == least);
  EXPECT(bigfloat::from_parts(integer {1}, -1075).to_double() == 0.0);
}

TEST(real_value_text)
{
  // Written: enough digits to read back by default, or as many as asked, rounded in the mode.
  EXPECT_EQ(bigfloat {rational(1, 3)}.to_string(), std::string {"3.3333333333333331e-1"});
  EXPECT_EQ(bigfloat {integer {-1}}.to_string(), std::string {"-1e0"});
  EXPECT_EQ(bigfloat {integer {1234}}.to_string(2), std::string {"1.2e3"});
  EXPECT_EQ(bigfloat {integer {1250}}.to_string(2), std::string {"1.2e3"});
  EXPECT_EQ(bigfloat {integer {1250}}.to_string(2, rounding_mode::nearest_away), std::string {"1.3e3"});
  EXPECT_EQ(bigfloat {integer {-1201}}.to_string(2, rounding_mode::toward_negative), std::string {"-1.3e3"});
  EXPECT_EQ(bigfloat {integer {996}}.to_string(2), std::string {"1e3"});
  EXPECT_EQ(bigfloat {integer {9}}.to_string(1, rounding_mode::toward_positive), std::string {"9e0"});
  EXPECT_EQ(bigfloat {rational(1, 1024)}.to_string(3), std::string {"9.77e-4"});
  EXPECT_EQ(bigfloat::nan().to_string(), std::string {"nan"});
  EXPECT_EQ(bigfloat::infinity(true).to_string(), std::string {"-inf"});
  EXPECT_EQ(bigfloat::zero(true).to_string(), std::string {"-0"});
  EXPECT_EQ(bigfloat::zero().to_string(), std::string {"0"});
  // The leading digit's exponent, estimated from the middle of [2^lead, 2^(lead + 1)), corrected either way: up
  // for 1023 (estimated 10^2), down for 8 (estimated 10^1).
  EXPECT_EQ(bigfloat::from_parts(integer {1}, -3).to_string(), std::string {"1.25e-1"});
  EXPECT_EQ(bigfloat {integer {1023}}.to_string(4), std::string {"1.023e3"});
  EXPECT_EQ(bigfloat {integer {512}}.to_string(), std::string {"5.12e2"});
  EXPECT_EQ(bigfloat {integer {8}}.to_string(), std::string {"8e0"});
  // Read: exact, rounded, and every form.
  EXPECT(bigfloat::from_string("0.1") == bigfloat {0.1});
  EXPECT(bigfloat::from_string("-1.5e3") == bigfloat {integer {-1500}});
  EXPECT(bigfloat::from_string("+25E-1") == bigfloat {rational(5, 2)});
  EXPECT(bigfloat::from_string(".5") == bigfloat {rational(1, 2)} && bigfloat::from_string("5.") == bigfloat {integer {5}});
  EXPECT(bigfloat::from_string("1e+2") == bigfloat {integer {100}});
  EXPECT(bigfloat::from_string("255", 4, rounding_mode::toward_zero) == bigfloat {integer {240}});
  EXPECT(bigfloat::from_string("-0.000").is_zero() && bigfloat::from_string("-0.000").is_negative());
  EXPECT(bigfloat::from_string("inf") == bigfloat::infinity() && bigfloat::from_string("-Infinity") == bigfloat::infinity(true));
  EXPECT(bigfloat::from_string("NaN").is_nan() && bigfloat::from_string("+INF") == bigfloat::infinity());
  for (const char* bad : {"", "-", ".", "abc", "1.2.3", "1e", "1e+", "1.5x", "1e5x", "1e5 ", "e5", "--1", "in f"}) {
    EXPECT_THROWS(static_cast<void>(bigfloat::from_string(bad)), std::invalid_argument);
  }
  // Far out: Ziv's loop, read and written; each reads back as itself.
  const bigfloat far {bigfloat::from_string("1.234567e1000000", 64)};
  EXPECT_EQ(far.to_string(7), std::string {"1.234567e1000000"});
  EXPECT(bigfloat::from_string(far.to_string(), 64) == far);
  const bigfloat near0 {bigfloat::from_string("-7.5e-999999", 30, rounding_mode::toward_positive)};
  EXPECT_EQ(near0.to_string(2), std::string {"-7.5e-999999"});
  EXPECT(bigfloat::from_string(near0.to_string(), 30) == near0);
  const bigfloat huge  {bigfloat::from_parts(integer {3}, std::int64_t {1} << 40)};
  EXPECT(bigfloat::from_string(huge.to_string()) == huge);
  const bigfloat small {bigfloat::from_parts(integer {-5}, -(std::int64_t {1} << 40), 3)};
  EXPECT(bigfloat::from_string(small.to_string(), 3) == small);
  EXPECT_THROWS(static_cast<void>(bigfloat::from_string("1e99999999999999999999999")), std::range_error);
  EXPECT_THROWS(static_cast<void>(bigfloat::from_string("1e-99999999999999999999999")), std::range_error);
}

TEST(real_value_errors)
{
  EXPECT_THROWS(static_cast<void>(bigfloat(integer {1}, 0)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(bigfloat(integer {1}, algebraical::real::max_precision + 1)), std::invalid_argument);
  EXPECT(bigfloat(integer {1}, algebraical::real::max_precision).precision() == algebraical::real::max_precision);
  const std::int64_t limit {algebraical::real::exponent_limit};
  const bigfloat     top   {bigfloat::from_parts(integer {1}, limit)};
  const bigfloat     least {bigfloat::from_parts(integer {1}, -limit)};
  EXPECT(top.exponent() == limit && least.exponent() == -limit);
  EXPECT_THROWS(static_cast<void>(top * bigfloat {integer {2}}), std::range_error);
  EXPECT_THROWS(static_cast<void>(least / bigfloat {integer {2}}), std::range_error);
  EXPECT_THROWS(static_cast<void>(bigfloat::from_parts(integer {3}, limit)), std::range_error);
  // Rounding up past the top: (2^4 − 1) · 2^(limit − 3) at 3 bits is 2^(limit + 1).
  EXPECT_THROWS(static_cast<void>(bigfloat::from_parts(integer {15}, limit - 3, 3)), std::range_error);
  // Exponents at the ends of 64 bits throw, without overflowing on the way.
  EXPECT_THROWS(static_cast<void>(bigfloat::from_parts(integer {3}, std::numeric_limits<std::int64_t>::max())), std::range_error);
  EXPECT_THROWS(static_cast<void>(bigfloat::from_parts(integer {1}, std::numeric_limits<std::int64_t>::min())), std::range_error);
}

TEST(real_value_moved)
{
  // A moved-from number is +0 of its precision, usable as any other: text, division by it, comparison.
  bigfloat        source {bigfloat::from_parts(integer {3}, -5, 24)};
  bigfloat        target {std::move(source)};
  const bigfloat  left   {source}; // NOLINT(bugprone-use-after-move,hicpp-invalid-access-moved,clang-analyzer-cplusplus.Move)
  EXPECT(target == bigfloat::from_parts(integer {3}, -5) && left.is_zero() && !left.is_negative());
  EXPECT(left.to_string() == "0" && left.precision() == 24 && div(target, left, 24).is_infinite());
  bigfloat other {bigfloat::infinity(true, 8)};
  other = std::move(target);
  EXPECT(other == bigfloat::from_parts(integer {3}, -5) && bigfloat {target}.is_zero()); // NOLINT(bugprone-use-after-move,hicpp-invalid-access-moved,clang-analyzer-cplusplus.Move)
  bigfloat& alias {other};
  other = std::move(alias);                                                              // NOLINT(clang-diagnostic-self-move)
  EXPECT(other == bigfloat::from_parts(integer {3}, -5));
  algebraical::real::ball        b     {bigfloat {integer {5}}, bigfloat {integer {1}}};
  const algebraical::real::ball  taken {std::move(b)};
  const algebraical::real::ball  empty {b}; // NOLINT(bugprone-use-after-move,hicpp-invalid-access-moved,clang-analyzer-cplusplus.Move)
  EXPECT(taken.contains(bigfloat {integer {6}}) && empty.is_exact() && empty.midpoint().is_zero());
}
