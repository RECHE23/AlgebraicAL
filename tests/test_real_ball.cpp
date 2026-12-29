// Midpoint-radius balls: construction (exact and rounded values, radii rounded upward, the indeterminate ball), the
// containment and overlap predicates (decided at 64 bits, and exactly when that is too close to call), the four
// operations and the square root with their radii, the elementary functions on exact and inexact balls, and the
// indeterminate results where a ball meets a pole or leaves a domain. fuzz/real.py checks the enclosures against
// exact and mpmath values at many more points.
#include <cstddef>
#include <cstdint>
#include <stdexcept>

#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  bigfloat two_to(std::int64_t k)
  {
    return bigfloat::from_parts(integer {1}, k, 1);
  }

  // A value the compiler cannot see: Clang folds a condition made of constants, and coverage needs the run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }
} // namespace

TEST(real_ball_construction)
{
  const std::size_t p    {opaque(64)};
  const ball        zero {};
  EXPECT(zero.is_exact() && zero.is_finite() && zero.midpoint().is_zero());
  const ball seven       {bigfloat {integer {7}}};
  EXPECT(seven.is_exact() && seven.contains(bigfloat {integer {7}}) && !seven.contains(bigfloat {integer {8}}));
  // The radius rounded upward to 32 bits; a negative or NaN radius refused; an infinite one indeterminate.
  const ball wide {bigfloat {integer {1}}, bigfloat::from_parts((integer {1} << 40U) + integer {1}, -40, 41)};
  EXPECT(wide.radius() == bigfloat::from_parts((integer {1} << 31U) + integer {1}, -31));
  EXPECT((ball {bigfloat {integer {1}}, bigfloat::zero(true)}.is_exact()));
  EXPECT_THROWS(static_cast<void>(ball {bigfloat {integer {1}}, bigfloat {integer {-1}}}), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(ball {bigfloat {integer {1}}, bigfloat::nan()}), std::invalid_argument);
  EXPECT((!ball {bigfloat {integer {1}}, bigfloat::infinity()}.is_finite()));
  EXPECT((!ball {bigfloat::nan(), bigfloat {integer {1}}}.is_finite()));
  EXPECT(ball {bigfloat::infinity(true, p)}.midpoint().is_nan() && ball::indeterminate(p).radius().is_infinite());
  // Integers and rationals: exact when they fit, the rounding error otherwise.
  EXPECT(ball(integer {255}, 8).is_exact() && !ball(integer {257}, 8).is_exact());
  EXPECT(ball(integer {257}, 8).contains(bigfloat {integer {257}}));
  const ball third {rational(1, 3), p};
  EXPECT(!third.is_exact() && third.radius() <= two_to(-65) && third.precision() == p);
  EXPECT(ball(rational(3, 8), 4).is_exact());
  // The constants.
  EXPECT(ball::pi(p).contains(algebraical::real::pi(200)) && ball::log_two(p).contains(algebraical::real::log_two(200)));
  EXPECT(!ball::pi(p).contains(algebraical::real::pi(p, rounding_mode::toward_positive) + two_to(-40)));
  // Bounds and text.
  const ball around {bigfloat {integer {10}}, bigfloat {integer {2}}};
  EXPECT(around.lower(p) == bigfloat {integer {8}} && around.upper(p) == bigfloat {integer {12}});
  EXPECT(around.to_string() == "1e1 +/- 2e0" && ball::indeterminate().to_string() == "nan +/- inf");
  EXPECT((-around).midpoint() == bigfloat {integer {-10}} && (-around).radius() == around.radius());
}

TEST(real_ball_predicates)
{
  const ball unit {bigfloat::zero(false, opaque(53)), bigfloat {integer {1}}};
  const ball none {ball::indeterminate(opaque(53))};
  EXPECT(unit.contains(bigfloat {integer {1}}) && unit.contains(bigfloat {integer {-1}}));
  EXPECT(!unit.contains(add(bigfloat {integer {1}}, two_to(-100), 200)) && !unit.contains(bigfloat::nan()));
  EXPECT(!unit.contains(bigfloat::infinity()));
  EXPECT(none.contains(bigfloat {integer {5}}) && none.contains(bigfloat::infinity()));
  EXPECT(!none.contains(bigfloat::nan()));
  // Balls in balls: touching the boundary from inside, which 64 bits cannot settle, then decided exactly.
  const ball touching {sub(bigfloat {integer {1}}, two_to(-100), 200), two_to(-100)};
  EXPECT(unit.contains(touching) && unit.contains(-touching));
  const ball outside  {sub(bigfloat {integer {1}}, two_to(-100), 200), two_to(-99)};
  EXPECT(!unit.contains(outside) && !unit.contains(none) && none.contains(unit));
  EXPECT(unit.contains(ball {bigfloat::from_parts(integer {1}, -1), two_to(-1)}));
  EXPECT(!unit.contains(ball {bigfloat {integer {3}}, bigfloat {integer {1}}}));
  // Overlaps: apart, touching, sharing; an indeterminate ball meets everything.
  const ball right {bigfloat {integer {3}}, bigfloat {integer {2}}};
  EXPECT(overlaps(unit, right) && overlaps(right, unit));
  EXPECT(!overlaps(unit, ball {bigfloat {integer {3}}, bigfloat::from_parts(integer {3}, -1)}));
  EXPECT(overlaps(unit, none) && overlaps(none, unit));
}

TEST(real_ball_arithmetic)
{
  const std::size_t p     {opaque(64)};
  const ball        third {rational(1, 3), p};
  const ball        three {integer {3}, p};
  const ball        none  {ball::indeterminate(p)};
  // Exact operands stay exact where the result fits.
  EXPECT((three + three).is_exact() && (three * three).midpoint() == bigfloat {integer {9}} && (three - three).is_exact());
  EXPECT((three / three).is_exact() && (three / three).midpoint() == bigfloat {integer {1}});
  // 1/3 · 3 and 1/3 + 1/3 + 1/3 hold 1; their radii stay within a few units of the last place.
  const ball product {third * three};
  const ball sum     {third + third + third};
  EXPECT(product.contains(bigfloat {integer {1}}) && sum.contains(bigfloat {integer {1}}));
  EXPECT(product.radius() < two_to(-60) && sum.radius() < two_to(-60));
  EXPECT((three / ball(integer {7}, p)).contains(bigfloat {rational(3, 7), 300}));
  EXPECT(div(ball(integer {1}, p), third, p).contains(bigfloat {integer {3}}));
  // Radii propagate: (2 ± 1/4)(3 ± 1/2) = 6 ± (2/2 + 3/4 + 1/8).
  const ball a {bigfloat {integer {2}}, two_to(-2)};
  const ball b {bigfloat {integer {3}}, two_to(-1)};
  EXPECT((a * b).radius() == bigfloat {rational(15, 8)} && (a + b).radius() == bigfloat {rational(3, 4)});
  EXPECT(sub(a, b, p).midpoint() == bigfloat {integer {-1}});
  // A midpoint rounded to nearest carries half a unit of its last place, read off the exponents: 7 at 2 bits is 8
  // ± 2, whether alone or beside a zero; 7 + 5, of equal exponents but wider than 2 bits, keeps the error term
  // though 12 fits; 1 + 2^-3 at 2 bits is 1 ± 1/4 (unequal exponents, the lesser one lost).
  const ball zero  {};
  const ball seven {integer {7}, 3};
  EXPECT(add(zero, seven, 2).midpoint() == bigfloat {integer {8}} && add(zero, seven, 2).radius() == bigfloat {integer {2}});
  EXPECT(add(seven, zero, 2).radius() == bigfloat {integer {2}} && add(zero, seven, 3).is_exact());
  EXPECT(add(seven, ball(integer {5}, 3), 2).contains(bigfloat {integer {12}}) && !add(seven, ball(integer {5}, 3), 2).is_exact());
  EXPECT(add(seven, ball(integer {5}, 3), 4).is_exact() && add(seven, ball(integer {1}, 3), 3).is_exact());
  const ball eighth {two_to(-3), bigfloat {}};
  EXPECT(add(ball(integer {1}, 2), eighth, 2).radius() == two_to(-2) && add(ball(integer {1}, 2), eighth, 4).is_exact());
  EXPECT(mul(seven, seven, 3).contains(bigfloat {integer {49}}) && !mul(seven, seven, 3).is_exact() && mul(seven, seven, 6).is_exact());
  EXPECT(mul(zero, seven, 2).is_exact() && mul(zero, seven, 2).midpoint().is_zero());
  // (2 ± 1/4) / (3 ± 1/2) holds every quotient of the corners.
  const ball q {a / b};
  for (const rational& corner : {rational(7, 10), rational(9, 10), rational(7, 14), rational(9, 14)}) {
    EXPECT(q.contains(bigfloat {corner, 300}));
  }
  // A divisor holding 0, and indeterminate operands.
  EXPECT(!(a / ball {bigfloat {integer {1}}, bigfloat {integer {1}}}).is_finite() && !(a / ball {}).is_finite());
  EXPECT(!(a + none).is_finite() && !(none * a).is_finite());
  EXPECT(!div(none, a, p).is_finite() && !div(a, none, p).is_finite());
  EXPECT(!(none + a).is_finite() && !(a * none).is_finite());
}

TEST(real_ball_square_root)
{
  const std::size_t p {opaque(64)};
  EXPECT(sqrt(ball(integer {16}, p), p).is_exact() && sqrt(ball(integer {16}, p), p).midpoint() == bigfloat {integer {4}});
  const ball two      {sqrt(ball(integer {2}, p), p)};
  EXPECT(!two.is_exact() && two.contains(sqrt(bigfloat {integer {2}}, 300)));
  // √(4 ± 1/4) holds √(15/4) and √(17/4).
  const ball root {sqrt(ball {bigfloat {integer {4}}, two_to(-2)}, p)};
  EXPECT(root.contains(sqrt(bigfloat {rational(15, 4), 300}, 300)) && root.contains(sqrt(bigfloat {rational(17, 4), 300}, 300)));
  // Reaching 0 or below: [0, √(m + r)], at a precision below the radius's too; below 0: indeterminate.
  for (const std::size_t q : {p, std::size_t {3}}) {
    const ball low {sqrt(ball {bigfloat {integer {1}}, bigfloat {integer {3}}}, q)};
    EXPECT(low.contains(bigfloat {}) && low.contains(bigfloat {integer {2}}));
  }
  EXPECT(sqrt(ball {bigfloat {integer {1}}, bigfloat {integer {1}}}, p).contains(sqrt(bigfloat {integer {2}}, 100)));
  EXPECT(!sqrt(ball {bigfloat {integer {-3}}, bigfloat {integer {1}}}, p).is_finite());
  EXPECT(!sqrt(ball(integer {-4}, p), p).is_finite() && !sqrt(ball::indeterminate(p), p).is_finite());
}

TEST(real_ball_functions)
{
  const std::size_t p       {opaque(80)};
  const ball        one     {bigfloat {integer {1}}};
  const ball        rough   {bigfloat::from_parts(integer {1}, -1), two_to(-20)}; // 1/2 ± 2^−20
  const bigfloat    lowest  {sub(bigfloat::from_parts(integer {1}, -1), two_to(-20), 100)};
  const bigfloat    highest {add(bigfloat::from_parts(integer {1}, -1), two_to(-20), 100)};
  // Exact balls: the value's rounding alone; inexact ones hold the values at both ends.
  EXPECT(exp(one, p).contains(exp(bigfloat {integer {1}}, 300)) && exp(one, p).radius() <= two_to(-78));
  EXPECT(exp(rough, p).contains(exp(lowest, 300)) && exp(rough, p).contains(exp(highest, 300)));
  EXPECT(log(rough, p).contains(log(lowest, 300)) && log(rough, p).contains(log(highest, 300)));
  EXPECT(log(one, p).is_exact() && log(one, p).midpoint().is_zero());
  EXPECT(!log(ball {bigfloat {integer {1}}, bigfloat {integer {1}}}, p).is_finite() && !log(ball(integer {-2}, p), p).is_finite());
  EXPECT(sin(rough, p).contains(sin(highest, 300)) && cos(rough, p).contains(cos(lowest, 300)));
  EXPECT(sin(ball::pi(200), p).contains(bigfloat {}) && cos(ball {}, p).contains(bigfloat {integer {1}}));
  EXPECT(tan(rough, p).contains(tan(lowest, 300)) && tan(one, p).contains(tan(bigfloat {integer {1}}, 300)));
  EXPECT(!tan(mul(ball::pi(p), ball {two_to(-1)}, p), p).is_finite()); // π/2 ± a unit: the cosine's ball holds 0
  EXPECT(atan(rough, p).contains(atan(highest, 300)) && atan(ball {bigfloat {}, bigfloat {integer {1}}}, p).contains(atan(bigfloat {integer {1}}, 300)));
  EXPECT(sinh(rough, p).contains(sinh(lowest, 300)) && cosh(rough, p).contains(cosh(highest, 300)));
  EXPECT(tanh(rough, p).contains(tanh(highest, 300)) && tanh(one, p).contains(tanh(bigfloat {integer {1}}, 300)));
  EXPECT(tanh(ball {bigfloat {}, bigfloat {integer {1}}}, p).contains(tanh(bigfloat {integer {-1}}, 300)));
  const ball far {two_to(61), bigfloat {integer {1}}}; // cosh μ past the range: the bound 1
  EXPECT(tanh(far, p).contains(bigfloat {integer {1}}) && tanh(far, p).radius() <= bigfloat {integer {2}});
  // cosh μ within the range but not cosh² μ: 3·2^58 ± 1.
  const ball square_far {bigfloat::from_parts(integer {3}, 58), bigfloat {integer {1}}};
  EXPECT(tanh(square_far, p).contains(bigfloat {integer {1}}) && tanh(square_far, p).radius() <= bigfloat {integer {2}});
  EXPECT(asinh(rough, p).contains(asinh(lowest, 300)) && atanh(rough, p).contains(atanh(highest, 300)));
  EXPECT(asinh(ball {bigfloat {}, bigfloat {integer {1}}}, p).contains(asinh(bigfloat {integer {1}}, 300)));
  // The domains of asin, acos, atanh and acosh: exact ends, balls inside, balls reaching past.
  EXPECT(asin(rough, p).contains(asin(lowest, 300)) && acos(rough, p).contains(acos(highest, 300)));
  EXPECT(asin(one, p).contains(mul(algebraical::real::pi(300), two_to(-1), 300)) && acos(one, p).is_exact());
  EXPECT(acos(-one, p).contains(algebraical::real::pi(300)));
  const ball edge {bigfloat::from_parts(integer {3}, -2), bigfloat::from_parts(integer {1}, -2)}; // 3/4 ± 1/4
  EXPECT(!asin(edge, p).is_finite() && !acos(edge, p).is_finite() && !atanh(edge, p).is_finite());
  EXPECT(!asin(ball(integer {2}, p), p).is_finite() && !atanh(one, p).is_finite());
  EXPECT(atanh(ball {}, p).is_exact());
  // Within 2^−32 of ±1, at the midpoint's precision: not rounded onto the end, at 200 bits.
  const std::size_t wide  {opaque(200)};
  const bigfloat    gap   {two_to(-40)};
  const bigfloat    tiny  {two_to(-150)};
  const bigfloat    below {sub(bigfloat {integer {1}}, gap, wide)};
  const bigfloat    above {add(bigfloat {integer {1}}, gap, wide)};
  const ball        near  {below, tiny};
  const ball        past  {above, tiny};
  EXPECT(asin(near, wide).contains(asin(below, 400)) && asin(near, wide).radius() <= two_to(-120));
  EXPECT(acos(near, wide).contains(acos(below, 400)) && atanh(-near, wide).contains(-atanh(below, 400)));
  EXPECT(acosh(past, wide).contains(acosh(above, 400)) && acosh(past, wide).radius() <= two_to(-120));
  const ball beyond {bigfloat {integer {3}}, bigfloat::from_parts(integer {1}, -3)};
  EXPECT(acosh(beyond, p).contains(acosh(sub(bigfloat {integer {3}}, two_to(-3), 100), 300)));
  EXPECT(acosh(one, p).is_exact() && acosh(ball(integer {2}, p), p).contains(acosh(bigfloat {integer {2}}, 300)));
  EXPECT(!acosh(ball(rational(1, 2), p), p).is_finite() && !acosh(ball {bigfloat {integer {2}}, bigfloat {integer {1}}}, p).is_finite());
  // Indeterminate arguments.
  const ball none {ball::indeterminate(p)};
  EXPECT(!exp(none, p).is_finite() && !sin(none, p).is_finite() && !cos(none, p).is_finite() && !atan(none, p).is_finite());
  EXPECT(!sinh(none, p).is_finite() && !cosh(none, p).is_finite() && !tanh(none, p).is_finite());
  EXPECT(!asinh(none, p).is_finite() && !acosh(none, p).is_finite() && !asin(none, p).is_finite());
  EXPECT(!acos(none, p).is_finite() && !atanh(none, p).is_finite() && !log(none, p).is_finite());
}
