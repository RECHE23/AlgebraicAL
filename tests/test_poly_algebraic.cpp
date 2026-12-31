// Real algebraic numbers: construction (rationals, the roots of a polynomial from its factorisation, linear factors
// giving rationals), exact comparison (distinct roots of one polynomial, one root reached twice, roots of different
// polynomials, rationals against irrationals), the sign, negation, the reciprocal, sums and products of irrationals
// by resultants (results rational or irrational, of degree 4 and 6), with rationals by substitution, quotients, and
// the conversions to a ball, a double and text, and the comparison within a number of refinements.
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::real_algebraic;
  using algebraical::real::bigfloat;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;

  // The positive square root of n.
  real_algebraic root_of(int n)
  {
    return real_algebraic::roots(ipoly {-n, 0, 1}).back();
  }
} // namespace

static_assert(!std::is_convertible_v<bool, algebraical::real_algebraic>); // a bool is not a number
static_assert(std::is_convertible_v<int, algebraical::real_algebraic>);

TEST(poly_algebraic_construction)
{
  const real_algebraic zero {};
  EXPECT(zero.is_rational() && zero.to_rational() == rational {} && zero.degree() == 1 && zero.sign() == 0);
  const real_algebraic half {rational(1, 2)};
  EXPECT(half.minimal_polynomial() == (ipoly {-1, 2}) && half.lower() == rational(1, 2) && half.upper() == half.lower());
  EXPECT(real_algebraic {integer {5}} == real_algebraic {5});
  // (x^2 − 2)(2x + 3)(x^2 + 1): −3/2, −√2 and √2, increasing.
  const auto roots {real_algebraic::roots(ipoly {-2, 0, 1} *ipoly {3, 2} *ipoly {1, 0, 1})};
  EXPECT_EQ(roots.size(), std::size_t {3});
  EXPECT(roots[0].to_rational() == rational(-3, 2) && roots[1].degree() == 2 && roots[2].degree() == 2);
  EXPECT(roots[0] < roots[1] && roots[1] < roots[2] && roots[2].minimal_polynomial() == (ipoly {-2, 0, 1}));
  EXPECT(roots[2].lower() < roots[2].upper() && roots[2].lower() * roots[2].lower() < rational {2});
  // Over Q, repeated factors counted once.
  const auto q {real_algebraic::roots(qpoly {rational(-1, 4), rational {}, rational {1}} *
                                      qpoly {rational(-1, 4), rational {}, rational {1}})};
  EXPECT(q.size() == 2 && q[0].to_rational() == rational(-1, 2) && q[1].to_rational() == rational(1, 2));
  EXPECT(real_algebraic::roots(ipoly {1, 0, 1}).empty());
  EXPECT_THROWS(static_cast<void>(real_algebraic::roots(ipoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::roots(qpoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(root_of(2).to_rational()), std::domain_error);
}

TEST(poly_algebraic_from_interval)
{
  // A round trip through the minimal polynomial and the interval, an irrational and a rational.
  const real_algebraic two  {root_of(2)};
  const real_algebraic back {real_algebraic::from_interval(two.minimal_polynomial(), two.lower(), two.upper())};
  EXPECT(back == two && back.lower() == two.lower());
  EXPECT(real_algebraic::from_interval(ipoly {-1, 3}, rational(1, 3), rational(1, 3)) == real_algebraic {rational(1, 3)});
  EXPECT(real_algebraic::from_interval(ipoly {-1, 3}, rational {}, rational {1}) == real_algebraic {rational(1, 3)});
  // A linear root outside the interval, below or above, is refused.
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-1, 3}, rational {}, rational {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-1, 3}, rational {1}, rational {2})), std::domain_error);
  // The content divided out: 2x² − 4 gives √2, equal to the root of x² − 2 (the comparison once looped).
  const real_algebraic doubled     {real_algebraic::from_interval(ipoly {-4, 0, 2}, rational {1}, rational {2})};
  const ipoly          two_minimal {-2, 0, 1};
  EXPECT(doubled == two && doubled.minimal_polynomial() == two_minimal);
  // √2 in (5/4, 3/2), width 1/4; in (0, 2), width 2; and −√2 with the polynomial given negated.
  EXPECT(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational(5, 4), rational(3, 2)) == two);
  EXPECT(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {}, rational {2}) == two);
  EXPECT(real_algebraic::from_interval(ipoly {2, 0, -1}, rational {-2}, rational {-1}) == -two);
  // Refused: a constant, a width not a power of two (3/2, 3, 0), an end not a multiple of it, no sign change.
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {5}, rational {}, rational {1})),
                std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {}, rational(3, 2))),
                std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {}, rational {3})),
                std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {1}, rational {1})),
                std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational(1, 2), rational(3, 2))),
                std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {2}, rational {4})),
                std::domain_error);
  // An end at a root, which a reducible polynomial (x − 1)(x − 2) allows.
  EXPECT_THROWS(static_cast<void>(real_algebraic::from_interval(ipoly {2, -3, 1}, rational {1}, rational {2})),
                std::domain_error);
}

TEST(poly_algebraic_order)
{
  const real_algebraic two   {root_of(2)};
  const real_algebraic three {root_of(3)};
  EXPECT(two < three && three > two && two != three && two == root_of(2));
  // ±√2±√3: the roots of x^4 − 10x^2 + 1 against each other, and against −√2 − √3 reached by arithmetic.
  const auto four {real_algebraic::roots(ipoly {1, 0, -10, 0, 1})};
  EXPECT(four.size() == 4 && four[0] < four[1] && four[1] < four[2] && four[2] < four[3]);
  EXPECT(four[3] == two + three && four[0] == -(two + three) && four[1] == two - three && four[2] == three - two);
  // Rationals against irrationals, both ways, and an irrational near a rational.
  EXPECT(rational(141, 100) < two && two < rational(142, 100) && real_algebraic {2} > two && two.sign() == 1);
  EXPECT((-two).sign() == -1 && -two < real_algebraic {-1});
  const real_algebraic near {real_algebraic::roots(ipoly {-1000001, 0, 1000000}).back()}; // √(1 + 10^-6)
  EXPECT(real_algebraic {1} < near && near < real_algebraic {rational(1000001, 1000000)});
}

TEST(poly_algebraic_bounded_order)
{
  // The comparison within a number of refinements: the order when they tell it, nothing when they do not, and then
  // the order of the comparison without a bound.
  using algebraical::detail::compare_within;
  const real_algebraic two  {root_of(2)};
  const real_algebraic near {two + real_algebraic {rational {integer {1}, integer {1} << 100U}}}; // √2 + 2^-100
  // One polynomial, intervals that meet: one root.
  EXPECT(compare_within(two, root_of(2), 0) == 0);
  EXPECT(compare_within(real_algebraic {rational(1, 3)}, real_algebraic {rational(1, 2)}, 0) == -1);
  EXPECT(compare_within(two, real_algebraic {2}, 64) == -1 && compare_within(real_algebraic {2}, two, 64) == 1);
  EXPECT(!compare_within(two, near, 0).has_value() && !compare_within(near, two, 1).has_value());
  EXPECT(compare_within(two, near, 64) == -1 && compare_within(near, two, 64) == 1);
  const auto four {real_algebraic::roots(ipoly {1, 0, -10, 0, 1})};
  for (const real_algebraic& a : four) {
    for (const real_algebraic& b : {four[0], four[1], four[2], four[3], two, near, -two}) {
      const std::optional<int> order {compare_within(a, b, 64)};
      EXPECT(order.has_value() && *order == real_algebraic::compare(a, b));
    }
  }
}

TEST(poly_algebraic_arithmetic)
{
  const real_algebraic two   {root_of(2)};
  const real_algebraic three {root_of(3)};
  // Rational results from irrationals: √2·√2, √2 − √2, (√2 + √3)(√3 − √2), (√2)^-1 · 2.
  EXPECT((two * two).to_rational() == rational {2} && (two - two).to_rational() == rational {});
  EXPECT(((two + three) * (three - two)).to_rational() == rational {1});
  EXPECT(two.reciprocal() * real_algebraic {2} == two && two / two == real_algebraic {1});
  // Irrational results: √6 = √2·√3, √(2/3), the minimal polynomial of √2 + √3.
  EXPECT(two * three == root_of(6) && (two / three) * (two / three) == real_algebraic {rational(2, 3)});
  EXPECT((two + three).minimal_polynomial() == (ipoly {1, 0, -10, 0, 1}) && (two + three).degree() == 4);
  // With rationals: √2 + 1/2, −3·√2, 0·√2, and the golden ratio φ with φ^2 = φ + 1.
  EXPECT((two + real_algebraic {rational(1, 2)}).minimal_polynomial() == (ipoly {-7, -4, 4}));
  EXPECT(real_algebraic {rational(1, 2)} + two == two + real_algebraic {rational(1, 2)});
  EXPECT(real_algebraic {-3} *two == -(two + two + two) && (real_algebraic {} *two).is_rational());
  EXPECT(two * real_algebraic {rational(2, 3)} == real_algebraic {rational(2, 3)} *two);
  const real_algebraic phi {real_algebraic::roots(ipoly {-1, -1, 1}).back()};
  EXPECT(phi * phi == phi + real_algebraic {1} && phi.reciprocal() == phi - real_algebraic {1});
  // ∛2 cubed, and ∛2 + √2, of degree 6.
  const real_algebraic cube {real_algebraic::roots(ipoly {-2, 0, 0, 1}).front()};
  EXPECT((cube * cube * cube).to_rational() == rational {2} && (cube + two).degree() == 6);
  // Scaling by a negative rational keeps the minimal polynomial's leading coefficient positive: ∛5 / −1.
  const real_algebraic five {real_algebraic::roots(ipoly {-5, 0, 0, 1}).front()};
  EXPECT((five / real_algebraic {-1}).minimal_polynomial() == (ipoly {5, 0, 0, 1}));
  // Two rationals; and −√2 − √2, which passes the rational root 0 of the resultant, above the sum.
  EXPECT(real_algebraic {1} + real_algebraic {rational(1, 2)} == real_algebraic {rational(3, 2)});
  EXPECT(real_algebraic {3} *real_algebraic {rational(1, 2)} == real_algebraic {rational(3, 2)});
  EXPECT((-two) + (-two) == -(two + two) && ((-two) + (-two)).degree() == 2);
  // A negative reciprocal, and division by zero.
  EXPECT((-two).reciprocal() == -(two.reciprocal()) && real_algebraic {rational(1, 3)}.reciprocal() == real_algebraic {3});
  EXPECT_THROWS(static_cast<void>(two / real_algebraic {}), algebraical::division_by_zero);
}

TEST(poly_algebraic_powers_and_roots)
{
  const real_algebraic two  {root_of(2)};
  const real_algebraic cube {real_algebraic::roots(ipoly {2, 0, 0, 1}).front()}; // −∛2
  // Integer powers: rational ones (√2², ∛2³, 0⁰, a rational's), irrational ones and their minimal polynomials.
  EXPECT(pow(two, 2).to_rational() == rational {2} && pow(-cube, 3).to_rational() == rational {2});
  EXPECT(pow(two, 0) == real_algebraic {1} && pow(real_algebraic {}, 0) == real_algebraic {1});
  EXPECT(pow(real_algebraic {rational(-2, 3)}, 3) == real_algebraic {rational(-8, 27)});
  EXPECT(pow(two, 3).minimal_polynomial() == (ipoly {-8, 0, 1}) && pow(two, 1) == two);
  EXPECT(pow(two, -3).minimal_polynomial() == (ipoly {-1, 0, 8}) && pow(two, -3) * pow(two, 3) == real_algebraic {1});
  const real_algebraic silver {two + real_algebraic {1}};
  EXPECT(pow(silver, 5).minimal_polynomial() == (ipoly {-1, -82, 1}));
  // An even power of a negative irrational: (−∛2)² = ∛4.
  EXPECT(pow(cube, 2).minimal_polynomial() == (ipoly {-4, 0, 0, 1}) && pow(cube, 2) > real_algebraic {});
  EXPECT_THROWS(static_cast<void>(pow(real_algebraic {}, -1)), algebraical::division_by_zero);
  // Real roots: of rationals (exact or not), of irrationals (odd of either sign, even of a positive one).
  EXPECT(root(real_algebraic {4}, 2) == real_algebraic {2} && root(real_algebraic {-8}, 3) == real_algebraic {-2});
  EXPECT(root(real_algebraic {2}, 2) == two && root(real_algebraic {-2}, 3) == cube && root(two, 1) == two);
  EXPECT(root(real_algebraic {4}, 4) == two && root(real_algebraic {}, 2) == real_algebraic {});
  const real_algebraic sixth {root(two, 3)};
  EXPECT(sixth.minimal_polynomial() == (ipoly {-2, 0, 0, 0, 0, 0, 1}) && pow(sixth, 6).to_rational() == rational {2});
  EXPECT(root(-two, 3) == -sixth);
  EXPECT(root(silver, 2).minimal_polynomial() == (ipoly {-1, 0, -2, 0, 1}));
  EXPECT(root(real_algebraic {3} + (real_algebraic {2} *two), 2) == silver); // √(3 + 2√2) = 1 + √2
  // Rational exponents: 2^(3/2), 8^(−2/3).
  EXPECT(pow(real_algebraic {2}, rational(3, 2)) == pow(two, 3));
  EXPECT(pow(real_algebraic {8}, rational(-2, 3)) == real_algebraic {rational(1, 4)});
  // The errors.
  EXPECT_THROWS(static_cast<void>(root(two, 0)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(root(-two, 2)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(root(two, std::uint64_t {1} << 62U)), std::length_error);
}

TEST(poly_algebraic_conversions)
{
  const real_algebraic two {[] {
                              volatile int n {2};
                              return root_of(n);
                            }()};
  EXPECT(two.to_ball(200).contains(sqrt(bigfloat {integer {2}, 400}, 400)));
  EXPECT(real_algebraic {rational(1, 3)}.to_ball(64).contains(bigfloat {rational(1, 3), 64}));
  // A precision past the limit is refused before the interval is refined to it.
  EXPECT_THROWS(static_cast<void>(two.to_ball(algebraical::real::max_precision + 1)), std::invalid_argument);
  EXPECT(two.to_string() == "1.414213562373095e0" && two.to_string(30) == "1.41421356237309504880168872421e0");
  EXPECT(real_algebraic {rational(-7, 3)}.to_string() == "-7/3");
  constexpr double third {0.33333333333333331};
  EXPECT(two.to_double() == std::numbers::sqrt2 && real_algebraic {rational(1, 3)}.to_double() == third);
  // Numbers a hair above a rounding tie take finer balls: √(9/4 + 10^-40) is "2e0" to one digit, and
  // √((1 + 2^-53)^2 + 2^-200), just above the midpoint of 1 and its successor, rounds up to the successor.
  const integer        ten40     {pow(integer {10}, 40)};
  const real_algebraic above_tie {real_algebraic::roots(ipoly {-(ten40 * integer {9} + integer {4}), integer {},
                                                               ten40 * integer {4}}).back()};
  EXPECT(above_tie.to_string(1) == "2e0" && above_tie.to_string(2) == "1.5e0");
  const rational       middle    {rational {1} + rational {integer {1}, integer {1} << 53U}};
  const rational       square    {middle * middle + rational {integer {1}, integer {1} << 200U}};
  const real_algebraic above     {real_algebraic::roots(ipoly {-square.numerator(), integer {}, square.denominator()}).back()};
  constexpr double     successor {1.0000000000000002};
  EXPECT(above.to_double() == successor);
  // A rational rounded once to a subnormal: (2^53 + 1) · 2^−1128 is 2^−1075 and a hair, so 2^−1074.
  const rational subnormal {(integer {1} << 53U) + integer {1}, integer {1} << 1128U};
  EXPECT(real_algebraic {subnormal}.to_double() == std::numeric_limits<double>::denorm_min());
  EXPECT_THROWS(static_cast<void>(two.to_string(0)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(real_algebraic {rational(1, 3)}.to_string(0)), std::invalid_argument);
}

TEST(poly_algebraic_moved)
{
  // A moved-from number is zero, its minimal polynomial x: usable as any other.
  real_algebraic        source   {root_of(2)};
  real_algebraic        target   {std::move(source)};
  const real_algebraic  left     {source}; // NOLINT(bugprone-use-after-move,hicpp-invalid-access-moved,clang-analyzer-cplusplus.Move)
  const ipoly           variable {0, 1};
  EXPECT(target == root_of(2) && left == real_algebraic {} && left.minimal_polynomial() == variable);
  EXPECT(left + target == target && left.to_string() == "0");
  real_algebraic other {rational(1, 3)};
  other = std::move(target);
  EXPECT(other == root_of(2) && real_algebraic {target} == real_algebraic {}); // NOLINT(bugprone-use-after-move,hicpp-invalid-access-moved,clang-analyzer-cplusplus.Move)
  real_algebraic& alias {other};
  other = std::move(alias);                                                    // NOLINT(clang-diagnostic-self-move)
  EXPECT(other == root_of(2));
}
