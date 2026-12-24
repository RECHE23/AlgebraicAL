// The real roots of integer and rational polynomials: isolation (irrational pairs, roots at 0, dyadic roots found
// exactly at a bisection's midpoint, an interval starting at such a root, repeated roots from different parts of the
// square-free decomposition whose intervals meet, Wilkinson's 20 roots, Mignotte's two roots a hair apart, none at
// all), the balls (exact roots, irrational ones at several precisions, close roots parted by more bits) and the zero
// polynomial, which every value roots.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::real_root_interval;
  namespace detail = algebraical::detail;
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;

  // A precision the compiler cannot fold, so that every branch runs.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  // Whether the intervals, increasing and disjoint, hold one sign change each of f, which has no rational root.
  bool isolates(const ipoly&                           f,
                const std::vector<real_root_interval>& found)
  {
    std::vector<rational> c;
    for (const integer& a : f.coefficients()) {
      c.emplace_back(a);
    }
    const qpoly q {c};
    for (std::size_t i {0}; i < found.size(); ++i) {
      const real_root_interval& r {found[i]};
      if (!(r.lower < r.upper) || q(r.lower).sign() * q(r.upper).sign() >= 0 ||
          (i > 0 && found[i - 1].upper > r.lower)) {
        return false;
      }
    }
    return true;
  }

  // Whether the intervals hold the known roots, one each in order: equal to an exact one, strictly inside an open one.
  bool encloses(const std::vector<real_root_interval>& found,
                const std::vector<rational>&           roots)
  {
    if (found.size() != roots.size()) {
      return false;
    }
    for (std::size_t i {0}; i < found.size(); ++i) {
      const real_root_interval& r      {found[i]};
      const bool                inside {r.lower == r.upper ? r.lower == roots[i]
                                                           : r.lower < roots[i] && roots[i] < r.upper};
      if (!inside || (i > 0 && found[i - 1].upper > r.lower)) {
        return false;
      }
    }
    return true;
  }

  // Whether a ball holds the rational x.
  bool holds(const ball&     b,
             const rational& x)
  {
    const rational middle {b.midpoint().to_rational()};
    const rational radius {b.radius().to_rational()};
    return middle - radius <= x && x <= middle + radius;
  }
} // namespace

TEST(poly_real_roots_isolation)
{
  // x^2 − 2: ±√2, one interval on each side of 0.
  const auto two {real_root_intervals(ipoly {-2, 0, 1})};
  EXPECT_EQ(two.size(), std::size_t {2});
  EXPECT(isolates(ipoly {-2, 0, 1}, two) && two[0].upper <= rational {0} && rational {0} <= two[1].lower);
  // x^3 − x: −1 and 1 in intervals ending at 0, which is exact.
  const auto three {real_root_intervals(ipoly {0, -1, 0, 1})};
  EXPECT(encloses(three, {rational {-1}, rational {0}, rational {1}}));
  EXPECT((three[0] == real_root_interval {.lower = rational {-2}, .upper = rational {0}, .multiplicity = 1}));
  EXPECT((three[1] == real_root_interval {.lower = rational {0}, .upper = rational {0}, .multiplicity = 1}));
  // (2x − 1)(3x − 1)(x − 1)(4x − 1)(x − 3): 1/2, 1/4 and 1 exact where the continued fractions split; 1/3 found there
  // too but not dyadic, so isolated between bounds of its neighbours' roots, then in a dyadic cell.
  const ipoly five   {ipoly {-1, 2} *ipoly {-1, 3} *ipoly {-1, 1} *ipoly {-1, 4} *ipoly {-3, 1}};
  const auto  fifths {real_root_intervals(five)};
  EXPECT(encloses(fifths, {rational(1, 4), rational(1, 3), rational(1, 2), rational {1}, rational {3}}));
  EXPECT(fifths[0].lower == rational(1, 4) && fifths[0].upper == rational(1, 4));
  EXPECT(fifths[1].lower == rational(5, 16) && fifths[1].upper == rational(11, 32));
  // The mirror, (2x + 1)(3x + 1)(x + 1)(4x + 1)(x + 3): −1/2, −1/4 and −1 exact on the negative side.
  const ipoly mirror {ipoly {1, 2} *ipoly {1, 3} *ipoly {1, 1} *ipoly {1, 4} *ipoly {3, 1}};
  EXPECT(encloses(real_root_intervals(mirror),
                  {rational {-3}, rational {-1}, rational(-1, 2), rational(-1, 3), rational(-1, 4)}));
  // x^4 − 10x^2 + 1: ±√2 ± √3, four irrational roots.
  const auto four {real_root_intervals(ipoly {1, 0, -10, 0, 1})};
  EXPECT(four.size() == 4 && isolates(ipoly {1, 0, -10, 0, 1}, four));
  // x^2 + 1 and the constants have no real root.
  EXPECT(real_root_intervals(ipoly {1, 0, 1}).empty() && real_root_intervals(ipoly {7}).empty());
  // x itself, and x^3: the root 0, once and thrice.
  EXPECT((real_root_intervals(ipoly {0, 1}) ==
          std::vector<real_root_interval> {{.lower = rational {0}, .upper = rational {0}, .multiplicity = 1}}));
  EXPECT(real_root_intervals(ipoly {0, 0, 0, 5})[0].multiplicity == 3);
  // A root bound below 1: 4x^2 − 1, ±1/2.
  EXPECT(real_root_intervals(ipoly {-1, 0, 4}).size() == 2);
  EXPECT_THROWS(static_cast<void>(real_root_intervals(ipoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_root_intervals(qpoly {})), std::domain_error);
}

TEST(poly_real_roots_multiplicities)
{
  // (x − 1)^2 (x^2 − 2)^3 (3x − 1): the parts' intervals meet and are parted.
  const ipoly two   {ipoly {-2, 0, 1}};
  const ipoly p     {ipoly {-1, 1} *ipoly {-1, 1} *two * two * two * ipoly {-1, 3}};
  const auto  found {real_root_intervals(p)};
  EXPECT_EQ(found.size(), std::size_t {4});
  EXPECT(found[0].multiplicity == 3 && found[1].multiplicity == 1 && found[2].multiplicity == 2 &&
         found[3].multiplicity == 3);
  EXPECT(found[2].lower == rational {1} && found[2].upper == rational {1});
  EXPECT(found[1].lower < rational(1, 3) && rational(1, 3) < found[1].upper && found[1].upper <= rational {1});
  EXPECT(found[2].upper <= found[3].lower && found[0].upper < found[1].lower);
  // (x − 1)^2 (x − 8)^2 (x − 9): 8, found exactly at a midpoint, inside the interval (0, 32) of 9, which is bisected
  // around it.
  const ipoly eight {ipoly {8, -9, 1} *ipoly {8, -9, 1} *ipoly {-9, 1}};
  const auto  apart {real_root_intervals(eight)};
  EXPECT(encloses(apart, {rational {1}, rational {8}, rational {9}}) && apart[1].multiplicity == 2 &&
         apart[2].multiplicity == 1);
  // x^2 (x − 1/2) over Q: 0 twice, 1/2 once.
  const auto q {real_root_intervals(qpoly {rational {0}, rational {0}, rational(-1, 2), rational {1}})};
  EXPECT(encloses(q, {rational {0}, rational(1, 2)}) && q[0].multiplicity == 2 && q[1].multiplicity == 1);
}

TEST(poly_real_roots_continued_fractions)
{
  // 2/3 found at a split of a node whose map increases, not dyadic: isolated between its neighbours' bounds.
  const ipoly rational_pair {ipoly {-2, 3} *ipoly {-9, 10}};
  EXPECT(encloses(real_root_intervals(rational_pair), {rational(2, 3), rational(9, 10)}));
  // Degree 40: the evaluation splits its coefficients twice over.
  std::vector<integer> c(41, integer {});
  c.front() = integer {-3};
  c.back()  = integer {1};
  const ipoly forty     {c};
  const auto  two_roots {real_root_intervals(forty)};
  EXPECT(two_roots.size() == 2 && isolates(forty, two_roots));
  // A grid point on the root itself.
  const detail::isolated_root hit {detail::dyadic_cell({integer {-1}, integer {1}}, rational {0}, rational {2}, -1, 0)};
  EXPECT(hit.exact && detail::lower_end(hit) == rational {1});
}

TEST(poly_real_roots_refinement)
{
  // Abbott's refinement: both ends roots (no secant, a bisection lands on 1); the secant's grid point on the root; its
  // neighbour on the root.
  detail::isolated_root between {.c = integer {}, .e = 1, .exact = false, .left_sign = 1, .factor = 0, .grid = 2};
  detail::refine({integer {}, integer {2}, integer {-3}, integer {1}}, between);
  EXPECT(between.exact && detail::lower_end(between) == rational {1});
  detail::isolated_root secant {.c = integer {}, .e = 1, .exact = false, .left_sign = -1, .factor = 0, .grid = 2};
  detail::refine({integer {-1}, integer {1}}, secant);
  EXPECT(secant.exact && detail::lower_end(secant) == rational {1});
  detail::isolated_root next {.c = integer {}, .e = 1, .exact = false, .left_sign = -1, .factor = 0, .grid = 2};
  detail::refine({integer {-1}, integer {}, integer {1}}, next);
  EXPECT(next.exact && detail::lower_end(next) == rational {1});
}

TEST(poly_real_roots_hard)
{
  // Wilkinson's polynomial (x − 1)(x − 2)…(x − 20): twenty integer roots, the even ones exact.
  ipoly wilkinson {1};
  for (int k {1}; k <= 20; ++k) {
    wilkinson = wilkinson * ipoly {-k, 1};
  }
  std::vector<rational> integers;
  for (int k {1}; k <= 20; ++k) {
    integers.emplace_back(k);
  }
  EXPECT(encloses(real_root_intervals(wilkinson), integers));
  // Mignotte's x^7 − 2(50x − 1)^2: two roots within 10^-6 of 1/50, and a third.
  const ipoly mignotte {ipoly {0, 0, 0, 0, 0, 0, 0, 1} - ipoly {2} *ipoly {-1, 50} *ipoly {-1, 50}};
  const auto  close    {real_root_intervals(mignotte)};
  EXPECT(close.size() == 3 && isolates(mignotte, close));
  EXPECT(close[0].upper <= close[1].lower && close[1].upper - close[0].lower < rational(1, 10000));
}

TEST(poly_real_roots_balls)
{
  // The precision is checked even when there is no root to enclose.
  EXPECT_THROWS(static_cast<void>(real_roots(ipoly {1, 0, 1}, 0)), std::invalid_argument);
  // ±√2 at 64 bits: each ball within a few units of the last place, holding its root and not its opposite.
  const std::size_t p     {opaque(64)};
  const auto        roots {real_roots(ipoly {-2, 0, 1}, p)};
  EXPECT_EQ(roots.size(), std::size_t {2});
  const bigfloat root_two {sqrt(bigfloat {integer {2}, 200}, 200)};
  EXPECT(roots[1].value.contains(root_two) && roots[0].value.contains(-root_two));
  EXPECT(!roots[1].value.contains(-root_two));
  EXPECT(roots[1].value.radius() < bigfloat::from_parts(integer {1}, -60, 53) && roots[1].value.precision() == p);
  // Exact roots give exact balls: (2x − 1)(x + 3), and 0.
  const auto exact {real_roots(ipoly {-1, 2} *ipoly {3, 1} *ipoly {0, 1}, p)};
  EXPECT(exact.size() == 3 && exact[0].value.is_exact() && exact[1].value.is_exact() && exact[2].value.is_exact());
  EXPECT(holds(exact[0].value, rational {-3}) && holds(exact[2].value, rational(1, 2)));
  // An exact root of more bits than the precision: 1023/1024 at 4 bits, enclosed.
  const auto fine {real_roots(ipoly {-1023, 1024}, opaque(4))};
  EXPECT(holds(fine[0].value, rational(1023, 1024)) && !fine[0].value.is_exact());
  // Mignotte's two close roots at 10 bits take more bits, as many as part them.
  const ipoly mignotte {ipoly {0, 0, 0, 0, 0, 0, 0, 1} - ipoly {2} *ipoly {-1, 50} *ipoly {-1, 50}};
  const auto  close    {real_roots(mignotte, opaque(10))};
  EXPECT_EQ(close.size(), std::size_t {3});
  EXPECT(close[0].value.precision() > 10 && close[1].value.precision() > 10 && close[2].value.precision() == 10);
  // Abbott's refinement: 1/3 between the roots 1/4 and 1/2 of its own factor (no secant through two zeros), a
  // dyadic root landing on a grid point (3/8), and irrational roots at 1000 bits.
  const ipoly five    {ipoly {-1, 2} *ipoly {-1, 3} *ipoly {-1, 4} *ipoly {-3, 1}};
  const auto  thirds  {real_roots(five, p)};
  EXPECT(thirds.size() == 4 && holds(thirds[1].value, rational(1, 3)) && !thirds[1].value.is_exact());
  const auto eighths  {real_roots(ipoly {-3, 8}, p)};
  EXPECT(eighths.size() == 1 && eighths[0].value.is_exact() && holds(eighths[0].value, rational(3, 8)));
  const auto     deep {real_roots(ipoly {1, 0, -10, 0, 1}, opaque(1000))};
  const bigfloat sum  {sqrt(bigfloat {integer {2}, 1100}, 1100) + sqrt(bigfloat {integer {3}, 1100}, 1100)};
  EXPECT(deep.size() == 4 && deep[3].value.contains(sum) && deep[3].value.radius() < bigfloat::from_parts(integer {1}, -990, 53));
  // Negative irrational roots and repeated ones over Q: (x + 1/3)^2 (x^2 − 3).
  const qpoly q  {qpoly {rational(1, 3), rational {1}} *qpoly {rational(1, 3), rational {1}} *
                  qpoly {rational {-3}, rational {0}, rational {1}}};
  const auto  rq {real_roots(q, p)};
  EXPECT(rq.size() == 3 && rq[1].multiplicity == 2 && holds(rq[1].value, rational(-1, 3)));
  EXPECT_THROWS(static_cast<void>(real_roots(ipoly {}, p)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(real_roots(qpoly {}, p)), std::domain_error);
}
