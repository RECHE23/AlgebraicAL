// The functions of rationals: powers, the four roundings at and around the ties, continued fractions and their
// convergents, the best approximation under a bound (against fractions.Fraction.limit_denominator), and the
// simplest rational of an interval, checked by brute force over small denominators.
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/rational/rational.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;

  // The simplest rational of [low, high] by brute force: the first denominator with a multiple inside, and the
  // numerator nearest to zero.
  rational brute_simplest(const rational& low,
                          const rational& high)
  {
    for (integer d {1};; ++d) {
      const integer up   {algebraical::ceil(low * d)};
      const integer down {algebraical::floor(high * d)};
      if (up <= down) {
        if (up.sign() > 0) {
          return rational {up, d};
        }
        return rational {down.sign() < 0 ? down : integer {}, d};
      }
    }
  }
} // namespace

TEST(rational_functions_powers_and_roundings)
{
  EXPECT(algebraical::abs(rational(-2, 3)) == rational(2, 3));
  EXPECT(algebraical::abs(rational(2, 3)) == rational(2, 3));
  EXPECT(algebraical::pow(rational(-2, 3), 3) == rational(-8, 27));
  EXPECT(algebraical::pow(rational(-2, 3), -2) == rational(9, 4));
  EXPECT(algebraical::pow(rational {}, 0) == 1);
  EXPECT_THROWS((void)algebraical::pow(rational {}, -1), std::domain_error);
  const struct
  {
    int n, d, floor_, ceil_, trunc_, round_;
  } rows[] {{.n = 7, .d = 2, .floor_ = 3, .ceil_ = 4, .trunc_ = 3, .round_ = 4},
    {.n         = 5, .d = 2, .floor_ = 2, .ceil_ = 3, .trunc_ = 2, .round_ = 2},
    {.n         = -5, .d = 2, .floor_ = -3, .ceil_ = -2, .trunc_ = -2, .round_ = -2},
    {.n         = -7, .d = 2, .floor_ = -4, .ceil_ = -3, .trunc_ = -3, .round_ = -4},
    {.n         = 4, .d = 3, .floor_ = 1, .ceil_ = 2, .trunc_ = 1, .round_ = 1},
    {.n         = 5, .d = 3, .floor_ = 1, .ceil_ = 2, .trunc_ = 1, .round_ = 2},
    {.n         = -1, .d = 3, .floor_ = -1, .ceil_ = 0, .trunc_ = 0, .round_ = 0},
    {.n         = 6, .d = 1, .floor_ = 6, .ceil_ = 6, .trunc_ = 6, .round_ = 6}};
  for (const auto& row : rows) {
    const rational x {row.n, row.d};
    EXPECT(algebraical::floor(x) == row.floor_);
    EXPECT(algebraical::ceil(x) == row.ceil_);
    EXPECT(algebraical::trunc(x) == row.trunc_);
    EXPECT(algebraical::round(x) == row.round_);
  }
}

TEST(rational_functions_continued_fractions)
{
  const std::vector<integer> terms {algebraical::continued_fraction(rational(415, 93))};
  EXPECT(terms == (std::vector<integer> {4, 2, 6, 7}));
  EXPECT(algebraical::from_continued_fraction(terms) == rational(415, 93));
  EXPECT(algebraical::continued_fraction(rational(-7, 3)) == (std::vector<integer> {-3, 1, 2}));
  EXPECT(algebraical::continued_fraction(rational {5}) == (std::vector<integer> {5}));
  EXPECT(algebraical::continued_fraction(rational {}) == (std::vector<integer> {0}));
  const std::vector<rational> steps {algebraical::convergents(rational(415, 93))};
  EXPECT(steps == (std::vector<rational> {4, rational(9, 2), rational(58, 13), rational(415, 93)}));
  EXPECT_THROWS((void)algebraical::from_continued_fraction({}), std::domain_error);
  const std::vector<integer> vanishing {1, 0};
  EXPECT_THROWS((void)algebraical::from_continued_fraction(vanishing), std::domain_error);
  algebraical::splitmix64 g            {8};
  for (int k {0}; k < 200; ++k) {
    const rational x {integer {static_cast<std::int64_t>(g.next() >> 2U)} - integer {std::int64_t {1} << 61},
                      integer {1 + (g.next() >> 1U)}};
    EXPECT(algebraical::from_continued_fraction(algebraical::continued_fraction(x)) == x);
  }
}

TEST(rational_functions_approximations)
{
  // Fraction(3141592653589793, 10**15).limit_denominator(n) for n = 1, 7, 100, 1000, 30000.
  const rational pi {integer {3141592653589793}, integer {1000000000000000}};
  EXPECT(algebraical::limit_denominator(pi, 1) == 3);
  EXPECT(algebraical::limit_denominator(pi, 7) == rational(22, 7));
  EXPECT(algebraical::limit_denominator(pi, 100) == rational(311, 99));
  EXPECT(algebraical::limit_denominator(pi, 1000) == rational(355, 113));
  EXPECT(algebraical::limit_denominator(pi, 30000) == rational(94053, 29938));
  EXPECT(algebraical::limit_denominator(-pi, 1000) == rational(-355, 113));
  EXPECT(algebraical::limit_denominator(rational(3, 7), 10) == rational(3, 7));
  // A tie between the convergent and the semiconvergent keeps the convergent.
  EXPECT(algebraical::limit_denominator(rational(1, 4), 3) == rational(1, 3));
  EXPECT_THROWS((void)algebraical::limit_denominator(pi, 0), std::domain_error);
}

TEST(rational_functions_simplest_between)
{
  EXPECT(algebraical::simplest_between(rational(1, 3), rational(1, 2)) == rational(1, 2));
  EXPECT(algebraical::simplest_between(rational(-1, 2), rational(1, 3)) == 0);
  EXPECT(algebraical::simplest_between(rational(-1, 2), rational(-1, 3)) == rational(-1, 2));
  EXPECT(algebraical::simplest_between(rational(3, 2), rational(7, 2)) == 2);
  EXPECT(algebraical::simplest_between(rational {2}, rational(7, 2)) == 2);
  EXPECT(algebraical::simplest_between(rational(355, 113), rational(355, 113)) == rational(355, 113));
  EXPECT_THROWS((void)algebraical::simplest_between(rational {1}, rational {0}), std::domain_error);
  algebraical::splitmix64 g {9};
  for (int k {0}; k < 300; ++k) {
    const rational a {static_cast<std::int64_t>(g.below(2001)) - 1000, static_cast<std::int64_t>(1 + g.below(60))};
    const rational b {a + rational {static_cast<std::int64_t>(g.below(50)), static_cast<std::int64_t>(1 + g.below(400))}};
    EXPECT(algebraical::simplest_between(a, b) == brute_simplest(a, b));
  }
}
