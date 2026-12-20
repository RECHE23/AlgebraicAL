// Half-GCD: the subquadratic GCD against Lehmer's, with thresholds forced low so that small operands recurse deeply,
// on random pairs with a planted common factor, consecutive Fibonacci numbers (all quotients 1), huge quotients,
// powers of two and equal operands; the matrix hgcd returns checked against its contract; and the same during
// compilation.
#include <cstddef>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  namespace detail = algebraical::detail;

  // A positive integer of `limbs` limbs, some of them all ones.
  integer random_natural(algebraical::splitmix64& g,
                         std::size_t              limbs)
  {
    std::vector<limb> magnitude(limbs);
    for (limb& x : magnitude) {
      x = g.below(5) == 0 ? ~limb {0} : g.next();
    }
    magnitude.back() |= limb {1} << 40U;
    return integer::from_limbs(magnitude);
  }

  integer lehmer(const integer& a,
                 const integer& b)
  {
    return detail::lehmer_gcd(a, b, false).first;
  }

  // Fibonacci numbers F(n) and F(n + 1).
  std::pair<integer, integer> fibonacci(std::size_t n)
  {
    integer a {0};
    integer b {1};
    for (std::size_t i {0}; i < n; ++i) {
      integer next {a + b};
      a = std::move(b);
      b = std::move(next);
    }
    return {a, b};
  }

  // The contract of hgcd on (a, b): (a, b) = M · (α, β), det M = ±1 as `odd` says, α >= β, and, when a step was
  // taken, β above 2^s with no further step possible (α mod β <= 2^s).
  bool hgcd_holds(const integer& a,
                  const integer& b,
                  std::size_t    base)
  {
    const detail::hgcd_result  result     {detail::hgcd(a, b, true, base)};
    const detail::hgcd_matrix& m          {result.m};
    const integer&             alpha      {result.a};
    const integer&             beta       {result.b};
    const integer              floor      {integer {1} << ((a.bit_length() / 2) + 1)};
    const integer              det        {(m.m11 * m.m22) - (m.m12 * m.m21)};
    const bool                 product    {(m.m11 * alpha) + (m.m12 * beta) == a && (m.m21 * alpha) + (m.m22 * beta) == b};
    const bool                 unimodular {det == (m.odd ? integer {-1} : integer {1})};
    const bool                 ordered    {alpha >= beta && !m.m11.is_negative() && !m.m12.is_negative() && !m.m21.is_negative() &&
                                           !m.m22.is_negative()};
    const bool reduced                    {!m.moved || (beta > floor && alpha % beta <= floor)};
    return product && unimodular && ordered && reduced;
  }

  constexpr bool compile_time_gcd()
  {
    // 3^80 · 7 and 3^80 · 11 · 2^5, about three limbs each, through half-GCD with every threshold at 1 and 2.
    const integer common {algebraical::pow(integer {3}, 80)};
    const integer a      {common * 7};
    const integer b      {common * 11 * 32};
    return detail::subquadratic_gcd(a, b, 1, 1) == common && detail::subquadratic_gcd(b, a, 0, 2) == common;
  }

  static_assert(compile_time_gcd());
} // namespace

TEST(integer_hgcd_random)
{
  algebraical::splitmix64 g {20261220};
  for (std::size_t round {0}; round < 300; ++round) {
    const integer     common {random_natural(g, 1 + g.below(6))};
    const integer     a {common * random_natural(g, 1 + g.below(40))};
    const integer     b {common * random_natural(g, 1 + g.below(40))};
    const std::size_t top      {g.below(3)};
    const std::size_t base     {1 + g.below(6)};
    const integer     expected {lehmer(a, b)};
    EXPECT_EQ(detail::subquadratic_gcd(a, b, top, base), expected);
    EXPECT_EQ(detail::subquadratic_gcd(b, a, top, base), expected);
    EXPECT(hgcd_holds(a >= b ? a : b, a >= b ? b : a, base));
  }
}

TEST(integer_hgcd_shapes)
{
  // All quotients 1: the longest Euclidean sequences.
  const auto [f, g] {fibonacci(3000)};
  EXPECT_EQ(detail::subquadratic_gcd(g, f, 0, 2), integer {1});
  EXPECT(hgcd_holds(g, f, 2));
  // One huge quotient, then a random pair.
  algebraical::splitmix64 r     {7};
  const integer           small {random_natural(r, 3)};
  const integer           huge  {(small * random_natural(r, 30)) + 12345};
  EXPECT_EQ(detail::subquadratic_gcd(huge, small, 0, 2), lehmer(huge, small));
  EXPECT(hgcd_holds(huge, small, 2));
  // Powers of two; equal operands; zero.
  const integer two_big {integer {1} << 3000};
  EXPECT_EQ(detail::subquadratic_gcd(two_big, integer {1} << 1700, 0, 2), integer {1} << 1700);
  EXPECT_EQ(detail::subquadratic_gcd(two_big, two_big, 0, 2), two_big);
  EXPECT_EQ(detail::subquadratic_gcd(two_big, integer {}, 0, 2), two_big);
  EXPECT(hgcd_holds(two_big, two_big, 2));
  EXPECT(hgcd_holds(two_big, two_big - 1, 2));
  EXPECT(hgcd_holds(two_big, integer {5}, 2));  // b below 2^s: the identity
}

TEST(integer_hgcd_public)
{
  // Past the threshold, the public gcd takes half-GCD.
  algebraical::splitmix64 g {11};
  const integer           common {random_natural(g, 40)};
  const std::size_t       size {detail::gcd_hgcd_limbs + 300};
  const integer           a {common * random_natural(g, size)};
  const integer           b {common * random_natural(g, size + 5)};
  const integer           expected {lehmer(a, b)};
  EXPECT_EQ(algebraical::gcd(a, b), expected);
  EXPECT_EQ(algebraical::gcd(-b, a), expected);
  EXPECT(expected % common == 0);
  EXPECT_EQ(algebraical::gcd(a, common), common);  // one operand past the threshold, the other below
}

TEST(integer_hgcd_compile_time)
{
  EXPECT(compile_time_gcd());
}
