// Complex balls: construction, predicates, text, and the four operations holding the images of their operands' points,
// a divisor that may be 0 giving the indeterminate ball.
#include <cstddef>
#include <cstdint>
#include <string>

#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::complex_ball;

  // A precision the compiler cannot fold, so that every branch runs.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  bigfloat value(std::int64_t m,
                 std::int64_t e = 0)
  {
    return bigfloat::from_parts(integer {m}, e);
  }

  ball exact(std::int64_t m,
             std::int64_t e = 0)
  {
    return ball {value(m, e)};
  }
} // namespace

TEST(real_complex_construction)
{
  const complex_ball zero  {};
  EXPECT(zero.is_real() && zero.is_finite() && zero.contains(bigfloat {}, bigfloat {}));
  const complex_ball three {exact(3)};
  EXPECT(three.is_real() && three.real().midpoint() == value(3) && three.to_string() == exact(3).to_string());
  const complex_ball z     {exact(1), exact(-2)};
  EXPECT(!z.is_real() && z.contains(value(1), value(-2)) && !z.contains(value(1), value(2)));
  EXPECT(z.to_string() == exact(1).to_string() + " - " + exact(2).to_string() + "i");
  EXPECT(conj(z).to_string() == exact(1).to_string() + " + " + exact(2).to_string() + "i");
  EXPECT((-z).contains(value(-1), value(2)) && conj(z).contains(value(1), value(2)));
  const complex_ball wide       {ball {value(1), value(1, -1)}, ball {value(-2), value(1, -1)}};
  EXPECT(wide.contains(z) && !z.contains(wide) && overlaps(wide, z) && !overlaps(wide, conj(z)));
  const complex_ball none       {complex_ball::indeterminate(opaque(53))};
  const complex_ball half       {exact(1), ball::indeterminate()};
  EXPECT(!none.is_finite() && !half.is_finite() && z.is_finite());
  const complex_ball other_half {ball::indeterminate(), exact(1)};
  EXPECT(!other_half.is_finite() && !z.contains(value(2), value(-2)) && !wide.contains(conj(z)));
}

TEST(real_complex_arithmetic)
{
  const std::size_t  p {opaque(64)};
  const complex_ball a {exact(1), exact(2)};  // 1 + 2i
  const complex_ball b {exact(3), exact(-1)}; // 3 − i
  EXPECT(add(a, b, p).contains(value(4), value(1)) && sub(a, b, p).contains(value(-2), value(3)));
  // (1 + 2i)(3 − i) = 5 + 5i; (1 + 2i) / (3 − i) = (1 + 7i) / 10.
  const complex_ball product  {mul(a, b, p)};
  EXPECT(product.contains(value(5), value(5)) && product.real().is_exact());
  const complex_ball quotient {div(a, b, p)};
  EXPECT(quotient.real().contains(bigfloat {algebraical::rational(1, 10), 200}) &&
         quotient.imaginary().contains(bigfloat {algebraical::rational(7, 10), 200}));
  EXPECT(quotient.real().radius() < value(1, -60));
  // i² = −1 exactly; a divisor whose ball holds 0 gives the indeterminate ball.
  const complex_ball i           {exact(0), exact(1)};
  EXPECT(mul(i, i, p).contains(value(-1), bigfloat {}) && mul(i, i, p).is_real());
  const complex_ball around_zero {ball {bigfloat {}, value(1, -3)}, ball {value(1, -4), value(1, -3)}};
  EXPECT(!div(a, around_zero, p).is_finite());
  // Inexact operands: the product holds the image of every pair of points.
  const complex_ball rough  {ball {value(1), value(1, -10)}, ball {value(1), value(1, -10)}};
  const complex_ball square {mul(rough, rough, p)};
  EXPECT(square.contains(bigfloat {}, value(2)) && square.contains(value(4097, -22) - value(4097, -22), value(2)));
  EXPECT(algebraical::real::detail::largest_modulus(b) >= value(3) &&
         algebraical::real::detail::largest_modulus(b) < value(32, -3));
}
