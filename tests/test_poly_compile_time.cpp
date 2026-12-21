// The polynomial layer during compilation: results checked by the compiler.
#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using ipoly = polynomial<integer>;

  // A product by Kronecker's substitution, (x + 1)^4 · (x − 1)^4 = (x² − 1)^4, and its derivative.
  constexpr bool arithmetic()
  {
    const ipoly up   {ipoly {1, 1} *ipoly {1, 1} *ipoly {1, 1} *ipoly {1, 1}};
    const ipoly down {ipoly {-1, 1} *ipoly {-1, 1} *ipoly {-1, 1} *ipoly {-1, 1}};
    return up * down == ipoly {1, 0, -4, 0, 6, 0, -4, 0, 1} && derivative(ipoly {1, 1, 1}) == ipoly {1, 2};
  }

  // A GCD over Z, a resultant and a discriminant, a division modulo 7 and Bézout's identity over Q.
  constexpr bool functions()
  {
    const ipoly                f      {-6, 11, -6, 1};
    const ipoly                g      {2, -3, 1};
    const auto                 x      {polynomial<zmod>::from_integers({1, 2, 3, 4}, integer {7})};
    const auto                 y      {polynomial<zmod>::from_integers({5, 1}, integer {7})};
    const polynomial<rational> p      {rational(1, 2), rational(-3), rational(2, 3)};
    const polynomial<rational> q      {rational(1), rational(1)};
    const auto                 bezout {gcdext(p, q)};
    return gcd(f * integer {4}, g * integer {6}) == ipoly {4, -6, 2} && resultant(f, ipoly {1, 1}) == 24 &&
           discriminant(f) == 4 && (x / y) * y + (x % y) == x && bezout.s * p + bezout.t * q == bezout.gcd;
  }

  static_assert(arithmetic());
  static_assert(functions());
} // namespace

TEST(poly_compile_time)
{
  EXPECT(arithmetic());
  EXPECT(functions());
}
