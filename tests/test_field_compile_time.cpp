// The field layer during compilation: results checked by the compiler.
#include <algebraical/field/field.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::zmod;

  // Fermat modulo 2^61 − 1, an inverse and a rational's residue.
  constexpr bool arithmetic()
  {
    const integer p {(integer {1} << 61) - 1};
    const zmod    x {123456789, p};
    return pow(x, p - 1) == 1 && inverse(x) * x == 1 && zmod(rational(1, 3), 7) == 5 && -zmod(2, 7) == 5;
  }

  // A square root modulo 8 · 9 · 7 = 504 by Hensel's lifting and the CRT, and a logarithm modulo 7681.
  constexpr bool functions()
  {
    const zmod root {sqrt(zmod(121, 504)).value_or(zmod {})};
    return root * root == 121 && root.value() * 2 <= 504 && log(pow(zmod(17, 7681), 1234), zmod(17, 7681)) == 1234;
  }

  static_assert(arithmetic());
  static_assert(functions());
} // namespace

TEST(field_compile_time)
{
  EXPECT(arithmetic());
  EXPECT(functions());
}
