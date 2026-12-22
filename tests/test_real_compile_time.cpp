// The real layer during compilation: results checked by the compiler.
#include <string>

#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  // 1/3 to 53 bits is the double's; √2 to 64 bits, rounded down and up, brackets it by one unit.
  constexpr bool arithmetic()
  {
    const bigfloat third                                                                                                                                                    {bigfloat {integer {1}} / bigfloat {integer {3}}};
    const bigfloat two                                                                                                                                                      {integer {2}, 64};
    const bigfloat low                                                                                                                                                      {sqrt(two, 64, rounding_mode::toward_negative)};
    const bigfloat high                                                                                                                                                     {sqrt(two, 64, rounding_mode::toward_positive)};
    return third.mantissa() == integer {6004799503160661} && third.exponent() == -54 && low * low < two &&
                                                                                                    high * high > two && sub(high, low, 64) == bigfloat::from_parts(integer {1}, -63);
  }

  // Decimal text read and written, a double's value, and the special values.
  constexpr bool conversions()
  {
    constexpr double point_one {0.1};
    return bigfloat::from_string("0.1") == bigfloat {point_one} && bigfloat {point_one}.to_double() == point_one &&
           bigfloat(rational(1, 3)).to_string(5) == std::string {"3.3333e-1"} &&
           (bigfloat::infinity() - bigfloat::infinity()).is_nan() && bigfloat::zero(true).to_string() == "-0";
  }

  static_assert(arithmetic());
  static_assert(conversions());
} // namespace

TEST(real_compile_time)
{
  EXPECT(arithmetic());
  EXPECT(conversions());
}
