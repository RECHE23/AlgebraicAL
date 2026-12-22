// algebraical::integer: construction from built-in integers, text, limbs and doubles; the conversions back; the
// observers; the arithmetic, shift and two's-complement bitwise operators in every sign case; the division under its
// four roundings; and freeze_integer. Reference values come from CPython's int.
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/functions.hpp>
#include <algebraical/integer/value.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  using algebraical::limb_max;
  using algebraical::rounding;

  // 3^200 · 7^150, from CPython.
  constexpr std::string_view three_200   {"1fd5863c3eb0469ec21a937a76f3432ffd73d97e447606b683ecf6f6e4a7ae225bfaff1eaaf8b0a1"};
  constexpr std::string_view seven_150   {"225fb2b4d30f724ecc6756cf1e0dff8fd714106fb48ac73f589329f2cab775e815ce46cb7fd9201b01"
                                          "f8913f3087c4733175180d11"};
  constexpr std::string_view product_hex {"4464249c465dc1b57314b850a990641ed2a5b5738dff00e1b10d34e81fd31f41f24bc288967a66"
                                          "4585133600bb6d66e214f9568aac9ca9daca813cb106f77f40839dcc04538752dad35741b4ef"
                                          "da05e55dad0097d5cd951931f93e7b1"};

  // A random integer of up to `limbs` limbs, of either sign.
  integer random_integer(algebraical::splitmix64& g,
                         std::size_t              limbs)
  {
    std::vector<limb> magnitude(static_cast<std::size_t>(g.below(limbs + 1)));
    for (limb& x : magnitude) {
      const limb kind {g.below(6)};
      x = g.next();
      if (kind == 0) {
        x = limb_max;
      }
      else if (kind == 1) {
        x = 0;
      }
    }
    return integer::from_limbs(magnitude, g.below(2) == 0);
  }

  constexpr bool text_round_trip()
  {
    const integer x {"-123456789012345678901234567890123456789"};
    return x.to_string() == "-123456789012345678901234567890123456789" && integer {x.to_string(36), 36} == x
           && integer {x.to_string(2), 2} == x && x.is_negative();
  }

  constexpr bool arithmetic()
  {
    const integer a {std::string_view {three_200}, 16};
    const integer b {std::string_view {seven_150}, 16};
    const integer p {a * b};
    return p.to_string(16) == product_hex && p / b == a && p % b == 0 && (p + 1) % a == 1 && -p / a == -b;
  }

  static_assert(text_round_trip());
  static_assert(arithmetic());
  static_assert(integer {-5} >> 1 == -3 && (integer {-6} & integer {3}) == 2);

  constexpr auto factorial_30 = [] { return algebraical::factorial(30); };
  constexpr auto negative     = [] { return -(integer {1} << 200); };
  constexpr auto zero         = [] { return integer {}; };
  constexpr auto frozen_30       {algebraical::freeze_integer<factorial_30>()};
  constexpr auto frozen_negative {algebraical::freeze_integer<negative>()};
  constexpr auto frozen_zero     {algebraical::freeze_integer<zero>()};
  static_assert(frozen_30.magnitude.size() == 2 && !frozen_30.negative);
  static_assert(frozen_negative.magnitude.size() == 4 && frozen_negative.negative);
  static_assert(frozen_zero.magnitude.empty());
} // namespace

TEST(integer_value_builtin_construction)
{
  EXPECT_EQ(integer {}.sign(), 0);
  EXPECT_EQ(integer {0}.to_string(), "0");
  EXPECT_EQ(integer {std::numeric_limits<std::int64_t>::min()}.to_string(), "-9223372036854775808");
  EXPECT_EQ(integer {std::numeric_limits<std::uint64_t>::max()}.to_string(), "18446744073709551615");
  EXPECT_EQ(integer {std::int8_t {-128}}.to_string(), "-128");
  EXPECT_EQ(integer {'A'}.to_string(), "65");
  EXPECT((integer {std::numeric_limits<std::int64_t>::min()}.to<std::int64_t>()
          == std::numeric_limits<std::int64_t>::min()));
  EXPECT_EQ(integer {-1}.to<int>(), -1);
  EXPECT_EQ(integer {}.to<unsigned>(), 0U);
  EXPECT_EQ(integer {limb_max}.to<std::uint64_t>(), limb_max);
  EXPECT(integer {127}.fits<std::int8_t>());
  EXPECT(!integer {128}.fits<std::int8_t>());
  EXPECT(integer {-128}.fits<std::int8_t>());
  EXPECT(!integer {-129}.fits<std::int8_t>());
  EXPECT(!integer {-1}.fits<unsigned>());
  EXPECT(!(integer {1} << 64).fits<std::uint64_t>());
  EXPECT_THROWS((void)integer {300}.to<std::uint8_t>(), std::out_of_range);
  EXPECT_THROWS((void)integer {-1}.to<std::uint8_t>(), std::out_of_range);
  EXPECT_THROWS((void)(integer {1} << 64).to<std::int64_t>(), std::out_of_range);
  EXPECT_EQ(integer {-128}.to<std::int8_t>(), std::int8_t {-128});
}

// A value moved from is zero, not a negative zero: equal to 0, of sign 0, its bits clear; and a value moved into
// itself is kept.
TEST(integer_value_moves)
{
  // The state moved from is what is tested.
  // NOLINTBEGIN(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  for (const integer& x : {integer {-5}, -(integer {1} << 200), integer {7}}) {
    integer from {x};
    integer to   {std::move(from)};
    EXPECT_EQ(to, x);
    EXPECT_EQ(from, 0);
    EXPECT_EQ(from.sign(), 0);
    EXPECT(!from.is_negative());
    EXPECT(!from.test_bit(3));
    integer other {x};
    to = integer {3};
    to = std::move(other);
    EXPECT_EQ(to, x);
    EXPECT_EQ(other, 0);
    integer& alias {to};
    to = std::move(alias);
    EXPECT_EQ(to, x);
  }
  // NOLINTEND(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  static_assert(std::is_nothrow_move_constructible_v<integer> && std::is_nothrow_move_assignable_v<integer>);
}

TEST(integer_value_text)
{
  EXPECT_EQ(integer {"0"}.sign(), 0);
  EXPECT_EQ(integer {"-0"}.sign(), 0);
  EXPECT(!integer {"-0"}.is_negative());
  EXPECT_EQ(integer {"+42"}, 42);
  EXPECT_EQ(integer("ff", 16), 255);
  EXPECT_EQ(integer("FF", 16), 255);
  EXPECT_EQ(integer("Zz", 36), 1295);
  EXPECT_EQ((integer("zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz", 36).to_string()),
            "178689910246017054531432477289437798228285773001601743140683775");
  // Leading zeros across a whole chunk, under a minus sign.
  EXPECT_EQ(integer {"-00000000000000000000000000000000000000012"}, -12);
  EXPECT_THROWS((void)integer {""}, std::invalid_argument);
  EXPECT_THROWS((void)integer {"-"}, std::invalid_argument);
  EXPECT_THROWS((void)integer {"12a"}, std::invalid_argument);
  EXPECT_THROWS((void)integer("12", 2), std::invalid_argument);
  EXPECT_THROWS((void)integer {"1 2"}, std::invalid_argument);
  EXPECT_THROWS((void)integer {"!"}, std::invalid_argument);
  EXPECT_THROWS((void)integer("1_", 36), std::invalid_argument);
  EXPECT_THROWS((void)integer("1~", 36), std::invalid_argument);
  EXPECT_THROWS((void)integer("1", 1), std::invalid_argument);
  EXPECT_THROWS((void)integer("1", 37), std::invalid_argument);
  EXPECT_THROWS((void)integer {1}.to_string(37), std::invalid_argument);
  EXPECT_THROWS((void)integer {1}.to_string(0), std::invalid_argument);
  EXPECT_EQ(integer {}.to_string(16), "0");
  EXPECT_EQ(integer {-255}.to_string(16), "-ff");
  EXPECT_EQ(integer {5}.to_string(2), "101");
  EXPECT_EQ((integer {1} << 64).to_string(8), "2000000000000000000000");
  EXPECT_EQ((integer {1} << 64).to_string(32), "g000000000000");
  EXPECT_EQ((integer {10}.to_string(3)), "101");
  EXPECT(text_round_trip());
  algebraical::splitmix64 g {21};
  for (unsigned base {2}; base <= 36; ++base) {
    for (int k {0}; k < 20; ++k) {
      const integer x {random_integer(g, 6)};
      EXPECT_EQ(integer(x.to_string(base), base), x);
    }
  }
}

// Text by halves, past radix_threshold: powers of the base (a one and zeros, so whole halves are zero and padded),
// their predecessors (all the largest digit), leading zeros on input, and round trips of random values.
TEST(integer_value_long_text)
{
  for (const unsigned base : {3U, 7U, 10U, 36U}) {
    for (const std::uint64_t exponent : {std::uint64_t {700}, std::uint64_t {2500}}) {
      const integer power {algebraical::pow(integer {base}, exponent)};
      std::string   one_and_zeros(static_cast<std::size_t>(exponent) + 1, '0');
      one_and_zeros[0] = '1';
      EXPECT(power.to_string(base) == one_and_zeros);
      EXPECT(integer(one_and_zeros, base) == power);
      const std::string largest(static_cast<std::size_t>(exponent), base == 36 ? 'z' : static_cast<char>('0' + base - 1));
      EXPECT((power - 1).to_string(base) == largest);
      EXPECT(integer(largest, base) == power - 1);
      EXPECT(integer(std::string(3000, '0') + "12", base) == integer {base + 2});
    }
  }
  // 10^40000 + 7^2000: deep in the halves, a remainder of 88 limbs (past to_text_threshold) led by a whole half of
  // zeros.
  const integer     seven        {algebraical::pow(integer {7}, 2000)};
  const integer     spread_value {algebraical::pow(integer {10}, 40000) + seven};
  const std::string tail         {seven.to_string()};
  std::string       spread(40001 - tail.size(), '0');
  spread[0] = '1';
  spread   += tail;
  EXPECT(seven.limbs().size() >= 80);
  EXPECT(spread_value.to_string() == spread);
  EXPECT(integer {spread} == spread_value);
  algebraical::splitmix64 g {77};
  for (int k {0}; k < 30; ++k) {
    std::vector<limb> magnitude(1 + static_cast<std::size_t>(g.below(400)));
    for (limb& x : magnitude) {
      x = g.below(6) == 0 ? 0 : g.next();
    }
    const integer     x    {integer::from_limbs(magnitude, k % 2 == 0)};
    const unsigned    base {k % 3 == 0 ? 10U : static_cast<unsigned>(3 + g.below(34))};
    const std::string text {x.to_string(base)};
    EXPECT(integer(text, base) == x);
    EXPECT(text.empty() || text[text[0] == '-' ? 1 : 0] != '0' || x.is_zero());
  }
}

TEST(integer_value_limbs_and_doubles)
{
  const std::vector<limb> padded {5, 0, 0};
  EXPECT_EQ(integer::from_limbs(padded), 5);
  EXPECT_EQ(integer::from_limbs(padded, true), -5);
  EXPECT(!integer::from_limbs(std::vector<limb> {0, 0}, true).is_negative());
  EXPECT_EQ(integer {7}.limbs().size(), 1U);

  EXPECT_EQ(integer::from_double(0.5), 0);
  EXPECT_EQ(integer::from_double(-0.0), 0);
  EXPECT_EQ(integer::from_double(5e-324), 0);
  EXPECT_EQ(integer::from_double(-1.5), -1);
  EXPECT_EQ(integer::from_double(123456789.9), 123456789);
  EXPECT_EQ(integer::from_double(9007199254740993.0), integer {"9007199254740992"});
  EXPECT_EQ(integer::from_double(std::ldexp(1.0, 100)), integer {1} << 100);
  EXPECT_EQ(integer::from_double(-std::ldexp(3.0, 1000)), -(integer {3} << 1000));
  EXPECT_THROWS((void)integer::from_double(std::numeric_limits<double>::infinity()), std::domain_error);
  EXPECT_THROWS((void)integer::from_double(std::numeric_limits<double>::quiet_NaN()), std::domain_error);

  EXPECT_EQ(integer {}.to_double(), 0.0);
  EXPECT_EQ(integer {-3}.to_double(), -3.0);
  EXPECT_EQ(integer {limb_max}.to_double(), 18446744073709551616.0);
  // 2^64 + 2^11 is a tie between 2^64 and 2^64 + 2^12: to even, 2^64; one more unit past it rounds up.
  EXPECT_EQ(((integer {1} << 64) + (integer {1} << 11)).to_double(), std::ldexp(1.0, 64));
  EXPECT_EQ(((integer {1} << 64) + (integer {1} << 11) + 1).to_double(), std::ldexp(1.0, 64) + std::ldexp(1.0, 12));
  EXPECT_EQ(((integer {3} << 2000) >> 1000).to_double(), std::ldexp(3.0, 1000));
  EXPECT_EQ((-(integer {1} << 1023)).to_double(), -std::ldexp(1.0, 1023));
  EXPECT_EQ((integer {1} << 1024).to_double(), std::numeric_limits<double>::infinity());
  // Just below 2^1024, past the largest double plus half an ulp: rounds to infinity.
  EXPECT_EQ(((integer {1} << 1024) - 1).to_double(), std::numeric_limits<double>::infinity());
  EXPECT_EQ(((integer {1} << 1024) - (integer {1} << 971)).to_double(), std::numeric_limits<double>::max());
  algebraical::splitmix64 g {22};
  for (int k {0}; k < 2000; ++k) {
    const double d {std::ldexp(static_cast<double>(g.next() >> 11U), static_cast<int>(g.below(900)))};
    EXPECT_EQ(integer::from_double(d).to_double(), d);
  }
}

TEST(integer_value_observers)
{
  const integer x {-(integer {"340282366920938463463374607431768211456"})}; // -2^128
  EXPECT_EQ(x.sign(), -1);
  EXPECT(x.is_negative() && !x.is_zero() && x.is_even() && !x.is_odd());
  EXPECT(static_cast<bool>(x));
  EXPECT(!static_cast<bool>(integer {}));
  EXPECT(integer {}.is_even());
  EXPECT(integer {-3}.is_odd());
  EXPECT_EQ(x.bit_length(), 129U);
  EXPECT_EQ(integer {}.bit_length(), 0U);
  EXPECT_EQ(x.popcount(), 1U);
  EXPECT_EQ(integer {-7}.popcount(), 3U);
  EXPECT_EQ(x.trailing_zeros(), 128U);
  EXPECT_EQ(integer {12}.trailing_zeros(), 2U);
  EXPECT_EQ(integer {}.trailing_zeros(), 0U);
  // Bits of the two's complement: 12 = ...01100, -12 = ...10100.
  EXPECT(integer {12}.test_bit(2) && !integer {12}.test_bit(0) && !integer {12}.test_bit(500));
  EXPECT(integer {-12}.test_bit(2) && !integer {-12}.test_bit(3) && integer {-12}.test_bit(4));
  EXPECT(integer {-12}.test_bit(500) && !integer {-12}.test_bit(0));
  // -2^128: zero limbs below the lowest nonzero one, then that limb, then beyond the magnitude.
  EXPECT(!x.test_bit(5) && !x.test_bit(70) && x.test_bit(128) && x.test_bit(129) && x.test_bit(1000));
  const integer y {-((integer {5} << 128) + (integer {1} << 64))};
  EXPECT(!y.test_bit(3) && y.test_bit(64) && y.test_bit(65) && !y.test_bit(128) && y.test_bit(192));
}

TEST(integer_value_addition_cases)
{
  const integer big {integer {1} << 130};
  EXPECT_EQ(integer {} + 5, 5);
  EXPECT_EQ(integer {5} + integer {}, 5);
  EXPECT_EQ(integer {} - 5, -5);
  EXPECT_EQ(integer {5} - 5, 0);
  EXPECT(!(integer {5} - 5).is_negative());
  EXPECT_EQ((integer {limb_max} + 1).to_string(), "18446744073709551616");
  EXPECT_EQ(integer {1} + big, big + 1);
  EXPECT_EQ((integer {1} + big).to_string(), "1361129467683753853853498429727072845825");
  EXPECT_EQ(integer {-1} - big, -(big + 1));
  EXPECT_EQ(big - 1 + 1, big);
  EXPECT_EQ(integer {1} - big, -(big - 1));
  EXPECT_EQ(-big + 1, -(big - 1));
  EXPECT_EQ(integer {7} + -3, 4);
  EXPECT_EQ(integer {3} + -7, -4);
  EXPECT_EQ(+integer {3}, 3);
  EXPECT_EQ(-integer {}, 0);
  EXPECT(!(-integer {}).is_negative());
  EXPECT_EQ(~integer {0}, -1);
  EXPECT_EQ(~integer {-5}, 4);
  integer counter {-1};
  EXPECT_EQ(counter++, -1);
  EXPECT_EQ(counter, 0);
  EXPECT_EQ(++counter, 1);
  EXPECT_EQ(counter--, 1);
  EXPECT_EQ(--counter, -1);
  algebraical::splitmix64 g {23};
  for (int k {0}; k < 500; ++k) {
    const integer a {random_integer(g, 5)};
    const integer b {random_integer(g, 5)};
    EXPECT_EQ(a + b - b, a);
    EXPECT_EQ(a - b, -(b - a));
    EXPECT_EQ(a + b, b + a);
  }
}

TEST(integer_value_multiplication_and_division)
{
  const integer a {std::string_view {three_200}, 16};
  const integer b {std::string_view {seven_150}, 16};
  EXPECT(arithmetic());
  EXPECT_EQ(a * integer {}, 0);
  const integer nothing {};
  EXPECT_EQ(nothing * a, 0);
  EXPECT_EQ((a * b).to_string(16), product_hex);
  EXPECT_EQ((b * a).to_string(16), product_hex);
  EXPECT_EQ(a * a, (a * b) / b * a);
  EXPECT_EQ(integer {-3} *4, -12);
  EXPECT_EQ(integer {-3} *-4, 12);
  integer c {a};
  c *= b;
  c /= a;
  EXPECT_EQ(c, b);
  c %= 1000;
  EXPECT_EQ(c, b % 1000);
  EXPECT_EQ(integer {7} / 2, 3);
  EXPECT_EQ(integer {-7} / 2, -3);
  EXPECT_EQ(integer {-7} % 2, -1);
  EXPECT_EQ(integer {7} % -2, 1);
  EXPECT_EQ(integer {3} / 7, 0);
  EXPECT_EQ(integer {-3} % 7, -3);
  EXPECT_THROWS((void)(a / integer {}), std::domain_error);
  EXPECT_THROWS((void)(a % integer {}), std::domain_error);
  EXPECT_THROWS((void)algebraical::div_rem(a, 0, rounding::floor), std::domain_error);
  algebraical::splitmix64 g {24};
  for (int k {0}; k < 400; ++k) {
    const integer x {random_integer(g, 9)};
    integer       y {random_integer(g, 5)};
    if (y.is_zero()) {
      y = 3;
    }
    const auto [q, r] {algebraical::div_rem(x, y)};
    EXPECT_EQ(q * y + r, x);
    EXPECT(algebraical::abs(r) < algebraical::abs(y));
    EXPECT(r.is_zero() || r.is_negative() == x.is_negative());
  }
}

TEST(integer_value_division_roundings)
{
  // (dividend, divisor) → (floor, ceiling, euclidean) quotients, every sign combination, inexact and exact.
  struct row
  {
    int a, b, floor_q, ceiling_q, euclid_q;
  };
  const row rows[] {
    {.a = 7, .b = 2, .floor_q = 3, .ceiling_q = 4, .euclid_q = 3},
    {.a = -7, .b = 2, .floor_q = -4, .ceiling_q = -3, .euclid_q = -4},
    {.a = 7, .b = -2, .floor_q = -4, .ceiling_q = -3, .euclid_q = -3},
    {.a = -7, .b = -2, .floor_q = 3, .ceiling_q = 4, .euclid_q = 4},
    {.a = 6, .b = 2, .floor_q = 3, .ceiling_q = 3, .euclid_q = 3},
    {.a = -6, .b = 2, .floor_q = -3, .ceiling_q = -3, .euclid_q = -3},
    {.a = 6, .b = -3, .floor_q = -2, .ceiling_q = -2, .euclid_q = -2},
    {.a = -6, .b = -3, .floor_q = 2, .ceiling_q = 2, .euclid_q = 2},
    {.a = 1, .b = 5, .floor_q = 0, .ceiling_q = 1, .euclid_q = 0},
    {.a = -1, .b = 5, .floor_q = -1, .ceiling_q = 0, .euclid_q = -1},
    {.a = 1, .b = -5, .floor_q = -1, .ceiling_q = 0, .euclid_q = 0},
    {.a = -1, .b = -5, .floor_q = 0, .ceiling_q = 1, .euclid_q = 1}};
  for (const row& r : rows) {
    const integer a {r.a};
    const integer b {r.b};
    const auto    f {algebraical::div_rem(a, b, rounding::floor)};
    const auto    c {algebraical::div_rem(a, b, rounding::ceiling)};
    const auto    e {algebraical::div_rem(a, b, rounding::euclidean)};
    EXPECT_EQ(f.quotient, r.floor_q);
    EXPECT_EQ(c.quotient, r.ceiling_q);
    EXPECT_EQ(e.quotient, r.euclid_q);
    EXPECT_EQ(f.quotient * b + f.remainder, a);
    EXPECT_EQ(c.quotient * b + c.remainder, a);
    EXPECT_EQ(e.quotient * b + e.remainder, a);
    EXPECT(!e.remainder.is_negative());
  }
}

TEST(integer_value_shifts)
{
  const integer x {"123456789012345678901234567890"};
  EXPECT_EQ(x << 0, x);
  EXPECT_EQ(x >> 0, x);
  EXPECT_EQ(integer {} << 100, 0);
  EXPECT_EQ(integer {} >> 100, 0);
  EXPECT_EQ((x << 128) >> 128, x);
  EXPECT_EQ((x << 130) >> 130, x);
  EXPECT_EQ((x << 128).to_string(), "42010168377579896403540037777973633588054759263239693878186307747840");
  EXPECT_EQ(x >> 64, integer {"6692605942"});
  EXPECT_EQ(x >> 70, integer {"104571967"});
  EXPECT_EQ(x >> 1000, 0);
  // Toward negative infinity: inexact and exact negatives, a shift past the magnitude.
  EXPECT_EQ(integer {-5} >> 1, -3);
  EXPECT_EQ(integer {-4} >> 1, -2);
  EXPECT_EQ(integer {-1} >> 100, -1);
  // Shifted to zero inside the magnitude's top limb: the rounding brings back -1.
  EXPECT_EQ(-((integer {1} << 100) - 1) >> 100, -1);
  EXPECT_EQ(-((integer {1} << 64) + 5) >> 70, -1);
  EXPECT_EQ(-(integer {1} << 100) >> 101, -1);
  EXPECT_EQ(-(integer {1} << 128) >> 64, -(integer {1} << 64));
  EXPECT_EQ((-(integer {1} << 128) - 1) >> 64, -(integer {1} << 64) - 1);
  EXPECT_EQ(-(integer {3} << 64) >> 65, -2);
  integer y {x};
  y <<= 3;
  y >>= 3;
  EXPECT_EQ(y, x);
}

TEST(integer_value_bitwise)
{
  const integer x {-(integer {1} << 130) + 12345};
  const integer y {(integer {1} << 70) - 3};
  EXPECT_EQ(x & y, 12345);
  EXPECT_EQ((x | y).to_string(), "-1361129467683753852672906809009661542403");
  EXPECT_EQ((x ^ y).to_string(), "-1361129467683753852672906809009661554748");
  EXPECT_EQ((-x & -y).to_string(), "1361129467683753852672906809009661542403");
  EXPECT_EQ(-x | -y, -12345);
  EXPECT_EQ((-x ^ -y).to_string(), "-1361129467683753852672906809009661554748");
  EXPECT_EQ((x & -y).to_string(), "-1361129467683753853853498429727072845823");
  EXPECT_EQ((x | -y).to_string(), "-1180591620717411291077");
  EXPECT_EQ((x ^ -y).to_string(), "1361129467683753852672906809009661554746");
  integer z {12};
  z &= 10;
  EXPECT_EQ(z, 8);
  z |= 3;
  EXPECT_EQ(z, 11);
  z ^= 1;
  EXPECT_EQ(z, 10);
  EXPECT_EQ(integer {-1} & integer {}, 0);
  algebraical::splitmix64 g {25};
  for (int k {0}; k < 300; ++k) {
    const integer a {random_integer(g, 4)};
    const integer b {random_integer(g, 4)};
    EXPECT_EQ((a & b) + (a | b), a + b);
    EXPECT_EQ(a ^ b, (a | b) - (a & b));
    EXPECT_EQ(~(a & b), ~a | ~b);
  }
}

TEST(integer_value_comparison)
{
  const integer big {integer {1} << 100};
  EXPECT(integer {-1} < integer {1});
  EXPECT(integer {1} > integer {-1});
  EXPECT(-big < integer {-1});
  EXPECT(integer {-1} > -big);
  EXPECT(big > 1);
  EXPECT(integer {3} <= 3);
  EXPECT((integer {2} <=> integer {2}) == std::strong_ordering::equal);
  EXPECT(integer {5} != integer {-5});
  EXPECT(integer {} == 0);
}

TEST(integer_value_freeze)
{
  EXPECT_EQ(frozen_30.value(), algebraical::factorial(30));
  EXPECT_EQ(frozen_negative.value(), -(integer {1} << 200));
  EXPECT_EQ(frozen_zero.value(), 0);
}
