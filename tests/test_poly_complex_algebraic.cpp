// Complex algebraic numbers: the roots of polynomials as such numbers, named by index; equality; the four operations,
// the conjugate, integer powers; the real and imaginary parts and the conversions; the embedding of real algebraic
// numbers, two roots closer than 64 bits among them; moves and the errors; the narrowing by Newton's iteration.
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <algebraical/core/error.hpp>
#include <algebraical/poly/poly.hpp>
#include <algebraical/real/real.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::complex_algebraic;
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::real_algebraic;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;

  // The root of a polynomial whose real part is largest, then whose imaginary part is (the last by index).
  complex_algebraic last_root(const ipoly& p)
  {
    return complex_algebraic::roots(p).back();
  }
} // namespace

TEST(poly_complex_algebraic_roots)
{
  // x³ − 2: two non-real roots, then the real one, ∛2; their sum is 0 and their product 2.
  const std::vector<complex_algebraic> cube {complex_algebraic::roots(ipoly {-2, 0, 0, 1})};
  EXPECT(cube.size() == 3 && !cube[0].is_real() && !cube[1].is_real() && cube[2].is_real());
  EXPECT(cube[0] + cube[1] + cube[2] == complex_algebraic {} && cube[0] * cube[1] * cube[2] == complex_algebraic {2});
  EXPECT(cube[2].minimal_polynomial() == (ipoly {-2, 0, 0, 1}) && cube[2].degree() == 3 && cube[2].index() == 2);
  // Over the rationals, factor by factor: (x − 1/2)(x² + 1).
  const std::vector<complex_algebraic> mixed {complex_algebraic::roots(qpoly {rational(-1, 2), 1} *qpoly {1, 0, 1})};
  EXPECT(mixed.size() == 3 && mixed[0] == complex_algebraic {rational(1, 2)} && mixed[0].is_rational());
  EXPECT(mixed[1] == conj(mixed[2]) && mixed[2] == complex_algebraic::i());
  // Transport by the minimal polynomial and the index; its content and sign are divided out.
  EXPECT(complex_algebraic::from_index(ipoly {2, 0, 0, -1}, 1) == cube[1]);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::from_index(ipoly {3}, 0)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::from_index(ipoly {1, 0, 1}, 2)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::roots(ipoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::roots(qpoly {})), std::domain_error);
}

TEST(poly_complex_algebraic_arithmetic)
{
  const complex_algebraic i   {complex_algebraic::i()};
  const complex_algebraic one {1};
  // i² = −1, 1 / i = −i = ī, (1 + i)⁸ = 16, (1 + i)³ = −2 + 2i, i⁻³ = i.
  EXPECT(i * i == complex_algebraic {-1} && i.reciprocal() == -i && conj(i) == -i && i.index() == 1);
  // The same index, another polynomial: −i (index 0) is not 2 (index 0 of x − 2); a real number is its conjugate.
  EXPECT(conj(i) != complex_algebraic {2} && conj(complex_algebraic {3}) == complex_algebraic {3});
  EXPECT(pow(one + i, 8) == complex_algebraic {16} && pow(one + i, 3) == complex_algebraic {-2} + (complex_algebraic {2} *i));
  EXPECT(pow(i, -3) == i && pow(i, 0) == one && pow(i, 1) == i);
  // The cube roots of unity: ω + ω̄ = −1, ω·ω̄ = 1, ω³ = 1, ω² = ω̄.
  const std::vector<complex_algebraic> omega {complex_algebraic::roots(ipoly {1, 1, 1})};
  EXPECT(omega[0] + omega[1] == complex_algebraic {-1} && omega[0] * omega[1] == one);
  EXPECT(pow(omega[0], 3) == one && pow(omega[0], 2) == omega[1] && omega[0] / omega[1] == omega[1]);
  // Rationals: exact, and zero absorbs.
  EXPECT(complex_algebraic {rational(1, 3)} + complex_algebraic {rational(2, 3)} == one);
  EXPECT(pow(complex_algebraic {rational(-2, 3)}, 3) == complex_algebraic {rational(-8, 27)});
  EXPECT(complex_algebraic {} *i == complex_algebraic {} && i * complex_algebraic {} == complex_algebraic {});
  EXPECT(complex_algebraic {integer {3}} *complex_algebraic {rational(1, 3)} == one);
  EXPECT(i - i == complex_algebraic {} && (i + one) - one == i);
  // √2 + i, of degree 4, and its opposite.
  const complex_algebraic root2 {real_algebraic::roots(ipoly {-2, 0, 1}).back()};
  const complex_algebraic sum   {root2 + i};
  EXPECT(sum.minimal_polynomial() == (ipoly {9, 0, -2, 0, 1}) && -(-sum) == sum && sum - root2 == i);
  EXPECT_THROWS(static_cast<void>(i / complex_algebraic {}), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(pow(complex_algebraic {}, -1)), algebraical::division_by_zero);
}

TEST(poly_complex_algebraic_parts)
{
  const complex_algebraic i {complex_algebraic::i()};
  const complex_algebraic z {complex_algebraic {rational(1, 2)} - (complex_algebraic {3} *i)};
  // Parts and text: 1/2 − 3i, i, a real one, and an irrational part (∛2's complex roots).
  EXPECT(z.real() == real_algebraic {rational(1, 2)} && z.imaginary() == real_algebraic {-3});
  EXPECT(z.to_string() == "1/2 - 3i" && i.to_string() == "0 + 1i" && complex_algebraic {7}.to_string() == "7");
  const complex_algebraic cube {complex_algebraic::roots(ipoly {-2, 0, 0, 1}).front()};
  const real_algebraic    re   {cube.real()};
  EXPECT(re.minimal_polynomial() == (ipoly {1, 0, 0, 4}) && cube.imaginary() * cube.imaginary() == real_algebraic {3} *re * re);
  EXPECT(cube.to_string(6) == "-6.29961e-1 - 1.09112e0i");
  EXPECT(last_root(ipoly {-2, 0, 0, 1}).real() == last_root(ipoly {-2, 0, 0, 1}).to_real());
  EXPECT(last_root(ipoly {-2, 0, 0, 1}).imaginary() == real_algebraic {});
  // Conversions.
  EXPECT(z.to_ball(200).real().contains(algebraical::real::bigfloat::from_parts(integer {1}, -1)));
  EXPECT(complex_algebraic {rational(5, 4)}.to_rational() == rational(5, 4));
  EXPECT_THROWS(static_cast<void>(i.to_rational()), std::domain_error);
  EXPECT_THROWS(static_cast<void>(i.to_real()), std::domain_error);
  EXPECT_THROWS(static_cast<void>(i.to_ball(0)), std::invalid_argument);
}

TEST(poly_complex_algebraic_text)
{
  // Text and doubles from balls, a rational part recognised exactly (A-14): mixed parts, a zero part, a real number.
  const complex_algebraic i     {complex_algebraic::i()};
  const real_algebraic    root2 {real_algebraic::roots(ipoly {-2, 0, 1}).back()};
  const complex_algebraic z     {complex_algebraic {root2} + i};
  EXPECT(z.to_string() == root2.to_string() + " + 1i" && z.to_string(3) == "1.41e0 + 1i");
  EXPECT((complex_algebraic {1} - (complex_algebraic {root2} *i)).to_string(5) == "1 - 1.4142e0i");
  EXPECT((complex_algebraic {root2} *i).to_string(5) == "0 + 1.4142e0i");
  EXPECT(complex_algebraic {real_algebraic::roots(ipoly {-2, 0, 0, 1}).back()}.to_string(6) == "1.25992e0");
  EXPECT(z.to_doubles() == (std::pair {1.4142135623730951, 1.0}));
  EXPECT((complex_algebraic {rational(1, 2)} - (complex_algebraic {3} *i)).to_doubles() == (std::pair {0.5, -3.0}));
  EXPECT(complex_algebraic {root2}.to_doubles() == (std::pair {1.4142135623730951, 0.0}));
  // √(2⁸⁰ + 1) + i: the real part 2⁻⁴¹ above 2⁴⁰, which its first ball takes for that integer, then the check rules
  // out.
  const integer        n    {integer {1} << 40U};
  const real_algebraic near {real_algebraic::roots(ipoly {-((n * n) + integer {1}), 0, 1}).back()};
  EXPECT((complex_algebraic {near} + i).to_string(20) == near.to_string(20) + " + 1i");
  // √(9/4 + 2⁻¹⁰⁰) and 1 + 2⁻⁵³ + 2⁻¹⁰⁰√2, a hair above a decimal tie and a tie of doubles: the balls refined.
  const integer        big       {integer {1} << 100U};
  const real_algebraic tie       {real_algebraic::roots(ipoly {-((integer {9} *big) + integer {4}), 0, integer {4} *big}).back()};
  EXPECT((complex_algebraic {tie} + i).to_string(1) == "2e0 + 1i");
  const real_algebraic hair      {root2 * real_algebraic {rational {integer {1}, big}}};
  const rational       above_one {(integer {1} << 53U) + integer {1}, integer {1} << 53U};
  EXPECT((complex_algebraic {hair + real_algebraic {above_one}} + i).to_doubles().first == 0x1.0000000000001p+0);
  EXPECT_THROWS(static_cast<void>(i.to_string(0)), std::invalid_argument);
}

TEST(poly_complex_algebraic_close_roots)
{
  // Mignotte's x⁵ − 2(2⁴⁰ x − 1)²: two real roots about 2⁻¹³⁹ apart near 2⁻⁴⁰, which 64 bits do not part. The real
  // number finds its own among the complex roots, and back.
  const integer           a     {integer {1} << 40U};
  const ipoly             f     {ipoly {-2, integer {4} *a, integer {-2} *a * a, 0, 0, 1}};
  const auto              reals {real_algebraic::roots(f)};
  EXPECT(reals.size() == 3);
  for (const real_algebraic& x : reals) {
    const complex_algebraic z {x};
    EXPECT(z.is_real() && z.to_real() == x && z.minimal_polynomial() == f);
  }
  EXPECT(complex_algebraic {reals[0]} != complex_algebraic {reals[1]});
  // Taken from the complex roots at 64 bits, each real one finds its real algebraic number; and a sum with one of
  // the two close roots has close candidates too (α₀ + i and α₁ + i), which the selection parts by refining.
  for (const complex_algebraic& z : complex_algebraic::roots(f)) {
    if (z.is_real()) {
      EXPECT(complex_algebraic {z.to_real()} == z);
    }
  }
  const complex_algebraic shifted {complex_algebraic {reals[0]} + complex_algebraic::i()};
  EXPECT(shifted.real() == reals[0] && shifted.imaginary() == real_algebraic {1});
}

TEST(poly_complex_algebraic_newton)
{
  namespace d = algebraical::detail;
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::complex_ball;
  // A root not real written to thousands of digits by Newton's iteration (A-43: the roots isolated again at each
  // doubling of the bits cost the square of the digits), the same digits as its conjugate's, of the other sign.
  const complex_algebraic z    {last_root(ipoly {3, 1, 0, 1})};
  const std::string       up   {z.to_string(2000)};
  std::string             down {conj(z).to_string(2000)};
  EXPECT(up.size() > 4000 && up.find(" + ") != std::string::npos);
  down.replace(down.find(" - "), 3, " + ");
  EXPECT(up == down);
  // A real number keeps its isolation, the imaginary part of its ball exactly 0: the cube root of 2 to 2000 bits.
  EXPECT(last_root(ipoly {-2, 0, 0, 1}).to_ball(2000).is_real());
  // The steps: i and 2 + i from balls of 10 bits, exactly; nothing when f' holds 0 at the start (x² + 1 at 0), when the disk
  // is not inside the ball given, or when no step is left to narrow it (a start far from the root).
  const ipoly                       f     {1, 0, 1};
  const bigfloat                    near  {bigfloat::from_parts(integer {1}, -10, 32)};
  const complex_ball                at_i  {ball {bigfloat {}, near}, ball {bigfloat {integer {1}}, near}};
  const std::optional<complex_ball> i     {d::newton_ball(f, at_i, 10, 200)};
  EXPECT(i.has_value() && i->contains(bigfloat {}, bigfloat {integer {1}}));
  const complex_ball                at_2i {ball {bigfloat {integer {2}}, near}, ball {bigfloat {integer {1}}, near}};
  const std::optional<complex_ball> two_i {d::newton_ball(ipoly {5, -4, 1}, at_2i, 10, 200)}; // 2 + i, the real part larger
  EXPECT(two_i.has_value() && two_i->contains(bigfloat {integer {2}}, bigfloat {integer {1}}));
  EXPECT(!d::newton_ball(f, complex_ball {ball {bigfloat {}, near}, ball {bigfloat {}, near}}, 10, 200).has_value());
  const bigfloat     off   {bigfloat::from_parts(integer {1025}, -10, 32)};                   // 1 + 2^-10, its ball missing 1
  const bigfloat     small {bigfloat::from_parts(integer {1}, -12, 32)};
  EXPECT(!d::newton_ball(f, complex_ball {ball {bigfloat {}, small}, ball {off, small}}, 10, 200).has_value());
  const complex_ball far   {ball {bigfloat {}, bigfloat {integer {10}}}, ball {bigfloat {integer {3}}, bigfloat {integer {10}}}};
  EXPECT(!d::newton_ball(f, far, 1000, 100).has_value());
}

TEST(poly_complex_algebraic_moved)
{
  complex_algebraic       z {complex_algebraic::i()};
  const complex_algebraic w {std::move(z)};
  EXPECT(w == complex_algebraic::i());
  // NOLINTNEXTLINE(bugprone-use-after-move, clang-analyzer-cplusplus.Move): the moved-from state is zero
  EXPECT(z.minimal_polynomial() == (ipoly {0, 1}) && z.degree() == 1 && z == complex_algebraic {});
  complex_algebraic u {2};
  u = std::move(z);    // NOLINT(bugprone-use-after-move)
  EXPECT(u == complex_algebraic {});
  complex_algebraic& self {u};
  u = std::move(self); // NOLINT(clang-diagnostic-self-move)
  EXPECT(u == complex_algebraic {});
  complex_algebraic copy {w};
  copy = w;
  EXPECT(copy == w);
  // Every public operation on a moved-from number, as on zero (to_rational once divided 0 by 0).
  complex_algebraic       zero  {complex_algebraic::i()};
  const complex_algebraic taken {std::move(zero)};
  // NOLINTBEGIN(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  EXPECT(zero.is_rational() && zero.is_real() && zero.to_rational() == rational {} && zero.index() == 0);
  EXPECT(zero.to_real() == real_algebraic {} && zero.real() == real_algebraic {} && zero.imaginary() == real_algebraic {});
  EXPECT(zero.to_string() == "0" && zero.to_ball(64).contains(algebraical::real::bigfloat {}, algebraical::real::bigfloat {}));
  EXPECT(-zero == complex_algebraic {} && conj(zero) == complex_algebraic {} && zero + taken == taken);
  EXPECT(taken - zero == taken && (zero * taken) == complex_algebraic {} && zero / taken == complex_algebraic {});
  EXPECT(pow(zero, 3) == complex_algebraic {} && pow(zero, 0) == complex_algebraic {1});
  EXPECT_THROWS(static_cast<void>(zero.reciprocal()), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(taken / zero), algebraical::division_by_zero);
  // NOLINTEND(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
}
