// The complex roots of integer and rational polynomials: real roots with an imaginary part of exactly 0, conjugate
// pairs, multiplicities, close roots, a precision the first working precision does not reach, and the errors.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::complex_root;
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::real::bigfloat;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;

  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  // Whether the balls are pairwise disjoint and each non-real one has its conjugate among them.
  bool consistent(const std::vector<complex_root>& roots)
  {
    for (std::size_t i {0}; i < roots.size(); ++i) {
      bool paired {roots[i].value.is_real()};
      for (std::size_t j {0}; j < roots.size(); ++j) {
        if (i != j) {
          if (overlaps(roots[i].value, roots[j].value)) {
            return false;
          }
          paired = paired || overlaps(conj(roots[i].value), roots[j].value);
        }
      }
      if (!paired) {
        return false;
      }
    }
    return true;
  }

  // The sum of the multiplicities.
  std::uint64_t counted(const std::vector<complex_root>& roots)
  {
    std::uint64_t total {0};
    for (const complex_root& r : roots) {
      total += r.multiplicity;
    }
    return total;
  }

  bool holds(const complex_root& r,
             const rational&     re,
             const rational&     im)
  {
    return r.value.contains(bigfloat {re, 400}, bigfloat {im, 400}) ||
           (r.value.real().contains(bigfloat {re, 400}) && r.value.imaginary().contains(bigfloat {im, 400}));
  }
} // namespace

TEST(poly_complex_roots_values)
{
  const std::size_t p {opaque(53)};
  // x² + 1: ±i, in that order.
  const auto i        {complex_roots(ipoly {1, 0, 1}, p)};
  EXPECT(i.size() == 2 && holds(i[0], rational {0}, rational {-1}) && holds(i[1], rational {0}, rational {1}));
  EXPECT(i[1].value.imaginary().radius() <= bigfloat::from_parts(integer {1}, -50));
  // x³ − 2: the real cube root (imaginary part exactly 0) and a conjugate pair.
  const auto cube {complex_roots(ipoly {-2, 0, 0, 1}, p)};
  EXPECT(cube.size() == 3 && consistent(cube) && cube[2].value.is_real() && !cube[0].value.is_real());
  // x(x² + 1)²: 0 once, ±i twice; x^5 − x − 1 at 200 bits.
  const auto repeated {complex_roots(ipoly {0, 1, 0, 2, 0, 1}, p)};
  EXPECT(repeated.size() == 3 && counted(repeated) == 5 && repeated[1].value.is_real() && repeated[0].multiplicity == 2);
  const auto quintic  {complex_roots(ipoly {-1, -1, 0, 0, 0, 1}, opaque(200))};
  EXPECT(quintic.size() == 5 && consistent(quintic) &&
         quintic[0].value.real().radius() <= bigfloat::from_parts(integer {1}, -190));
  // The fifth roots of unity but 1, and the rational x² + 1/4: ±i/2.
  const auto fifths {complex_roots(ipoly {1, 1, 1, 1, 1}, p)};
  EXPECT(fifths.size() == 4 && consistent(fifths));
  const auto halves {complex_roots(qpoly {rational(1, 4), rational {0}, rational {1}}, p)};
  EXPECT(halves.size() == 2 && holds(halves[1], rational {0}, rational(1, 2)));
  // x³ + x: a part with the root 0 and non-real roots.
  const auto odd {complex_roots(ipoly {0, 1, 0, 1}, p)};
  EXPECT(odd.size() == 3 && odd[1].value.is_real() && holds(odd[2], rational {0}, rational {1}));
  // Constants have none; zero and a precision of 0 are refused.
  EXPECT(complex_roots(ipoly {5}, p).empty());
  EXPECT_THROWS(static_cast<void>(complex_roots(ipoly {}, p)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(complex_roots(qpoly {}, p)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(complex_roots(ipoly {1, 0, 1}, 0)), std::invalid_argument);
}

TEST(poly_complex_roots_hard)
{
  const std::size_t p {opaque(53)};
  // (x² + 1)² + 10^−40: two pairs 10^−20 apart, which the first working precision does not part.
  ipoly close         {ipoly {1, 0, 1} *ipoly {1, 0, 1}};
  close = close * ipoly {pow(integer {10}, 40)} + ipoly {1};
  const auto pairs    {complex_roots(close, p)};
  EXPECT(pairs.size() == 4 && consistent(pairs));
  // x² − 2x + 1 + 10^−40 (scaled): a pair 10^−20 from the real axis.
  const ipoly near_axis {ipoly {pow(integer {10}, 40) + integer {1}, -2 * pow(integer {10}, 40), pow(integer {10}, 40)}};
  const auto  flat      {complex_roots(near_axis, p)};
  EXPECT(flat.size() == 2 && !flat[0].value.is_real() && consistent(flat));
  // Mignotte's x^20 − 2(1000x − 1)²: two real roots 10^−30 apart among complex ones; and a polynomial of 64 roots of
  // unity at 300 bits.
  std::vector<integer> m(21, integer {});
  m.back() = integer {1};
  const ipoly mig                    {ipoly {m} - ipoly {2} *ipoly {-1, 1000} *ipoly {-1, 1000}};
  const auto  mroots                 {complex_roots(mig, p)};
  EXPECT(mroots.size() == 20 && consistent(mroots));
  std::vector<integer> u(65, integer {});
  u.front() = integer {-1};
  u.back()  = integer {1};
  const auto unity {complex_roots(ipoly {u}, opaque(300))};
  // (x² + 2^400)(2^400 x² + 1): roots 2^±200 i, far from the starting circle, which Aberth's iteration reaches
  // in more sweeps than one round allows.
  const integer big     {integer {1} << 400U};
  const auto    distant {complex_roots(ipoly {big, 0, 1} *ipoly {integer {1}, 0, big}, p)};
  EXPECT(distant.size() == 4 && consistent(distant) && distant[3].value.imaginary().contains(bigfloat::from_parts(integer {1}, 200)));
  EXPECT(unity.size() == 64 && consistent(unity) && holds(unity[0], rational {-1}, rational {0}));
}

TEST(poly_complex_roots_regressions)
{
  const std::size_t p      {opaque(53)};
  // 0 among the roots, with non-real ones: Aberth's iteration never settles on 0 (each move exceeds the point).
  const auto        zero_a {complex_roots(ipoly {0, -1, 0, 3, 3}, p)};
  EXPECT(zero_a.size() == 4 && counted(zero_a) == 4 && consistent(zero_a));
  const auto zero_b        {complex_roots(ipoly {0, 1, 0, -1, 1}, opaque(24))};
  EXPECT(zero_b.size() == 4 && counted(zero_b) == 4 && consistent(zero_b));
  // (x − 1)(x² + 10^80): on the regular starting circle, 1 − N·S vanishes exactly for a point.
  const integer e80     {pow(integer {10}, 80)};
  const auto    stalled {complex_roots(ipoly {-e80, e80, integer {-1}, integer {1}}, p)};
  EXPECT(stalled.size() == 3 && consistent(stalled) && holds(stalled[2], rational {1}, rational {0}));
  // 10^40((x − 1)² + 1)² + 1: four roots in two close pairs, whose balls rounded to 53 bits met; and q²(10^40 q + 1),
  // q = (x − 1)² + 1, whose two square-free parts have roots as close.
  const integer e40      {pow(integer {10}, 40)};
  const ipoly   q        {integer {2}, integer {-2}, integer {1}};
  const auto    one_part {complex_roots(ipoly {e40} *q * q + ipoly {1}, p)};
  EXPECT(one_part.size() == 4 && consistent(one_part));
  const auto two_parts   {complex_roots(q * q * (ipoly {e40} *q + ipoly {1}), p)};
  EXPECT(two_parts.size() == 4 && counted(two_parts) == 6 && consistent(two_parts));
  // Two conjugate pairs 10^−65 apart, two real roots: at a low precision the points of a pair fall on the real axis.
  const integer k    {pow(integer {10}, 130)};
  const auto    flat {complex_roots(ipoly {16 * k - integer {2}, integer {1}, integer {2} - 40 * k, 16 * k, 25 * k, -20 * k, 4 * k},
                                    opaque(8))};
  EXPECT(flat.size() == 6 && consistent(flat));
}
