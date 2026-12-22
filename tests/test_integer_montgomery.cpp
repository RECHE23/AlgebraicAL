// Arithmetic modulo n: Montgomery's against integer arithmetic for moduli of one to eight limbs, the halving and the
// zero test; the division ring's; pow_mod in Montgomery's form and by division, every window width, against the plain
// square-and-multiply; the strong Lucas test on both arithmetics; and the same during compilation.
#include <cstddef>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <algebraical/integer/montgomery.hpp>
#include <algebraical/ntheory/primes.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  namespace detail = algebraical::detail;

  integer random_integer(algebraical::splitmix64& g,
                         std::size_t              limbs)
  {
    std::vector<limb> magnitude(limbs);
    for (limb& x : magnitude) {
      x = g.below(6) == 0 ? ~limb {0} : g.next();
    }
    return integer::from_limbs(magnitude);
  }

  integer euclidean(const integer& x,
                    const integer& n)
  {
    return algebraical::div_rem(x, n, algebraical::rounding::euclidean).remainder;
  }

  // base^exponent mod n by plain square-and-multiply.
  integer plain_power(const integer& base,
                      const integer& exponent,
                      const integer& n)
  {
    integer result {integer {1} % n};
    for (std::size_t k {exponent.bit_length()}; k > 0; --k) {
      result = (result * result) % n;
      if (exponent.test_bit(k - 1)) {
        result = (result * base) % n;
      }
    }
    return result;
  }

  constexpr bool compile_time_modular()
  {
    // 2^127 − 1 is prime: Fermat's little theorem in Montgomery's form, and by division modulo an even number.
    const integer mersenne {(integer {1} << 127) - 1};
    return algebraical::pow_mod(integer {3}, mersenne - 1, mersenne) == 1 &&
           algebraical::pow_mod(integer {3}, integer {100}, integer {1} << 70) ==
           algebraical::pow(integer {3}, 100) % (integer {1} << 70);
  }

  static_assert(compile_time_modular());
} // namespace

TEST(integer_montgomery_ring)
{
  algebraical::splitmix64 g {20261222};
  for (int round {0}; round < 400; ++round) {
    const integer n {random_integer(g, 1 + static_cast<std::size_t>(g.below(8))) | 1};
    if (n < 3) {
      continue;
    }
    detail::montgomery_ring ring {n};
    EXPECT(ring.modulus() == n);
    const integer     a          {random_integer(g, 9) % n};
    const integer     b          {random_integer(g, 9) % n};
    std::vector<limb> x          {ring.from(a)};
    std::vector<limb> y          {ring.from(b)};
    std::vector<limb> out(ring.size(), 0);
    ring.mul(out, x, y);
    EXPECT_EQ(ring.value(out), (a * b) % n);
    ring.sqr(out, x);
    EXPECT_EQ(ring.value(out), (a * a) % n);
    ring.add(out, x, y);
    EXPECT_EQ(ring.value(out), (a + b) % n);
    ring.sub(out, x, y);
    EXPECT_EQ(ring.value(out), euclidean(a - b, n));
    // Halving: x / 2 · 2 = x, for x odd and even.
    out = x;
    ring.half(out);
    ring.add(out, out, out);
    EXPECT(out == x);
    EXPECT(!detail::montgomery_ring::is_zero(x) || a.is_zero());
    ring.sub(out, x, x);
    EXPECT(detail::montgomery_ring::is_zero(out));
    // n − 1 squared: the largest product, every carry through.
    std::vector<limb> top {ring.from(n - 1)};
    ring.mul(top, top, top);
    EXPECT_EQ(ring.value(top), integer {1});
  }
}

TEST(integer_division_ring)
{
  const detail::division_ring ring {.modulus = integer {1001}};
  integer                     r;
  ring.add(r, integer {600}, integer {500});
  EXPECT_EQ(r, integer {99});
  ring.add(r, integer {100}, integer {500});
  EXPECT_EQ(r, integer {600});
  ring.sub(r, integer {100}, integer {500});
  EXPECT_EQ(r, integer {601});
  ring.sub(r, integer {500}, integer {100});
  EXPECT_EQ(r, integer {400});
  r = integer {7};
  ring.half(r);
  EXPECT_EQ(r, integer {504});
  ring.half(r);
  EXPECT_EQ(r, integer {252});
  ring.sqr(r, integer {1000});
  EXPECT_EQ(r, integer {1});
  EXPECT(detail::division_ring::is_zero(integer {}) && !detail::division_ring::is_zero(r));
}

TEST(integer_montgomery_powers)
{
  algebraical::splitmix64 g {23};
  // Odd moduli on either side of montgomery_limbs, even ones; exponents across every window width.
  for (const std::size_t limbs : {std::size_t {1}, std::size_t {3}, detail::montgomery_limbs, detail::montgomery_limbs + 1}) {
    for (const std::size_t bits : {std::size_t {0}, std::size_t {1}, std::size_t {23}, std::size_t {24}, std::size_t {100},
                                   std::size_t {300}, std::size_t {700}}) {
      const integer odd      {random_integer(g, limbs) | 1};
      const integer even     {odd + 1};
      const integer base     {random_integer(g, limbs + 1)};
      const integer exponent {bits == 0 ? integer {} : (random_integer(g, (bits + 63) / 64) >> ((64 - (bits % 64)) % 64)) | (integer {1} << (bits - 1))};
      EXPECT_EQ(algebraical::pow_mod(base, exponent, odd), plain_power(euclidean(base, odd), exponent, odd));
      EXPECT_EQ(algebraical::pow_mod(base, exponent, even), plain_power(euclidean(base, even), exponent, even));
    }
  }
}

TEST(integer_montgomery_lucas)
{
  // The strong Lucas test in Montgomery's form and by division agree: primes pass, composites (the product of two
  // primes, a strong Lucas pseudoprime: 5459 = 53 · 103) as they should.
  namespace ntheory = algebraical::ntheory;
  const integer p {ntheory::next_prime(integer {1} << 200)};
  const integer q {ntheory::next_prime(integer {1} << 150)};
  for (const std::size_t limit : {std::size_t {0}, detail::montgomery_limbs}) {
    EXPECT(ntheory::detail::strong_lucas_probable_prime(p, limit));
    EXPECT(!ntheory::detail::strong_lucas_probable_prime(p * q, limit));
    EXPECT(ntheory::detail::strong_lucas_probable_prime(integer {5459}, limit));
  }
}

TEST(integer_montgomery_compile_time)
{
  EXPECT(compile_time_modular());
}
