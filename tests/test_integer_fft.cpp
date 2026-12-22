// Schönhage–Strassen: products against Toom-3's and the schoolbook's, with the parameters forced low so that small
// operands recurse and take every transform length; products modulo 2^(64n) + 1 of arbitrary residues (whose
// convolution wraps, so coefficients go negative) against integer arithmetic, including the residue 2^(64n) = −1;
// the public product past the threshold; and the same during compilation.
#include <cstddef>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  namespace natural = algebraical::natural;
  namespace detail  = algebraical::natural::detail;

  std::vector<limb> random_limbs(algebraical::splitmix64& g,
                                 std::size_t              size)
  {
    std::vector<limb> out(size);
    const std::size_t kind {static_cast<std::size_t>(g.below(4))};
    for (limb& x : out) {
      // All ones maximise every coefficient; zeros and random limbs mix in.
      if (kind == 0) {
        x = ~limb {0};
      }
      else {
        x = g.below(6) == 0 ? limb {0} : g.next();
      }
    }
    return out;
  }

  constexpr detail::fft_config forced[] {
    {.inner_threshold = 4, .max_log = 2},
    {.inner_threshold = 16, .max_log = 3},
    {.inner_threshold = 20, .max_log = 0},
    {.inner_threshold = 1000000, .max_log = 4},
  };

  // 2^(64n) + 1, the shift hidden from GCC, whose -Warray-bounds otherwise follows the inlined shift of a constant
  // into storage it believes too small (a known false positive, as in the other integer tests).
  integer fermat_modulus(std::size_t n)
  {
    volatile std::size_t bits {64 * n};
    return (integer {1} << bits) + 1;
  }

  // A residue modulo 2^(64n) + 1 as n + 1 limbs.
  std::vector<limb> residue(const integer& x,
                            std::size_t    n)
  {
    std::vector<limb> out(n + 1, 0);
    const auto        limbs {x.limbs()};
    for (std::size_t i {0}; i < limbs.size(); ++i) {
      out[i] = limbs[i];
    }
    return out;
  }

  bool fermat_product_holds(const integer&            x,
                            const integer&            y,
                            std::size_t               n,
                            const detail::fft_config& config,
                            bool                      transform)
  {
    const integer           modulus {fermat_modulus(n)};
    const std::vector<limb> rx      {residue(x, n)};
    const std::vector<limb> ry      {residue(y, n)};
    std::vector<limb>       out(n + 1, 0);
    if (transform) {
      detail::mul_fermat(out, rx, ry, config);
    }
    else {
      detail::fermat_mul(out, rx, ry, config);
    }
    return integer::from_limbs(out) == (x * y) % modulus;
  }

  constexpr bool compile_time_product()
  {
    std::vector<limb> a(7);
    std::vector<limb> b(5);
    for (std::size_t i {0}; i < a.size(); ++i) {
      a[i] = ~limb {0} - (i * 977);
    }
    for (std::size_t i {0}; i < b.size(); ++i) {
      b[i] = (limb {1} << 63U) + (i * 31);
    }
    std::vector<limb> expected(12, 0);
    std::vector<limb> product(12, 0);
    natural::mul_basecase(expected, a, b);
    detail::mul_fft(product, a, b, detail::fft_config {.inner_threshold = 16, .max_log = 2});
    return product == expected;
  }

  static_assert(compile_time_product());
} // namespace

TEST(integer_fft_products)
{
  algebraical::splitmix64 g {20261220};
  for (std::size_t round {0}; round < 120; ++round) {
    const std::size_t       na {1 + static_cast<std::size_t>(g.below(300))};
    const std::size_t       nb {1 + static_cast<std::size_t>(g.below(na))};
    const std::vector<limb> a  {random_limbs(g, na)};
    const std::vector<limb> b  {random_limbs(g, nb)};
    std::vector<limb>       expected(na + nb, 0);
    natural::mul(expected, a, b);
    for (const detail::fft_config& config : forced) {
      std::vector<limb> product(na + nb, 0);
      detail::mul_fft(product, a, b, config);
      EXPECT(product == expected);
    }
    std::vector<limb> square(2 * na, 0);
    std::vector<limb> expected_square(2 * na, 0);
    natural::sqr(expected_square, a);
    detail::mul_fft(square, a, a, forced[round % 4]);
    EXPECT(square == expected_square);
    // The same storage, a shorter prefix: a product, not a square.
    const algebraical::natural::const_limbs prefix {algebraical::natural::const_limbs {a}.first((na + 1) / 2)};
    std::vector<limb>                       mixed(na + prefix.size(), 0);
    std::vector<limb>                       expected_mixed(na + prefix.size(), 0);
    natural::mul(expected_mixed, a, prefix);
    detail::mul_fft(mixed, a, prefix, forced[(round + 1) % 4]);
    EXPECT(mixed == expected_mixed);
  }
}

TEST(integer_fft_modular)
{
  algebraical::splitmix64 g {7};
  for (std::size_t round {0}; round < 60; ++round) {
    const std::size_t n       {std::size_t {4} << g.below(5)};
    const integer     modulus {fermat_modulus(n)};
    const integer     x       {integer::from_limbs(random_limbs(g, n))};
    const integer     y       {integer::from_limbs(random_limbs(g, n))};
    for (const detail::fft_config& config : forced) {
      EXPECT(fermat_product_holds(x, y, n, config, true));
      EXPECT(fermat_product_holds(x, y, n, config, false));
    }
    // 2^(64n) = −1, on either side and on both.
    const integer minus_one {modulus - 1};
    EXPECT(fermat_product_holds(minus_one, y, n, forced[0], true));
    EXPECT(fermat_product_holds(x, minus_one, n, forced[0], true));
    EXPECT(fermat_product_holds(minus_one, minus_one, n, forced[0], false));
    EXPECT(fermat_product_holds(x, minus_one, n, forced[3], false));
    EXPECT(fermat_product_holds(x, integer {}, n, forced[1], true));
  }
}

TEST(integer_fft_public)
{
  // Past the thresholds, integer's product and square take the FFT; Toom-3 checks them.
  algebraical::splitmix64 g  {11};
  const std::size_t       na {natural::fft_square_threshold + 100};
  const std::size_t       nb {natural::fft_threshold + 7};
  const std::vector<limb> a  {random_limbs(g, na)};
  const std::vector<limb> b  {random_limbs(g, nb)};
  std::vector<limb>       product(na + nb, 0);
  std::vector<limb>       expected(na + nb, 0);
  natural::mul(product, a, b);
  detail::mul_toom3(expected, a, b, (na + 2) / 3, false);
  EXPECT(product == expected);
  std::vector<limb> square(2 * na, 0);
  std::vector<limb> expected_square(2 * na, 0);
  natural::sqr(square, a);
  detail::mul_toom3(expected_square, a, a, (na + 2) / 3, true);
  EXPECT(square == expected_square);
  const integer x {integer::from_limbs(a)};
  EXPECT_EQ(x * x, integer::from_limbs(expected_square));
}

TEST(integer_fft_compile_time)
{
  EXPECT(compile_time_product());
}
