// The multimodular determinant against Bareiss's on random matrices of orders 1 to 40 and entries from 0 to 300 bits,
// of every sign; singular matrices (a repeated row, a zero row); permutations (exchanges, zero entries below a pivot);
// an entry that is a negative multiple of the first prime; and its word-sized parts: Shoup's products and the
// determinant modulo a prime, during compilation too.
#include <cstddef>
#include <cstdint>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <algebraical/matrix/modular.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::limb;
  using imatrix    = algebraical::matrix<integer>;
  namespace detail = algebraical::detail;

  integer random_entry(algebraical::splitmix64& rng,
                       unsigned                 bits)
  {
    integer x {};
    for (unsigned done {0}; done < bits; done += 64) {
      x = (x << 64U) + integer {rng.next()};
    }
    x >>= static_cast<std::size_t>((64 - (bits % 64)) % 64);
    return rng.below(2) == 0 ? x : -x;
  }

  imatrix random_square(algebraical::splitmix64& rng,
                        std::size_t              n,
                        unsigned                 bits)
  {
    std::vector<integer> e;
    for (std::size_t k {0}; k < n * n; ++k) {
      e.push_back(random_entry(rng, bits));
    }
    return imatrix {n, n, std::move(e), {}};
  }
} // namespace

TEST(matrix_modular_against_bareiss)
{
  algebraical::splitmix64 rng {20261222};
  for (const unsigned bits : {1U, 8U, 64U, 65U, 300U}) {
    for (const std::size_t n : {std::size_t {1}, std::size_t {2}, std::size_t {5}, std::size_t {16}, std::size_t {23},
                                std::size_t {40}}) {
      const imatrix a {random_square(rng, n, bits)};
      EXPECT_EQ(detail::multimodular_determinant(a, nullptr), detail::bareiss(a, nullptr).determinant);
    }
  }
  // Through determinant: from order 16 the multimodular method, below it Bareiss's; both signs of the result.
  for (int round {0}; round < 6; ++round) {
    const imatrix a {random_square(rng, 17, 20)};
    EXPECT_EQ(determinant(a), detail::bareiss(a, nullptr).determinant);
  }
}

TEST(matrix_modular_special)
{
  algebraical::splitmix64 rng {7};
  const auto              entries {[&](std::size_t n, unsigned bits) { return random_square(rng, n, bits).entries(); }};
  // Singular: a repeated row, a zero row.
  constexpr std::size_t width    {18};
  std::vector<integer>  repeated {entries(18, 30)};
  for (std::size_t j {0}; j < 18; ++j) {
    repeated[(17 * width) + j] = repeated[(3 * width) + j];
  }
  EXPECT_EQ(determinant(imatrix {18, 18, repeated, {}}), integer {});
  std::vector<integer> zero_row {entries(18, 30)};
  for (std::size_t j {0}; j < 18; ++j) {
    zero_row[(5 * width) + j] = integer {};
  }
  EXPECT_EQ(determinant(imatrix {18, 18, zero_row, {}}), integer {});
  // A permutation of 20 (each row one nonzero entry in another column): its sign; zero entries below every pivot.
  std::vector<integer> permutation(400);
  for (std::size_t i {0}; i < 20; ++i) {
    permutation[(i * 20) + (((i * 7) + 3) % 20)] = integer {i % 3 == 0 ? -2 : 1};
  }
  const imatrix p {20, 20, permutation, {}};
  EXPECT_EQ(determinant(p), detail::bareiss(p, nullptr).determinant);
  // Entries that are multiples of the first prime, one negative: their residues are 0.
  const limb           first    {detail::word_prime_below(detail::word_prime_start + 1)};
  std::vector<integer> multiple {entries(16, 10)};
  const integer        prime    {first};
  multiple[0]                           = -prime;
  multiple[(4 * std::size_t {16}) + 9]  = prime * 3;
  const imatrix m {16, 16, multiple, {}};
  EXPECT_EQ(determinant(m), detail::bareiss(m, nullptr).determinant);
}

TEST(matrix_modular_words)
{
  // Shoup's products against the plain ones, modulo the first prime.
  const limb                                       p   {detail::word_prime_below(detail::word_prime_start + 1)};
  const algebraical::ntheory::detail::modulus64    m   {p};
  algebraical::splitmix64                          rng {3};
  for (int round {0}; round < 2000; ++round) {
    const limb w {rng.next() % p};
    const limb x {round < 4 ? p - 1 - static_cast<limb>(round) : rng.next() % p};
    EXPECT_EQ(detail::shoup_mul(detail::shoup(w, m), x, p), m.mul(w, x));
  }
  // The determinant modulo 7 of (0 2; 3 1): an exchange, −6 ≡ 1.
  static_assert([] {
                  std::vector<limb> a {0, 2, 3, 1};
                  return detail::determinant_mod(a, 2, algebraical::ntheory::detail::modulus64 {7});
                }() == 1);
  static_assert([] {
                  std::vector<limb> a {1, 2, 2, 4};
                  return detail::determinant_mod(a, 2, algebraical::ntheory::detail::modulus64 {7});
                }() == 0);
}
