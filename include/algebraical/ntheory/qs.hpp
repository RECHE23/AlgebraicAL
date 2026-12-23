/*!
 * \file algebraical/ntheory/qs.hpp
 * \brief The self-initialising quadratic sieve (SIQS), for the composites whose factors the elliptic-curve method
 *        finds slowly: its time depends on `n` alone. Knuth and Schroeppel's multiplier `k`; a factor base of the
 *        primes over which `kn` is a square; polynomials `(A x + B)² − kn = A · g(x)`, `A` a product of factor-base
 *        primes near `√(2kn) / M`, its `2^(s−1)` values of `B` taken in Gray-code order so that each new polynomial's
 *        roots come by one addition a prime; a sieve of `log p` over `[−M, M)`; trial division of the values the sieve
 *        marks; one large prime a relation, pairs of them joined; then Gaussian elimination over GF(2) on the parities
 *        and the square roots of the dependencies, until one gives a proper factor.
 */
#ifndef ALGEBRAICAL_NTHEORY_QS_HPP
#define ALGEBRAICAL_NTHEORY_QS_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/random.hpp"
#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "primes.hpp"

namespace algebraical::ntheory::detail {

  /*!
   * \brief `log2 x` for `x ≥ 1`, to about 24 bits: the exponent, then the fraction's bits by repeated squaring.
   * \param[in] x The value.
   * \return The logarithm.
   */
  [[nodiscard]] constexpr double qs_log2(double x) noexcept
  {
    double out {0.0};
    while (x >= 2.0) {
      x   /= 2.0;
      out += 1.0;
    }
    double bit {0.5};
    for (int i {0}; i < 24; ++i) {
      x *= x;
      if (x >= 2.0) {
        x   /= 2.0;
        out += bit;
      }
      bit /= 2.0;
    }
    return out;
  }

  //! \brief `b^e mod p` on one word, `p < 2^32`. \param[in] b,e,p The base, the exponent, the modulus. \return It.
  [[nodiscard]] constexpr std::uint64_t qs_pow(std::uint64_t b,
                                               std::uint64_t e,
                                               std::uint64_t p) noexcept
  {
    std::uint64_t out {1 % p};
    b %= p;
    while (e != 0) {
      if ((e & 1U) != 0) {
        out = (out * b) % p;
      }
      b   = (b * b) % p;
      e >>= 1U;
    }
    return out;
  }

  //! \brief `a^−1 mod p`, `a` in `[1, p)`, `p < 2^32` prime: Fermat. \param[in] a,p The value and the prime.
  //! \return The inverse.
  [[nodiscard]] constexpr std::uint64_t qs_inverse(std::uint64_t a,
                                                   std::uint64_t p) noexcept
  {
    return qs_pow(a, p - 2, p);
  }

  /*!
   * \brief A square root of the quadratic residue `a` modulo the odd prime `p < 2^32`, by Tonelli–Shanks.
   * \param[in] a The residue, in `[1, p)`.
   * \param[in] p The prime.
   * \return The root.
   */
  [[nodiscard]] constexpr std::uint64_t qs_sqrt(std::uint64_t a,
                                                std::uint64_t p) noexcept
  {
    std::uint64_t q {p - 1};
    std::uint64_t s {0};
    while ((q & 1U) == 0) {
      q >>= 1U;
      ++s;
    }
    std::uint64_t z {2};
    while (qs_pow(z, (p - 1) / 2, p) != p - 1) {
      ++z;
    }
    std::uint64_t c    {qs_pow(z, q, p)};
    std::uint64_t t    {qs_pow(a, q, p)};
    std::uint64_t root {qs_pow(a, (q + 1) / 2, p)};
    std::uint64_t m    {s};
    while (t != 1) {
      std::uint64_t i      {0};
      std::uint64_t square {t};
      while (square != 1) {
        square = (square * square) % p;
        ++i;
      }
      std::uint64_t b {c};
      for (std::uint64_t j {i + 1}; j < m; ++j) {
        b = (b * b) % p;
      }
      root = (root * b) % p;
      c    = (b * b) % p;
      t    = (t * c) % p;
      m    = i;
    }
    return root;
  }

  /*!
   * \brief Knuth and Schroeppel's multiplier: the squarefree `k` below 75 for which the small primes divide the
   *        values `kn` makes most often, less half of `log k`.
   * \param[in] n The value, odd.
   * \return `k`.
   */
  [[nodiscard]] constexpr std::uint64_t qs_multiplier(const integer& n)
  {
    constexpr std::array<std::uint64_t, 46> candidates {1,  2,  3,  5,  6,  7,  10, 11, 13, 14, 15, 17, 19, 21, 22, 23,
                                                        26, 29, 30, 31, 33, 34, 35, 37, 38, 39, 41, 42, 43, 46, 47, 51,
                                                        53, 55, 57, 58, 59, 61, 62, 65, 66, 67, 69, 70, 71, 73};
    const std::vector<std::uint64_t>             primes     {primes_up_to(1000)};
    std::uint64_t                                best       {1};
    double                                       best_score {-1.0e9};
    for (const std::uint64_t k : candidates) {
      double              score {-0.5 * qs_log2(static_cast<double>(k))};
      const std::uint64_t mod_8 {(residue(n, 8) * k) % 8};
      if (mod_8 == 1) {
        score += 2.0;
      }
      else if (mod_8 == 5) {
        score += 1.0;
      }
      else if (mod_8 % 2 == 1) {
        score += 0.5;
      }
      for (std::size_t i {1}; i < primes.size(); ++i) {
        const std::uint64_t p      {primes[i]};
        const double        weight {qs_log2(static_cast<double>(p))};
        const std::uint64_t r      {(residue(n, p) * (k % p)) % p};
        if (r == 0) {
          score += weight / static_cast<double>(p);
        }
        else if (qs_pow(r, (p - 1) / 2, p) == 1) {
          score += 2.0 * weight / static_cast<double>(p - 1);
        }
      }
      if (score > best_score) {
        best_score = score;
        best       = k;
      }
    }
    return best;
  }

  //! \brief The sieve's parameters for `kn` of a given size.
  struct qs_parameters
  {
    std::size_t   primes     {};    //!< The factor base's size.
    std::uint64_t multiplier {};    //!< A large prime is below this times the factor base's largest.
    std::uint64_t half_width {};    //!< `M`: the sieve covers `[−M, M)`.
    double        slack      {7.0}; //!< The cutoff's allowance, in bits, for the primes not sieved and the roundings.
    std::uint64_t skip       {30};  //!< The primes below this are not sieved.
  };

  /*!
   * \brief The parameters for `kn` of `bits` bits, interpolated in a table measured here (after msieve's): 50 primes
   *        at 64 bits, 400 at 128, 4000 at 200, 40000 at 280.
   * \param[in] bits The size of `kn`.
   * \return The parameters.
   */
  [[nodiscard]] constexpr qs_parameters qs_parameters_for(std::size_t bits) noexcept
  {
    struct row
    {
      std::size_t   bits;
      std::size_t   primes;
      std::uint64_t multiplier;
      std::uint64_t half_width;
    };
    constexpr std::array<row, 10> table {{{.bits = 64, .primes = 50, .multiplier = 30, .half_width = 2048},
      {.bits = 100, .primes = 150, .multiplier = 40, .half_width = 4096},
      {.bits = 128, .primes = 400, .multiplier = 40, .half_width = 32768},
      {.bits = 150, .primes = 900, .multiplier = 40, .half_width = 32768},
      {.bits = 183, .primes = 3000, .multiplier = 60, .half_width = 32768},
      {.bits = 200, .primes = 4000, .multiplier = 60, .half_width = 32768},
      {.bits = 220, .primes = 6000, .multiplier = 60, .half_width = 65536},
      {.bits = 240, .primes = 10000, .multiplier = 80, .half_width = 65536},
      {.bits = 260, .primes = 20000, .multiplier = 100, .half_width = 65536},
      {.bits = 280, .primes = 40000, .multiplier = 100, .half_width = 98304}}};
    if (bits <= table.front().bits) {
      return {.primes     = table.front().primes, .multiplier = table.front().multiplier,
              .half_width = table.front().half_width};
    }
    for (std::size_t i {1}; i < table.size(); ++i) {
      if (bits <= table[i].bits) {
        const row&        low  {table[i - 1]};
        const row&        high {table[i]};
        const std::size_t span {high.bits - low.bits};
        const std::size_t into {bits - low.bits};
        return {.primes     = low.primes + (((high.primes - low.primes) * into) / span),
                .multiplier = low.multiplier + (((high.multiplier - low.multiplier) * into) / span),
                .half_width = high.half_width};
      }
    }
    return {.primes     = table.back().primes, .multiplier = table.back().multiplier,
            .half_width = table.back().half_width};
  }

  //! \brief A prime of the factor base.
  struct qs_prime
  {
    std::uint64_t p;    //!< The prime.
    std::uint64_t root; //!< `√(kn) mod p`; 0 when `p | k`.
    std::uint8_t  log;  //!< `log2 p`, rounded.
  };

  //! \brief A relation: `∏ roots² ≡ (−1)^… ∏ base primes · large · square² (mod n)`.
  struct qs_relation
  {
    std::vector<integer>       roots;   //!< The values `A x + B`, one or two.
    std::vector<std::uint32_t> columns; //!< The factor-base columns with multiplicity, 0 for −1.
    std::uint64_t              large;   //!< The large prime, 1 for none.
    integer                    square;  //!< The large prime of a joined pair (squared in the product), or 1.
  };

  /*!
   * \brief Pairs of partial relations with one large prime joined into full ones: the first of each prime with every
   *        other.
   * \param[in,out] partial The partial relations, sorted here by their large prime.
   * \return The joined relations.
   */
  [[nodiscard]] constexpr std::vector<qs_relation> qs_joined(std::vector<qs_relation>& partial)
  {
    std::ranges::sort(partial, {}, &qs_relation::large);
    std::vector<qs_relation> out;
    std::size_t              first {0};
    for (std::size_t i {1}; i < partial.size(); ++i) {
      if (partial[i].large != partial[first].large) {
        first = i;
        continue;
      }
      qs_relation joined {.roots   = {partial[first].roots[0], partial[i].roots[0]},
                          .columns = partial[first].columns,
                          .large   = 1,
                          .square  = integer {partial[i].large}};
      joined.columns.insert(joined.columns.end(), partial[i].columns.begin(), partial[i].columns.end());
      out.push_back(std::move(joined));
    }
    return out;
  }

  /*!
   * \brief The count of full relations the partial ones give, `partial` sorted by large prime.
   * \param[in] partial The partial relations.
   * \return The count.
   */
  [[nodiscard]] constexpr std::size_t qs_cycles(std::vector<qs_relation>& partial)
  {
    std::ranges::sort(partial, {}, &qs_relation::large);
    std::size_t out {0};
    for (std::size_t i {1}; i < partial.size(); ++i) {
      out += static_cast<std::size_t>(partial[i].large == partial[i - 1].large);
    }
    return out;
  }

  /*!
   * \brief The dependencies among relations over GF(2): their odd columns, with the columns found once dropped
   *        along with their relation until none is left, then Gaussian elimination with each row's history.
   * \param[in] relations The relations.
   * \param[in] columns   The count of columns.
   * \param[in] stop      Polled before each column of the elimination.
   * \return Sets of relations, by index, whose products are squares.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<std::vector<std::size_t>> qs_dependencies(
    const std::vector<qs_relation>& relations,
    std::size_t                     columns,
    stop_flag                       stop = nullptr)
  {
    // The odd columns of each relation.
    std::vector<std::vector<std::uint32_t>> odd(relations.size());
    for (std::size_t r {0}; r < relations.size(); ++r) {
      std::vector<std::uint32_t> sorted {relations[r].columns};
      std::ranges::sort(sorted);
      for (std::size_t i {0}; i < sorted.size();) {
        std::size_t j {i};
        while (j < sorted.size() && sorted[j] == sorted[i]) {
          ++j;
        }
        if ((j - i) % 2 == 1) {
          odd[r].push_back(sorted[i]);
        }
        i = j;
      }
    }
    // Singletons: a column odd in one relation alone keeps that relation out of every dependency.
    std::vector<bool> alive(relations.size(), true);
    bool              removed {true};
    while (removed) {
      removed = false;
      std::vector<std::size_t> count(columns, 0);
      for (std::size_t r {0}; r < relations.size(); ++r) {
        if (alive[r]) {
          for (const std::uint32_t c : odd[r]) {
            ++count[c];
          }
        }
      }
      for (std::size_t r {0}; r < relations.size(); ++r) {
        if (alive[r] && std::ranges::any_of(odd[r], [&](std::uint32_t c) { return count[c] == 1; })) {
          alive[r] = false;
          removed  = true;
        }
      }
    }
    std::vector<std::size_t> rows;
    for (std::size_t r {0}; r < relations.size(); ++r) {
      if (alive[r]) {
        rows.push_back(r);
      }
    }
    // The columns still in use, renumbered.
    std::vector<std::size_t> renumbered(columns, columns);
    std::size_t              used {0};
    for (const std::size_t r : rows) {
      for (const std::uint32_t c : odd[r]) {
        if (renumbered[c] == columns) {
          renumbered[c] = used++;
        }
      }
    }
    const std::size_t          matrix_words {(used + 63) / 64};
    const std::size_t          words        {matrix_words + ((rows.size() + 63) / 64)};
    std::vector<std::uint64_t> bits(rows.size() * words, 0);
    for (std::size_t i {0}; i < rows.size(); ++i) {
      for (const std::uint32_t c : odd[rows[i]]) {
        bits[(i * words) + (renumbered[c] / 64)] |= std::uint64_t {1} << (renumbered[c] % 64);
      }
      bits[(i * words) + matrix_words + (i / 64)] |= std::uint64_t {1} << (i % 64);
    }
    std::size_t pivot {0};
    for (std::size_t c {0}; c < used; ++c) {
      algebraical::detail::throw_if_stopped(stop);
      const std::size_t   word  {c / 64};
      const std::uint64_t mask  {std::uint64_t {1} << (c % 64)};
      std::size_t         found {pivot};
      while (found < rows.size() && (bits[(found * words) + word] & mask) == 0) {
        ++found;
      }
      if (found == rows.size()) {
        continue;
      }
      std::swap_ranges(bits.begin() + static_cast<std::ptrdiff_t>(found * words),
                       bits.begin() + static_cast<std::ptrdiff_t>((found + 1) * words),
                       bits.begin() + static_cast<std::ptrdiff_t>(pivot * words));
      for (std::size_t r {pivot + 1}; r < rows.size(); ++r) {
        if ((bits[(r * words) + word] & mask) != 0) {
          for (std::size_t w {word}; w < words; ++w) {
            bits[(r * words) + w] ^= bits[(pivot * words) + w];
          }
        }
      }
      ++pivot;
    }
    // The rows past the pivots are zero: their histories are the dependencies.
    std::vector<std::vector<std::size_t>> out;
    for (std::size_t r {pivot}; r < rows.size(); ++r) {
      std::vector<std::size_t> dependency;
      for (std::size_t i {0}; i < rows.size(); ++i) {
        if (((bits[(r * words) + matrix_words + (i / 64)] >> (i % 64)) & 1U) != 0) {
          dependency.push_back(rows[i]);
        }
      }
      out.push_back(std::move(dependency));
    }
    return out;
  }

  /*!
   * \brief The factor a dependency gives: `X = ∏ roots`, `Y = ∏ p^(e/2) · ∏ square`, `gcd(X − Y, n)`.
   * \param[in] n          The value.
   * \param[in] base       The factor base.
   * \param[in] relations  The relations.
   * \param[in] dependency The relations whose product is a square.
   * \return The GCD, 1 or `n` when the dependency is trivial.
   */
  [[nodiscard]] constexpr integer qs_square_root(const integer&                  n,
                                                 const std::vector<qs_prime>&    base,
                                                 const std::vector<qs_relation>& relations,
                                                 std::span<const std::size_t>    dependency)
  {
    std::vector<std::uint64_t> exponents(base.size() + 1, 0);
    integer                    x {1};
    integer                    y {1};
    for (const std::size_t r : dependency) {
      for (const integer& root : relations[r].roots) {
        x = (x * root) % n;
      }
      for (const std::uint32_t c : relations[r].columns) {
        ++exponents[c];
      }
      y = (y * relations[r].square) % n;
    }
    for (std::size_t c {1}; c < exponents.size(); ++c) {
      if (exponents[c] != 0) {
        y = (y * pow_mod(integer {base[c - 1].p}, integer {exponents[c] / 2}, n)) % n;
      }
    }
    return gcd(x - y, n);
  }

  /*!
   * \brief A proper factor of `n` by the self-initialising quadratic sieve, on given parameters.
   * \param[in] n      The value: odd, composite, not a perfect power, with no factor below 1000.
   * \param[in] k      The multiplier.
   * \param[in] params The parameters.
   * \param[in] extra  The relations gathered past the columns' count, and added each time the dependencies fail.
   * \param[in] seed   The seed of the choice of `A`.
   * \param[in] stop   Polled before each polynomial.
   * \return The factor.
   * \throws std::invalid_argument when parameters given directly leave too few primes to sieve or to make `A` of, or
   *         when every `A` has been used (the parameters for `n`'s size, as \ref factor takes them, never do).
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer quadratic_sieve(const integer&       n,
                                                  std::uint64_t        k,
                                                  const qs_parameters& params,
                                                  std::size_t          extra = 64,
                                                  std::uint64_t        seed  = 0x51E7E5EEDULL,
                                                  stop_flag            stop  = nullptr)
  {
    const integer       kn         {n * k};
    // M rounded up to a multiple of 16, so that the sieve's scan reads whole blocks of 32.
    const std::uint64_t half_width {std::max<std::uint64_t>(16, (params.half_width + 15) / 16 * 16)};
    const std::uint64_t width      {2 * half_width};

    // The factor base: 2, then the odd primes over which kn is a square (or which divide k).
    std::vector<qs_prime> base {{.p = 2, .root = 1, .log = 1}};
    for (std::uint64_t limit {params.primes * 16}; base.size() < params.primes; limit *= 2) {
      base.resize(1);
      for (const std::uint64_t p : primes_up_to(limit)) {
        if (p == 2 || base.size() == params.primes) {
          continue;
        }
        const std::uint64_t r {residue(kn, p)};
        if (residue(n, p) == 0) {
          return integer {p};
        }
        const auto log {static_cast<std::uint8_t>(std::bit_width(p * p) / 2)};
        if (r == 0) {
          base.push_back({.p = p, .root = 0, .log = log});
        }
        else if (qs_pow(r, (p - 1) / 2, p) == 1) {
          base.push_back({.p = p, .root = qs_sqrt(r, p), .log = log});
        }
      }
    }
    const std::size_t   count       {base.size()};
    const std::uint64_t largest     {base.back().p};
    const std::uint64_t large_bound {largest * params.multiplier};
    // The small primes are not sieved: their part of the logarithm is allowed for in the cutoff.
    std::size_t sieve_from          {1};
    while (sieve_from < count && base[sieve_from].p < params.skip) {
      ++sieve_from;
    }
    // At least six sieved primes, so that A has some to choose from (at most three divide k, all distinct).
    if (count - sieve_from < 6) {
      throw std::invalid_argument {"quadratic_sieve: too few sieved primes"};
    }
    const double  value_bits  {qs_log2(static_cast<double>(half_width)) +
                               ((static_cast<double>(kn.bit_length()) - 1.5) / 2.0)};
    const double  cutoff_bits {value_bits - qs_log2(static_cast<double>(large_bound)) - params.slack};
    const auto    cutoff      {static_cast<std::uint8_t>(std::max(cutoff_bits, 8.0))};

    // A: s primes near the s-th root of √(2kn) / M, from a window of the factor base.
    const integer     target {isqrt(kn << 1) / half_width};
    std::size_t       s      {std::max<std::size_t>(2, (target.bit_length() + 5) / 11)};
    std::size_t       low    {sieve_from};
    std::size_t       high   {count};
    for (;; ++s) {
      const integer ideal {iroot(target, s)};
      while (low < count && base[low].p * 2 < ideal) {
        ++low;
      }
      while (high > low && base[high - 1].p > ideal * 2) {
        --high;
      }
      if (high - low >= s + 4) {
        break;
      }
      low  = sieve_from;
      high = count;
      if (ideal <= base[sieve_from].p) {
        break;
      }
    }
    if (high - low < s + 4) {
      throw std::invalid_argument {"quadratic_sieve: too few sieved primes for A"};
    }
    // The count of A the whole sieved base offers, C(m, s) over its m primes that do not divide k, capped.
    std::size_t candidates {0};
    for (std::size_t i {sieve_from}; i < count; ++i) {
      candidates += static_cast<std::size_t>(base[i].root != 0);
    }
    std::uint64_t a_count {1};
    for (std::size_t i {1}; i <= s && a_count < (std::uint64_t {1} << 32U); ++i) {
      a_count = a_count * (candidates - s + i) / i;
    }

    std::vector<std::uint8_t>  sieve(static_cast<std::size_t>(width));
    std::vector<std::uint64_t> first(count);
    std::vector<std::uint64_t> second(count);
    std::vector<std::uint64_t> steps(count * s);
    std::vector<bool>          in_a(count, false);
    std::vector<qs_relation>   full;
    std::vector<qs_relation>   partial;
    std::vector<integer>       used_a;
    splitmix64                 random {seed};
    std::size_t                need   {count + 1 + extra};
    // The partial relations are sorted to count their pairs only once the store has reached the relations needed and
    // has grown by a twentieth since the last count.
    std::size_t next_check            {need};
    std::size_t duplicates            {0};
    while (true) {
      const std::size_t stored {full.size() + partial.size()};
      const bool        check  {stored >= next_check};
      if (check) {
        next_check = std::max(need, stored + std::max<std::size_t>(1, stored / 20));
      }
      if (check && full.size() + qs_cycles(partial) >= need) {
        std::vector<qs_relation> relations {full};
        for (qs_relation& joined : qs_joined(partial)) {
          relations.push_back(std::move(joined));
        }
        for (const std::vector<std::size_t>& dependency : qs_dependencies(relations, count + 1, stop)) {
          integer g {qs_square_root(n, base, relations, dependency)};
          if (g != 1 && g != n) {
            return g;
          }
        }
        need += extra;
      }

      // A new A, not used before.
      if (used_a.size() >= a_count) {
        throw std::invalid_argument {"quadratic_sieve: every A is used"};
      }
      std::vector<std::size_t> chosen;
      integer                  a {1};
      while (chosen.size() < s) {
        const std::size_t i {low + static_cast<std::size_t>(random.below(high - low))};
        if (std::ranges::find(chosen, i) != chosen.end() || base[i].root == 0) {
          continue;
        }
        chosen.push_back(i);
        a *= base[i].p;
        if (chosen.size() == s && std::ranges::find(used_a, a) != used_a.end()) {
          chosen.clear();
          a = integer {1};
          // Every A of the window may be used: widen it now and then.
          if (++duplicates % 16 == 0) {
            low  = std::max(sieve_from, low - 1);
            high = std::min(count, high + 1);
          }
        }
      }
      used_a.push_back(a);
      in_a.assign(count, false);
      for (const std::size_t i : chosen) {
        in_a[i] = true;
      }
      // B_l = (A / q_l) · γ_l, γ_l = √(kn) · (A / q_l)^−1 mod q_l, the smaller sign: B = Σ B_l has B² ≡ kn (mod A).
      std::vector<integer> parts;
      integer              b;
      for (const std::size_t i : chosen) {
        const std::uint64_t q     {base[i].p};
        const integer       rest  {a / q};
        std::uint64_t       gamma {(base[i].root * qs_inverse(residue(rest, q), q)) % q};
        if (gamma > q / 2) {
          gamma = q - gamma;
        }
        parts.push_back(rest * gamma);
        b += parts.back();
      }
      // The roots of g modulo each sieved prime, as positions x + M, and the steps of the Gray code.
      for (std::size_t i {sieve_from}; i < count; ++i) {
        if (in_a[i]) {
          continue;
        }
        const std::uint64_t p       {base[i].p};
        const std::uint64_t inverse {qs_inverse(residue(a, p), p)};
        const std::uint64_t b_mod   {residue(b, p)};
        const std::uint64_t shift   {half_width % p};
        first[i]  = (((((base[i].root + p - b_mod) % p) * inverse) % p) + shift) % p;
        second[i] = (((((2 * p - base[i].root - b_mod) % p) * inverse) % p) + shift) % p;
        for (std::size_t l {0}; l < s; ++l) {
          steps[(l * count) + i] = (((2 * residue(parts[l], p)) % p) * inverse) % p;
        }
      }
      std::vector<bool> negative(s, false);
      for (std::uint64_t polynomial {0}; polynomial < (std::uint64_t {1} << (s - 1)); ++polynomial) {
        algebraical::detail::throw_if_stopped(stop);
        if (polynomial != 0) {
          // Gray code: B_l with l = 1 + the trailing zeros flips its sign.
          const std::size_t l {1 + static_cast<std::size_t>(std::countr_zero(polynomial))};
          negative[l] = !negative[l];
          for (std::size_t i {sieve_from}; i < count; ++i) {
            if (in_a[i]) {
              continue;
            }
            // B less 2 B_l moves the roots by + the step, B plus 2 B_l by − it: p − step, then at most one p off.
            const std::uint64_t p    {base[i].p};
            std::uint64_t       step {steps[(l * count) + i]};
            if (!negative[l]) {
              step = p - step;
            }
            first[i]  += step;
            second[i] += step;
            if (first[i] >= p) {
              first[i] -= p;
            }
            if (second[i] >= p) {
              second[i] -= p;
            }
          }
          if (negative[l]) {
            b -= parts[l] << 1U;
          }
          else {
            b += parts[l] << 1U;
          }
        }
        const integer c {((b * b) - kn) / a};

        std::ranges::fill(sieve, std::uint8_t {0});
        for (std::size_t i {sieve_from}; i < count; ++i) {
          if (in_a[i]) {
            continue;
          }
          const std::uint64_t p   {base[i].p};
          const std::uint8_t  log {base[i].log};
          for (std::uint64_t j {first[i]}; j < width; j += p) {
            sieve[static_cast<std::size_t>(j)] += log;
          }
          if (second[i] != first[i]) {
            for (std::uint64_t j {second[i]}; j < width; j += p) {
              sieve[static_cast<std::size_t>(j)] += log;
            }
          }
        }

        // The values the sieve marks, a block of 32 at a time first (a maximum the compiler vectorises).
        std::vector<std::uint64_t> marked;
        for (std::size_t block {0}; block < sieve.size(); block += 32) {
          std::uint8_t top {0};
          for (std::size_t j {block}; j < block + 32; ++j) {
            top = std::max(top, sieve[j]);
          }
          if (top >= cutoff) {
            for (std::size_t j {block}; j < block + 32; ++j) {
              if (sieve[j] >= cutoff) {
                marked.push_back(j);
              }
            }
          }
        }
        for (const std::uint64_t j : marked) {
          // g(x) = A x² + 2 B x + C, (A x + B)² − kn = A g(x).
          const integer x        {static_cast<std::int64_t>(j) - static_cast<std::int64_t>(half_width)};
          // Never 0: kn is no square, n having no factor below 1000 and not being a perfect power.
          integer       g        {(((a * x) + (b << 1U)) * x) + c};
          qs_relation   relation {.roots = {(a * x) + b}, .columns = {}, .large = 1, .square = integer {1}};
          for (const std::size_t i : chosen) {
            relation.columns.push_back(static_cast<std::uint32_t>(i + 1));
          }
          if (g.is_negative()) {
            relation.columns.push_back(0);
            g = -g;
          }
          for (std::size_t i {0}; i < count; ++i) {
            const std::uint64_t p       {base[i].p};
            bool                divides {false};
            if (i < sieve_from || in_a[i]) {
              divides = residue(g, p) == 0;
            }
            else {
              const std::uint64_t position {j % p};
              divides = position == first[i] || position == second[i];
            }
            if (divides) {
              while (residue(g, p) == 0) {
                g /= p;
                relation.columns.push_back(static_cast<std::uint32_t>(i + 1));
              }
            }
          }
          if (g == 1) {
            full.push_back(std::move(relation));
          }
          else if (g < large_bound) {
            relation.large = g.to<std::uint64_t>();
            partial.push_back(std::move(relation));
          }
        }
      }
    }
  }

  /*!
   * \brief A proper factor of `n` by the self-initialising quadratic sieve, on Knuth and Schroeppel's multiplier and
   *        the parameters for its size.
   * \param[in] n    The value: odd, composite, not a perfect power, with no factor below 1000.
   * \param[in] stop Polled before each polynomial.
   * \return The factor.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer quadratic_sieve(const integer& n,
                                                  stop_flag      stop = nullptr)
  {
    const std::uint64_t k {qs_multiplier(n)};
    return quadratic_sieve(n, k, qs_parameters_for((n * k).bit_length()), 64, 0x51E7E5EEDULL, stop);
  }
} // namespace algebraical::ntheory::detail

#endif // ALGEBRAICAL_NTHEORY_QS_HPP
