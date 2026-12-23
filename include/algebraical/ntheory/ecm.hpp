/*!
 * \file algebraical/ntheory/ecm.hpp
 * \brief Lenstra's elliptic-curve method (ECM), which `factor` runs on the cofactors of more than one limb: a factor
 *        `p` turns up when the order of a random curve modulo `p` is smooth, so its cost depends on the size of
 *        `p`, not of `n` (about `exp(√(2 ln p ln ln p))` curve operations).
 *
 *        Each curve is Montgomery's `By² = x³ + Ax² + x` in Suyama's parametrisation (its order a multiple of 12),
 *        on the `x`-coordinate alone in projective `(X : Z)`, residues in Montgomery's form. Stage 1 multiplies the
 *        starting point by every prime power up to `B1` (Montgomery's ladder); stage 2 looks for one more prime `q`
 *        in `(B1, B2]` by the standard continuation: the points `j·Q` for `j` coprime to `D` below `D/2`, the points
 *        `m·D·Q`, and the product of the differences `X_m·Z_j − X_j·Z_m` over the primes `m·D ± j`, one GCD at the
 *        end of each stage. The bounds grow with the curves tried, as for factors of 15, 20, 25, … digits.
 */
#ifndef ALGEBRAICAL_NTHEORY_ECM_HPP
#define ALGEBRAICAL_NTHEORY_ECM_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "../core/random.hpp"
#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/montgomery.hpp"
#include "../integer/value.hpp"
#include "primes.hpp"

namespace algebraical::ntheory::detail {

  using algebraical::detail::montgomery_ring;

  //! \brief A point of a curve by its `x`-coordinate in projective form, `x = X / Z`, residues in Montgomery's form.
  struct ecm_point
  {
    std::vector<limb> x; //!< `X`.
    std::vector<limb> z; //!< `Z`.
  };

  //! \brief The bounds of one curve.
  struct ecm_bounds
  {
    std::uint64_t b1; //!< Stage 1: every prime power up to it.
    std::uint64_t b2; //!< Stage 2: one more prime up to it.
  };

  //! \brief A level of ECM: the bounds and the count of curves tried with them.
  using ecm_level = std::pair<ecm_bounds, std::uint64_t>;

  //! \brief The levels, from the optimal bounds for factors of 15, 20, 25, 30, 35 and 40 digits; past the last,
  //!        its bounds again.
  inline constexpr std::array<ecm_level, 6> ecm_levels {{
    {{.b1 = 2000, .b2 = 200000}, 25},
    {{.b1 = 11000, .b2 = 1100000}, 90},
    {{.b1 = 50000, .b2 = 5000000}, 300},
    {{.b1 = 250000, .b2 = 25000000}, 700},
    {{.b1 = 1000000, .b2 = 100000000}, 1800},
    {{.b1 = 3000000, .b2 = 300000000}, 5100},
  }};

  //! \brief The curve arithmetic on `x` alone: the ring, `(A + 2) / 4` in Montgomery's form, and scratch.
  class ecm_curve
  {
  public:

    /*!
     * \brief The curve of `a24 = (A + 2) / 4`.
     * \param[in] ring The arithmetic modulo `n`.
     * \param[in] a24  `(A + 2) / 4`, in Montgomery's form.
     */
    constexpr ecm_curve(montgomery_ring&  ring,
                        std::vector<limb> a24)
      : ring_ {&ring}
        , a24_ {std::move(a24)}
        , t0_ (ring.size(), 0)
        , t1_ (ring.size(), 0)
        , t2_ (ring.size(), 0)
        , t3_ (ring.size(), 0)
    {}

    //! \brief `out = 2P`. \param[in] p The point. \param[out] out The double; may be `p`.
    constexpr void dbl(const ecm_point& p,
                       ecm_point&       out)
    {
      ring_->add(t0_, p.x, p.z);
      ring_->sqr(t0_, t0_);        // (X + Z)²
      ring_->sub(t1_, p.x, p.z);
      ring_->sqr(t1_, t1_);        // (X − Z)²
      ring_->mul(out.x, t0_, t1_);
      ring_->sub(t2_, t0_, t1_);   // 4XZ
      ring_->mul(t3_, a24_, t2_);
      ring_->add(t3_, t3_, t1_);
      ring_->mul(out.z, t2_, t3_);
    }

    /*!
     * \brief `out = P + Q` from their difference.
     * \param[in]  p,q        The points; `out` may be either.
     * \param[in]  difference `P − Q`, not `out`.
     * \param[out] out        The sum.
     */
    constexpr void add(const ecm_point& p,
                       const ecm_point& q,
                       const ecm_point& difference,
                       ecm_point&       out)
    {
      ring_->sub(t0_, p.x, p.z);
      ring_->add(t1_, q.x, q.z);
      ring_->mul(t0_, t0_, t1_);   // (XP − ZP)(XQ + ZQ)
      ring_->add(t1_, p.x, p.z);
      ring_->sub(t2_, q.x, q.z);
      ring_->mul(t1_, t1_, t2_);   // (XP + ZP)(XQ − ZQ)
      ring_->add(t2_, t0_, t1_);
      ring_->sqr(t2_, t2_);
      ring_->sub(t3_, t0_, t1_);
      ring_->sqr(t3_, t3_);
      ring_->mul(out.x, difference.z, t2_);
      ring_->mul(out.z, difference.x, t3_);
    }

    /*!
     * \brief `k·P` by Montgomery's ladder, `(R0, R1) = (jP, (j + 1)P)` from the top bit down.
     * \param[in] p The point.
     * \param[in] k The multiplier, positive.
     * \return The multiple.
     */
    [[nodiscard]] constexpr ecm_point multiply(const ecm_point& p,
                                               std::uint64_t    k)
    {
      ecm_point low  {p};
      ecm_point high {p};
      dbl(p, high);
      for (auto bit {static_cast<unsigned>(std::bit_width(k)) - 1U}; bit > 0; --bit) {
        if (((k >> (bit - 1U)) & 1U) != 0) {
          add(low, high, p, low);
          dbl(high, high);
        }
        else {
          add(high, low, p, high);
          dbl(low, low);
        }
      }
      return low;
    }

    //! \brief The ring. \return It.
    [[nodiscard]] constexpr montgomery_ring& ring() noexcept
    {
      return *ring_;
    }

  private:

    montgomery_ring*  ring_; //!< The arithmetic modulo `n`, which outlives the curve.
    std::vector<limb> a24_;  //!< `(A + 2) / 4`.
    std::vector<limb> t0_;   //!< Scratch.
    std::vector<limb> t1_;   //!< Scratch.
    std::vector<limb> t2_;   //!< Scratch.
    std::vector<limb> t3_;   //!< Scratch.
  };

  //! \brief `g` when it is a proper factor of `n`. \param[in] g A divisor of `n`. \param[in] n The value.
  //! \return `g` when `1 < g < n`, otherwise nothing.
  [[nodiscard]] constexpr std::optional<integer> proper_factor(integer        g,
                                                               const integer& n)
  {
    if (g == 1 || g == n) {
      return std::nullopt;
    }
    return g;
  }

  //! \brief The giant steps of stage 2 normalised together, each batch one inversion.
  inline constexpr std::size_t ecm_giant_batch {256};

  /*!
   * \brief Replaces each point's `X` by `x = X / Z`, by Montgomery's batch inversion: the running products of the
   *        `Z`, one inversion of the last, then each inverse from its neighbours, three products a point.
   * \param[in,out] ring   The arithmetic modulo `n`.
   * \param[in,out] points The points, at least one; their `Z` are left as they were.
   * \return 1 when every `Z` is invertible; otherwise `gcd(Z_0 ⋯ Z_last, n)`, which a factor of `n` divides.
   */
  [[nodiscard]] constexpr integer normalise(montgomery_ring&            ring,
                                            std::span<ecm_point* const> points)
  {
    std::vector<std::vector<limb>> running(points.size(), std::vector<limb>(ring.size(), 0));
    running[0] = points[0]->z;
    for (std::size_t i {1}; i < points.size(); ++i) {
      ring.mul(running[i], running[i - 1], points[i]->z);
    }
    const integer                last    {ring.value(running.back())};
    const std::optional<integer> inverse {mod_inverse(last, ring.modulus())};
    if (!inverse) {
      return gcd(last, ring.modulus());
    }
    // inverse_all = (Z_0 ⋯ Z_i)⁻¹, walking down.
    std::vector<limb> inverse_all {ring.from(*inverse)};
    std::vector<limb> inverse_one(ring.size(), 0);
    for (std::size_t i {points.size() - 1}; i > 0; --i) {
      ring.mul(inverse_one, inverse_all, running[i - 1]);
      ring.mul(inverse_all, inverse_all, points[i]->z);
      ring.mul(points[i]->x, points[i]->x, inverse_one);
    }
    ring.mul(points[0]->x, points[0]->x, inverse_all);
    return integer {1};
  }

  /*!
   * \brief Stage 2 on the point `Q`: the product of `x_m − x_j` over the primes `m·D ± j` in `(B1, B2]`, `x_j` the
   *        normalised `x` of `j·Q` and `x_m` that of `m·D·Q` (they agree modulo `p` when `(m·D ∓ j)·Q` vanishes
   *        there), one product a prime.
   * \param[in,out] curve  The curve.
   * \param[in]     q      The point after stage 1.
   * \param[in]     bounds The bounds.
   * \param[in]     stop   Polled before each batch of giant steps.
   * \return `gcd(product, n)`, or the GCD a failed inversion gave.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer ecm_stage_2(ecm_curve&        curve,
                                              const ecm_point&  q,
                                              const ecm_bounds& bounds,
                                              stop_flag         stop = nullptr)
  {
    // D = 2·3·5·7·11 for the usual bounds, smaller for small ones so that a few giant steps remain.
    std::uint64_t d {2310};
    if (bounds.b2 < 100 * d) {
      d = bounds.b2 < 3000 ? 30 : 210;
    }
    montgomery_ring& ring        {curve.ring()};
    // The baby steps j·Q for the odd j below D/2 (each from j − 2 and 2Q), normalised for j coprime to D.
    const std::uint64_t    half  {d / 2};
    std::vector<ecm_point> baby(static_cast<std::size_t>(half));
    ecm_point              twice {q};
    curve.dbl(q, twice);
    baby[1] = q;
    baby[3] = curve.multiply(q, 3);
    for (std::uint64_t j {5}; j < half; j += 2) {
      baby[static_cast<std::size_t>(j)] = q;
      curve.add(baby[static_cast<std::size_t>(j - 2)], twice, baby[static_cast<std::size_t>(j - 4)],
                baby[static_cast<std::size_t>(j)]);
    }
    std::vector<std::uint64_t> coprime;
    std::vector<ecm_point*>    to_normalise;
    for (std::uint64_t j {1}; j < half; j += 2) {
      if (std::gcd(j, d) == 1) {
        coprime.push_back(j);
        to_normalise.push_back(&baby[static_cast<std::size_t>(j)]);
      }
    }
    integer g {normalise(ring, to_normalise)};
    if (g != 1) {
      return g;
    }
    // The giant steps m·G, G = D·Q, from the first m whose window reaches past B1, normalised in batches.
    const ecm_point     giant   {curve.multiply(q, d)};
    const std::uint64_t first   {std::max<std::uint64_t>(1, bounds.b1 / d)};
    const std::uint64_t last    {(bounds.b2 / d) + 1};
    ecm_point           current {curve.multiply(giant, first)};
    ecm_point           next    {curve.multiply(giant, first + 1)};
    ecm_point           after   {current};
    // The primes of each window (m·D − D/2, m·D + D/2) by a sieve with the primes up to √(B2 + D), each prime's
    // next multiple from p² carried from window to window.
    const std::vector<std::uint64_t> sieving {primes_up_to(isqrt(integer {bounds.b2 + d}).to<std::uint64_t>() + 1)};
    std::vector<std::uint64_t>       next_multiple(sieving.size());
    const std::uint64_t              origin  {(first * d) - half};
    for (std::size_t i {0}; i < sieving.size(); ++i) {
      const std::uint64_t p {sieving[i]};
      next_multiple[i] = std::max(p * p, ((origin + p - 1) / p) * p);
    }
    std::vector<std::uint8_t> prime(static_cast<std::size_t>(d), 0);
    std::vector<limb>         product {ring.from(integer {1})};
    std::vector<limb>         difference(ring.size(), 0);
    std::vector<ecm_point>    batch(ecm_giant_batch);
    std::vector<ecm_point*>   pointers;
    for (std::uint64_t m {first}; m <= last; m += ecm_giant_batch) {
      algebraical::detail::throw_if_stopped(stop);
      const std::uint64_t count {std::min<std::uint64_t>(ecm_giant_batch, last + 1 - m)};
      pointers.clear();
      for (std::uint64_t i {0}; i < count; ++i) {
        batch[static_cast<std::size_t>(i)] = current;
        pointers.push_back(&batch[static_cast<std::size_t>(i)]);
        curve.add(next, giant, current, after);
        std::swap(current, next);
        std::swap(next, after);
      }
      g = normalise(ring, pointers);
      if (g != 1) {
        return g;
      }
      for (std::uint64_t i {0}; i < count; ++i) {
        const std::uint64_t window {m + i};
        const std::uint64_t start  {(window * d) - half};
        std::ranges::fill(prime, std::uint8_t {1});
        for (std::size_t s {0}; s < sieving.size(); ++s) {
          std::uint64_t& multiple {next_multiple[s]};
          for (; multiple < start + d; multiple += sieving[s]) {
            prime[static_cast<std::size_t>(multiple - start)] = 0;
          }
        }
        const ecm_point& point {batch[static_cast<std::size_t>(i)]};
        for (const std::uint64_t j : coprime) {
          const std::uint64_t above {(window * d) + j};
          const std::uint64_t below {(window * d) - j};
          if ((prime[static_cast<std::size_t>(half + j)] == 0 || above > bounds.b2) &&
              (prime[static_cast<std::size_t>(half - j)] == 0 || below <= bounds.b1)) {
            continue;
          }
          ring.sub(difference, point.x, baby[static_cast<std::size_t>(j)].x);
          ring.mul(product, product, difference);
        }
      }
    }
    return gcd(integer::from_limbs(product), ring.modulus());
  }

  //! \brief The primes of stage 1 between two GCDs.
  inline constexpr std::size_t ecm_stage_1_batch {64};

  //! \brief The largest power of `p` up to `bound`. \param[in] p A prime. \param[in] bound The bound, at least `p`.
  //! \return The power.
  [[nodiscard]] constexpr std::uint64_t largest_power(std::uint64_t p,
                                                      std::uint64_t bound) noexcept
  {
    std::uint64_t power {p};
    while (power <= bound / p) {
      power *= p;
    }
    return power;
  }

  /*!
   * \brief One curve of ECM on `n`, from Suyama's parameter `σ`: `u = σ² − 5`, `v = 4σ`, the starting point
   *        `(u³ : v³)` and `(A + 2) / 4 = (v − u)³ (3u + v) / (16 u³ v)`.
   * \param[in] n      The value, odd, with no factor below 7 and not a prime power.
   * \param[in] sigma  The parameter, in `[6, n)`.
   * \param[in] bounds The bounds.
   * \param[in] stop   Polled before each batch of stage 1's primes and of stage 2's giant steps, so a curve of large
   *                   bounds stops within a fraction of a second.
   * \return A factor in `(1, n)`, or nothing when this curve finds none.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::optional<integer> ecm_try(const integer&    n,
                                                         const integer&    sigma,
                                                         const ecm_bounds& bounds,
                                                         stop_flag         stop = nullptr)
  {
    const integer                u           {((sigma * sigma) - 5) % n};
    const integer                v           {(sigma * 4) % n};
    const integer                u3          {(u * u * u) % n};
    const integer                v3          {(v * v * v) % n};
    const integer                difference  {div_rem(v - u, n, rounding::euclidean).remainder};
    const integer                cube        {(((difference * difference) % n) * difference) % n};
    const integer                numerator   {(cube * (((u * 3) + v) % n)) % n};
    const integer                denominator {(u3 * v * 16) % n};
    const std::optional<integer> inverse     {mod_inverse(denominator, n)};
    if (!inverse) {
      return proper_factor(gcd(denominator, n), n);
    }
    montgomery_ring ring  {n};
    ecm_curve       curve {ring, ring.from((numerator * *inverse) % n)};
    ecm_point       point {.x = ring.from(u3), .z = ring.from(v3)};
    // Stage 1: each prime's largest power up to B1, a GCD after each batch of primes. When a batch ends at infinity
    // modulo every factor at once (the GCD is n, as for many small factors), it is taken again from its start, a GCD
    // after each prime, so that the first prime to reach infinity modulo some factor gives that factor alone.
    const std::vector<std::uint64_t> primes {primes_up_to(bounds.b1)};
    for (std::size_t from {0}; from < primes.size(); from += ecm_stage_1_batch) {
      algebraical::detail::throw_if_stopped(stop);
      const std::size_t to    {std::min(primes.size(), from + ecm_stage_1_batch)};
      const ecm_point   saved {point};
      for (std::size_t i {from}; i < to; ++i) {
        point = curve.multiply(point, largest_power(primes[i], bounds.b1));
      }
      integer g {gcd(integer::from_limbs(point.z), n)};
      if (g == n) {
        // The batch ends at n, so a prime within it ends this walk: at a factor, or at n when two factors reach
        // infinity on the same prime (the curve then gives up).
        point = saved;
        g     = integer {1};
        for (std::size_t i {from}; g == 1; ++i) {
          point = curve.multiply(point, largest_power(primes[i], bounds.b1));
          g     = gcd(integer::from_limbs(point.z), n);
        }
      }
      if (g != 1) {
        return proper_factor(std::move(g), n);
      }
    }
    return proper_factor(ecm_stage_2(curve, point, bounds, stop), n);
  }

  /*!
   * \brief A factor of the composite `n` by ECM within a count of levels, the curves' parameters from a fixed seed
   *        (so the result is reproducible) and their bounds growing level by level.
   * \param[in] n      The value, odd, composite, with no factor below 1000 and not a perfect power.
   * \param[in] levels The levels, at least one; the last repeats.
   * \param[in] count  The levels to run.
   * \param[in] stop   Polled before each curve, and within it (\ref ecm_try).
   * \return A factor in `(1, n)`, or nothing when every curve of those levels failed.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::optional<integer> ecm(const integer&             n,
                                                     std::span<const ecm_level> levels,
                                                     std::size_t                count,
                                                     stop_flag                  stop = nullptr)
  {
    splitmix64 random {0xECC0FFEE};
    for (std::size_t level {0}; level < count; ++level) {
      const auto& [bounds, curves] {levels[std::min(level, levels.size() - 1)]};
      for (std::uint64_t curve {0}; curve < curves; ++curve) {
        algebraical::detail::throw_if_stopped(stop);
        const integer          sigma {integer {6} + integer {random.next() >> 32U}};
        std::optional<integer> found {ecm_try(n, sigma, bounds, stop)};
        if (found) {
          return found;
        }
      }
    }
    return std::nullopt;
  }

  /*!
   * \brief A factor of the composite `n` by ECM, the levels run until one is found.
   * \param[in] n      The value, odd, composite, with no factor below 1000 and not a perfect power.
   * \param[in] levels The levels, at least one; the last repeats.
   * \param[in] stop   Polled before each curve: the only way to end the search early.
   * \return A factor in `(1, n)`.
   * \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr integer ecm(const integer&             n,
                                      std::span<const ecm_level> levels = ecm_levels,
                                      stop_flag                  stop   = nullptr)
  {
    // Some curve finds a factor in time: value_or reads it without a branch that could never run.
    return ecm(n, levels, std::numeric_limits<std::size_t>::max(), stop).value_or(integer {});
  }
} // namespace algebraical::ntheory::detail

#endif // ALGEBRAICAL_NTHEORY_ECM_HPP
