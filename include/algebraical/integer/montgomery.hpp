/*!
 * \file algebraical/integer/montgomery.hpp
 * \brief Arithmetic modulo `n`: in Montgomery's form for an odd `n` of `k` limbs (`montgomery_ring`), by a product
 *        and a division otherwise (`division_ring`, the same interface). Montgomery's form serves for the algorithms
 *        that multiply modulo one `n` many times (`pow_mod`, the primality tests, the elliptic-curve method): a
 *        residue `x` is held as `x · R mod n`, `R = 2^(64k)`, so that a product needs no division, only Montgomery's
 *        reduction (REDC), interleaved with the product limb by limb (the CIOS form: `k + 2` limbs of scratch, `2k² +
 *        k` limb products).
 */
#ifndef ALGEBRAICAL_INTEGER_MONTGOMERY_HPP
#define ALGEBRAICAL_INTEGER_MONTGOMERY_HPP

#include <algorithm>
#include <cstddef>
#include <vector>

#include "../core/limb.hpp"
#include "natural.hpp"
#include "value.hpp"

namespace algebraical::detail {

  //! \brief The largest modulus, in limbs, on Montgomery's arithmetic: past it, its quadratic products lose to a
  //!        product by Karatsuba's or Toom's method and a division.
  inline constexpr std::size_t montgomery_limbs {28};

  /*!
   * \brief The arithmetic modulo an odd `n > 1` of `k` limbs, residues in Montgomery's form as spans of `k` limbs,
   *        each in `[0, n)`. The products share a scratch buffer, so the arithmetic is not `const`.
   */
  class montgomery_ring
  {
  public:

    using residue = std::vector<limb>; //!< A residue, `k` limbs.


    //! \brief The ring modulo `n`. \param[in] n The modulus, odd, above 1.
    constexpr explicit montgomery_ring(const integer& n)
      : modulus_ {n}
        , limbs_ {n.limbs().begin(), n.limbs().end()}
        , inverse_ {negated_inverse(n.limbs()[0])}
        , product_ (n.limbs().size() + 2, 0)
    {}

    //! \brief The modulus. \return It.
    [[nodiscard]] constexpr const integer& modulus() const noexcept
    {
      return modulus_;
    }

    //! \brief The size of a residue, in limbs. \return `k`.
    [[nodiscard]] constexpr std::size_t size() const noexcept
    {
      return limbs_.size();
    }

    //! \brief The form of `x`. \param[in] x The value, in `[0, n)`. \return `x · R mod n`, `k` limbs.
    [[nodiscard]] constexpr std::vector<limb> from(const integer& x) const
    {
      const integer     shifted {(x << (limb_bits * size())) % modulus_};
      std::vector<limb> out(size(), 0);
      std::ranges::copy(shifted.limbs(), out.begin());
      return out;
    }

    //! \brief The value of a residue. \param[in] x The residue. \return `x · R⁻¹ mod n`.
    [[nodiscard]] constexpr integer value(natural::const_limbs x)
    {
      std::vector<limb> out(size(), 0);
      out[0] = 1;
      mul(out, x, out);
      return integer::from_limbs(out);
    }

    /*!
     * \brief `r = a · b · R⁻¹`: for each limb `b[i]`, `t += a · b[i]`, then `t += m · n` with `m` the multiple that
     *        clears `t`'s low limb, and `t` shifted down a limb; `t < 2n` at the end, so one subtraction at most.
     * \param[out] r   The product; may be `a` or `b`.
     * \param[in]  a,b The factors.
     */
    constexpr void mul(natural::limbs       r,
                       natural::const_limbs a,
                       natural::const_limbs b)
    {
      const std::size_t    k {size()};
      const natural::limbs t {product_};
      std::ranges::fill(t, 0);
      for (std::size_t i {0}; i < k; ++i) {
        limb carry {0};
        for (std::size_t j {0}; j < k; ++j) {
          t[j] = multiply_add(a[j], b[i], t[j], carry);
        }
        t[k]    += carry;
        t[k + 1] = static_cast<limb>(t[k] < carry);
        const limb m {t[0] * inverse_};
        carry = 0;
        (void)multiply_add(m, limbs_[0], t[0], carry);
        for (std::size_t j {1}; j < k; ++j) {
          t[j - 1] = multiply_add(m, limbs_[j], t[j], carry);
        }
        t[k - 1] = t[k] + carry;
        t[k]     = t[k + 1] + static_cast<limb>(t[k - 1] < carry);
      }
      if (t[k] != 0 || natural::compare_same_size(t.first(k), limbs_) >= 0) {
        (void)natural::sub_n(r, t.first(k), limbs_);
      }
      else {
        std::ranges::copy(t.first(k), r.begin());
      }
    }

    //! \brief `r = a²`. \param[out] r The square; may be `a`. \param[in] a The residue.
    constexpr void sqr(natural::limbs       r,
                       natural::const_limbs a)
    {
      mul(r, a, a);
    }

    //! \brief `r = a + b`. \param[out] r The sum; may be `a` or `b`. \param[in] a,b The addends.
    constexpr void add(natural::limbs       r,
                       natural::const_limbs a,
                       natural::const_limbs b) const noexcept
    {
      const limb carry {natural::add_n(r, a, b)};
      if (carry != 0 || natural::compare_same_size(r, limbs_) >= 0) {
        (void)natural::sub_n(r, r, limbs_);
      }
    }

    //! \brief `r = a − b`. \param[out] r The difference; may be `a` or `b`. \param[in] a,b The operands.
    constexpr void sub(natural::limbs       r,
                       natural::const_limbs a,
                       natural::const_limbs b) const noexcept
    {
      if (natural::sub_n(r, a, b) != 0) {
        (void)natural::add_n(r, r, limbs_);
      }
    }

    //! \brief `r = r / 2`, as `r` or `r + n` is even. \param[in,out] r The residue.
    constexpr void half(natural::limbs r) const noexcept
    {
      limb carry {0};
      if ((r[0] & 1U) != 0) {
        carry = natural::add_n(r, r, limbs_);
      }
      (void)natural::rshift(r, r, 1U);
      r.back() |= carry << (limb_bits - 1);
    }

    //! \brief Whether a residue is zero. \param[in] x The residue. \return Whether every limb is.
    [[nodiscard]] static constexpr bool is_zero(natural::const_limbs x) noexcept
    {
      return std::ranges::all_of(x, [](limb word) { return word == 0; });
    }

  private:

    //! \brief `x · y + z + carry`, which fits two limbs: the low limb returned, the high one into `carry`.
    //! \param[in] x,y,z The operands. \param[in,out] carry The carry in and out. \return The low limb.
    [[nodiscard]] static constexpr limb multiply_add(limb  x,
                                                     limb  y,
                                                     limb  z,
                                                     limb& carry) noexcept
    {
#if defined(__SIZEOF_INT128__)
      const auto sum {(static_cast<algebraical::detail::uint128>(x) * y) + z + carry};
      carry = static_cast<limb>(sum >> limb_bits);
      return static_cast<limb>(sum);
#else
      const double_limb product {mul_wide(x, y)};
      limb              low     {product.low + z};
      limb              high    {product.high + static_cast<limb>(low < z)};
      low  += carry;
      high += static_cast<limb>(low < carry);
      carry = high;
      return low;
#endif
    }

    //! \brief `−n⁻¹ mod 2^64` by Newton's iteration, each step doubling the correct low bits (three from `n · n ≡
    //!        1 mod 8`). \param[in] n0 The modulus' low limb, odd. \return The negated inverse.
    [[nodiscard]] static constexpr limb negated_inverse(limb n0) noexcept
    {
      limb inverse {n0};
      for (int step {0}; step < 5; ++step) {
        inverse *= 2 - (n0 * inverse);
      }
      return 0 - inverse;
    }

    integer           modulus_; //!< `n`.
    std::vector<limb> limbs_;   //!< The limbs of `n`.
    limb              inverse_; //!< `−n⁻¹ mod 2^64`.
    std::vector<limb> product_; //!< Scratch: the running product, `k + 2` limbs.
  };

  /*!
   * \brief The arithmetic modulo `n` on integers, a product then a division: \ref
   *        algebraical::detail::montgomery_ring's interface, for the moduli past its quadratic product's reach.
   */
  struct division_ring
  {
    using residue = integer; //!< A residue, in `[0, n)`.

    integer modulus;         //!< `n`.

    //! \brief The residue of `x`. \param[in] x The value, in `[0, n)`. \return It.
    [[nodiscard]] static constexpr integer from(const integer& x)
    {
      return x;
    }

    //! \brief `r = a · b`. \param[out] r The product. \param[in] a,b The factors.
    constexpr void mul(integer&       r,
                       const integer& a,
                       const integer& b) const
    {
      r = (a * b) % modulus;
    }

    //! \brief `r = a²`. \param[out] r The square. \param[in] a The residue.
    constexpr void sqr(integer&       r,
                       const integer& a) const
    {
      r = (a * a) % modulus;
    }

    //! \brief `r = a + b`. \param[out] r The sum. \param[in] a,b The addends.
    constexpr void add(integer&       r,
                       const integer& a,
                       const integer& b) const
    {
      r = a + b;
      if (r >= modulus) {
        r -= modulus;
      }
    }

    //! \brief `r = a − b`. \param[out] r The difference. \param[in] a,b The operands.
    constexpr void sub(integer&       r,
                       const integer& a,
                       const integer& b) const
    {
      r = a - b;
      if (r.is_negative()) {
        r += modulus;
      }
    }

    //! \brief `r = r / 2`. \param[in,out] r The residue.
    constexpr void half(integer& r) const
    {
      if (r.is_odd()) {
        r += modulus;
      }
      r >>= 1;
    }

    //! \brief Whether a residue is zero. \param[in] x The residue. \return Whether it is.
    [[nodiscard]] static constexpr bool is_zero(const integer& x) noexcept
    {
      return x.is_zero();
    }
  };
} // namespace algebraical::detail

#endif // ALGEBRAICAL_INTEGER_MONTGOMERY_HPP
