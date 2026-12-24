/*!
 * \file algebraical/real/complex.hpp
 * \brief Complex balls (\ref algebraical::real::complex_ball), each a rectangle of two real \ref algebraical::real::ball
 *        "balls", the real part's and the imaginary part's, carried through the four operations.
 *
 * A complex ball `[a ± r] + [b ± s] i` stands for every complex number whose real part lies in the first ball and whose
 * imaginary part lies in the second. Each operation is written with the real balls' operations, so its result holds
 * the image of every pair of points of its operands, as theirs do: `(a + bi)(c + di) = (ac − bd) + (ad + bc) i`, and
 * the quotient multiplies by the conjugate and divides by `c² + d²`, indeterminate when that ball holds 0.
 */
#ifndef ALGEBRAICAL_REAL_COMPLEX_HPP
#define ALGEBRAICAL_REAL_COMPLEX_HPP

#include <cstddef>
#include <string>
#include <utility>

#include "ball.hpp"
#include "value.hpp"

namespace algebraical::real {

  //! \brief A complex ball: a real ball for the real part and one for the imaginary part.
  class complex_ball
  {
  public:

    //! \brief Exactly 0.
    constexpr complex_ball() = default;

    //! \brief A real ball, its imaginary part exactly 0. \param[in] real The real part.
    constexpr explicit complex_ball(ball real)
      : real_ {std::move(real)}
    {}

    //! \brief From its parts. \param[in] real The real part. \param[in] imaginary The imaginary part.
    constexpr complex_ball(ball real,
                           ball imaginary)
      : real_ {std::move(real)}
        , imaginary_ {std::move(imaginary)}
    {}

    //! \brief The indeterminate complex ball, which holds every value. \param[in] precision Its midpoints' precision.
    //! \return It.
    [[nodiscard]] static constexpr complex_ball indeterminate(std::size_t precision = default_precision)
    {
      return {ball::indeterminate(precision), ball::indeterminate(precision)};
    }

    //! \brief The real part. \return It.
    [[nodiscard]] constexpr const ball& real() const noexcept
    {
      return real_;
    }

    //! \brief The imaginary part. \return It.
    [[nodiscard]] constexpr const ball& imaginary() const noexcept
    {
      return imaginary_;
    }

    //! \brief Whether both parts enclose their values. \return Whether.
    [[nodiscard]] constexpr bool is_finite() const noexcept
    {
      return real_.is_finite() && imaginary_.is_finite();
    }

    //! \brief Whether the imaginary part is exactly 0. \return Whether.
    [[nodiscard]] constexpr bool is_real() const noexcept
    {
      return imaginary_.is_exact() && imaginary_.midpoint().is_zero();
    }

    //! \brief Whether the ball holds a point. \param[in] re,im The point's parts. \return Whether, exactly.
    [[nodiscard]] constexpr bool contains(const bigfloat& re,
                                          const bigfloat& im) const
    {
      return real_.contains(re) && imaginary_.contains(im);
    }

    //! \brief Whether the ball holds another. \param[in] other The other ball. \return Whether, exactly.
    [[nodiscard]] constexpr bool contains(const complex_ball& other) const
    {
      return real_.contains(other.real_) && imaginary_.contains(other.imaginary_);
    }

    //! \brief Whether two complex balls share a value. \param[in] x,y The balls. \return Whether, exactly.
    [[nodiscard]] friend constexpr bool overlaps(const complex_ball& x,
                                                 const complex_ball& y)
    {
      return overlaps(x.real_, y.real_) && overlaps(x.imaginary_, y.imaginary_);
    }

    /*!
     * \brief The text `re + im i` (or `re - im i`), each part as \ref ball::to_string writes it; the real part alone
     *        when the imaginary part is exactly 0.
     * \param[in] digits The significant digits of each part, 0 for those its precision holds. \return It.
     */
    [[nodiscard]] constexpr std::string to_string(std::size_t digits = 0) const
    {
      std::string out {real_.to_string(digits)};
      if (is_real()) {
        return out;
      }
      if (imaginary_.midpoint().is_negative()) {
        out += " - ";
        out += (-imaginary_).to_string(digits);
      }
      else {
        out += " + ";
        out += imaginary_.to_string(digits);
      }
      out += "i";
      return out;
    }

    //! \brief The ball with its sign changed, exactly. \param[in] x The ball. \return `−x`.
    [[nodiscard]] friend constexpr complex_ball operator-(const complex_ball& x)
    {
      return {-x.real_, -x.imaginary_};
    }

    //! \brief The conjugate, exactly. \param[in] x The ball. \return `x̄`.
    [[nodiscard]] friend constexpr complex_ball conj(const complex_ball& x)
    {
      return {x.real_, -x.imaginary_};
    }

    //! \brief The sum. \param[in] x,y The terms. \param[in] precision The precision. \return It.
    [[nodiscard]] friend constexpr complex_ball add(const complex_ball& x,
                                                    const complex_ball& y,
                                                    std::size_t         precision)
    {
      return {add(x.real_, y.real_, precision), add(x.imaginary_, y.imaginary_, precision)};
    }

    //! \brief The difference. \param[in] x,y The terms. \param[in] precision The precision. \return It.
    [[nodiscard]] friend constexpr complex_ball sub(const complex_ball& x,
                                                    const complex_ball& y,
                                                    std::size_t         precision)
    {
      return {sub(x.real_, y.real_, precision), sub(x.imaginary_, y.imaginary_, precision)};
    }

    //! \brief The product, `(ac − bd) + (ad + bc) i`. \param[in] x,y The factors. \param[in] precision The precision.
    //! \return It.
    [[nodiscard]] friend constexpr complex_ball mul(const complex_ball& x,
                                                    const complex_ball& y,
                                                    std::size_t         precision)
    {
      const std::size_t inner {precision + guard};
      return {sub(mul(x.real_, y.real_, inner), mul(x.imaginary_, y.imaginary_, inner), precision),
              add(mul(x.real_, y.imaginary_, inner), mul(x.imaginary_, y.real_, inner), precision)};
    }

    /*!
     * \brief The quotient, `x ȳ / (c² + d²)`: indeterminate when the divisor's ball holds 0.
     * \param[in] x,y The dividend and the divisor. \param[in] precision The precision. \return It.
     */
    [[nodiscard]] friend constexpr complex_ball div(const complex_ball& x,
                                                    const complex_ball& y,
                                                    std::size_t         precision)
    {
      const std::size_t  inner {precision + guard};
      const ball         norm  {add(mul(y.real_, y.real_, inner), mul(y.imaginary_, y.imaginary_, inner), inner)};
      const complex_ball top   {mul(x, conj(y), inner)};
      return {div(top.real_, norm, precision), div(top.imaginary_, norm, precision)};
    }

  private:

    //! \brief The guard bits of the products and sums inside an operation.
    static constexpr std::size_t guard {16};
    ball                         real_;      //!< The real part.
    ball                         imaginary_; //!< The imaginary part.
  };

  namespace detail {
    /*!
     * \brief An upper bound of `|z|` over a complex ball, `√(x² + y²)` of the parts' largest magnitudes, rounded
     *        upward at the radius's precision.
     * \param[in] z The ball, finite. \return It.
     */
    [[nodiscard]] constexpr bigfloat largest_modulus(const complex_ball& z)
    {
      const bigfloat x {largest_magnitude(z.real())};
      const bigfloat y {largest_magnitude(z.imaginary())};
      return sqrt(up_add(up_mul(x, x), up_mul(y, y)), radius_precision, rounding_mode::toward_positive);
    }
  } // namespace detail
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_COMPLEX_HPP
