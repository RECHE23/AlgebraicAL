// The real layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/real.py to compare with an exact reference written there and with mpmath.
//
// A value is exact: `m:e` for m · 2^e (m a signed decimal integer), or `nan`, `inf`, `-inf`, `0`, `-0`; one given as
// an operand is taken exactly (at a precision of its mantissa's bits, at least 1). P is a precision in bits, R a
// rounding: `ne` (nearest, ties to even), `na` (ties away), `tz` (toward zero), `tp` (toward +inf), `tn` (toward
// -inf), `az` (away from zero). An exception thrown by the library prints `error:` and its kind (`range`, `domain`,
// `argument`); a line that does not parse prints `parse-error`.
//
//   add P R x y | sub P R x y | mul P R x y | div P R x y     the operation, correctly rounded
//   sqrt P R x | round P R x                                  √x | x rounded to P bits
//   exp P R x | log P R x                                     e^x | ln x, correctly rounded
//   sin P R x | cos P R x | tan P R x | atan P R x            the trigonometric functions, correctly rounded
//   asin P R x | acos P R x | sinh P R x | … | atanh P R x    the inverse and hyperbolic functions, likewise
//   gamma P R x | lgamma P R x | digamma P R x | erf P R x | erfc P R x   the special functions, likewise
//   ball F P m r [n s]                                        F (add, sub, mul, div, sqrt, exp, …, atanh) of the
//                                                             balls [m ± r] and [n ± s]: `mid rad`, or
//                                                             `indeterminate`
//   interval F a b [c d]                                      F (add, sub, mul, div, sqrt, square, abs) of the
//                                                             intervals [a, b] and [c, d], doubles as 16 hex digits
//                                                             of their bits: `lower upper` likewise
//   pi P R | ln2 P R                                          the constants, correctly rounded
//   rat P R n d                                               the rational n/d (integers, d positive)
//   dec P R text                                              decimal text read
//   str P D R x                                               x at precision P, written with D digits (0: enough)
//   todouble x | fromdouble P R bits                          the nearest double | a double, both as 16 hex digits
//   toint R x                                                 x rounded to an integer
//   cmp x y                                                   <, =, >, or u (unordered)
#include <bit>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/real/interval.hpp>
#include <algebraical/real/real.hpp>
#include <algebraical/real/special.hpp>

namespace {
  using algebraical::integer;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  rounding_mode mode_of(const std::string& name)
  {
    if (name == "ne") {
      return rounding_mode::nearest_even;
    }
    if (name == "na") {
      return rounding_mode::nearest_away;
    }
    if (name == "tz") {
      return rounding_mode::toward_zero;
    }
    if (name == "tp") {
      return rounding_mode::toward_positive;
    }
    if (name == "tn") {
      return rounding_mode::toward_negative;
    }
    if (name == "az") {
      return rounding_mode::away_from_zero;
    }
    throw std::runtime_error {"parse"};
  }

  bigfloat value_of(const std::string& text,
                    std::size_t        precision = 0)
  {
    if (text == "nan") {
      return bigfloat::nan();
    }
    if (text == "inf" || text == "-inf") {
      return bigfloat::infinity(text == "-inf");
    }
    if (text == "0" || text == "-0") {
      return bigfloat::zero(text == "-0");
    }
    const std::size_t colon {text.find(':')};
    if (colon == std::string::npos) {
      throw std::runtime_error {"parse"};
    }
    const integer      m {std::string_view {text}.substr(0, colon)};
    const std::int64_t e {std::stoll(text.substr(colon + 1))};
    const std::size_t  p {precision != 0 ? precision : std::max<std::size_t>(1, m.bit_length())};
    return bigfloat::from_parts(m, e, p);
  }

  algebraical::real::ball ball_function(const std::string&             fn,
                                        const algebraical::real::ball& x,
                                        std::size_t                    p)
  {
    namespace real = algebraical::real;
    if (fn == "sqrt") {
      return sqrt(x, p);
    }
    if (fn == "exp") {
      return real::exp(x, p);
    }
    if (fn == "log") {
      return real::log(x, p);
    }
    if (fn == "sin") {
      return real::sin(x, p);
    }
    if (fn == "cos") {
      return real::cos(x, p);
    }
    if (fn == "tan") {
      return real::tan(x, p);
    }
    if (fn == "atan") {
      return real::atan(x, p);
    }
    if (fn == "asin") {
      return real::asin(x, p);
    }
    if (fn == "acos") {
      return real::acos(x, p);
    }
    if (fn == "sinh") {
      return real::sinh(x, p);
    }
    if (fn == "cosh") {
      return real::cosh(x, p);
    }
    if (fn == "tanh") {
      return real::tanh(x, p);
    }
    if (fn == "asinh") {
      return real::asinh(x, p);
    }
    if (fn == "acosh") {
      return real::acosh(x, p);
    }
    if (fn == "gamma") {
      return real::gamma(x, p);
    }
    if (fn == "lgamma") {
      return real::lgamma(x, p);
    }
    if (fn == "digamma") {
      return real::digamma(x, p);
    }
    if (fn == "erf") {
      return real::erf(x, p);
    }
    if (fn == "erfc") {
      return real::erfc(x, p);
    }
    return real::atanh(x, p);
  }

  std::string text_of(const bigfloat& x)
  {
    if (x.is_nan()) {
      return "nan";
    }
    if (x.is_infinite()) {
      return x.is_negative() ? "-inf" : "inf";
    }
    if (x.is_zero()) {
      return x.is_negative() ? "-0" : "0";
    }
    return x.mantissa().to_string() + ":" + std::to_string(x.exponent());
  }

  std::string hex_of(double x)
  {
    std::ostringstream out;
    out << std::hex;
    out.width(16);
    out.fill('0');
    out << std::bit_cast<std::uint64_t>(x);
    return out.str();
  }

  std::string answer(const std::vector<std::string>& f)
  {
    const std::string& op {f.at(0)};
    if (op == "add" || op == "sub" || op == "mul" || op == "div") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      const bigfloat      y {value_of(f.at(4))};
      if (op == "add") {
        return text_of(add(x, y, p, r));
      }
      if (op == "sub") {
        return text_of(sub(x, y, p, r));
      }
      return text_of(op == "mul" ? mul(x, y, p, r) : div(x, y, p, r));
    }
    if (op == "sqrt" || op == "round") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      return text_of(op == "sqrt" ? sqrt(x, p, r) : round(x, p, r));
    }
    if (op == "exp" || op == "log") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      return text_of(op == "exp" ? algebraical::real::exp(x, p, r) : algebraical::real::log(x, p, r));
    }
    if (op == "sin" || op == "cos" || op == "tan" || op == "atan") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      if (op == "sin") {
        return text_of(algebraical::real::sin(x, p, r));
      }
      if (op == "cos") {
        return text_of(algebraical::real::cos(x, p, r));
      }
      return text_of(op == "tan" ? algebraical::real::tan(x, p, r) : algebraical::real::atan(x, p, r));
    }
    if (op == "asin" || op == "acos" || op == "sinh" || op == "cosh" || op == "tanh" || op == "asinh" ||
        op == "acosh" || op == "atanh") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      if (op == "asin") {
        return text_of(algebraical::real::asin(x, p, r));
      }
      if (op == "acos") {
        return text_of(algebraical::real::acos(x, p, r));
      }
      if (op == "sinh") {
        return text_of(algebraical::real::sinh(x, p, r));
      }
      if (op == "cosh") {
        return text_of(algebraical::real::cosh(x, p, r));
      }
      if (op == "tanh") {
        return text_of(algebraical::real::tanh(x, p, r));
      }
      if (op == "asinh") {
        return text_of(algebraical::real::asinh(x, p, r));
      }
      return text_of(op == "acosh" ? algebraical::real::acosh(x, p, r) : algebraical::real::atanh(x, p, r));
    }
    if (op == "gamma" || op == "lgamma" || op == "digamma" || op == "erf" || op == "erfc") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      const bigfloat      x {value_of(f.at(3))};
      if (op == "gamma") {
        return text_of(algebraical::real::gamma(x, p, r));
      }
      if (op == "lgamma") {
        return text_of(algebraical::real::lgamma(x, p, r));
      }
      if (op == "digamma") {
        return text_of(algebraical::real::digamma(x, p, r));
      }
      return text_of(op == "erf" ? algebraical::real::erf(x, p, r) : algebraical::real::erfc(x, p, r));
    }
    if (op == "ball") { // ball F P M R [M2 R2]: the ball's midpoint and radius, or "indeterminate"
      using algebraical::real::ball;
      const std::string& fn  {f.at(1)};
      const std::size_t  p   {std::stoul(f.at(2))};
      const ball         x   {value_of(f.at(3)), value_of(f.at(4))};
      ball               out {};
      if (fn == "add" || fn == "sub" || fn == "mul" || fn == "div") {
        const ball y {value_of(f.at(5)), value_of(f.at(6))};
        if (fn == "add") {
          out = add(x, y, p);
        }
        else if (fn == "sub") {
          out = sub(x, y, p);
        }
        else if (fn == "mul") {
          out = mul(x, y, p);
        }
        else {
          out = div(x, y, p);
        }
      }
      else {
        out = ball_function(fn, x, p);
      }
      if (!out.is_finite()) {
        return "indeterminate";
      }
      return text_of(out.midpoint()) + " " + text_of(out.radius());
    }
    if (op == "interval") { // interval F a b [c d]: the bounds' bits
      using algebraical::real::interval;
      const std::string& fn {f.at(1)};
      const auto         bits_of {[](const std::string& hex) { return std::bit_cast<double>(std::stoull(hex, nullptr, 16)); }};
      const auto         hex_of {[](double x) {
                                   std::ostringstream out;
                                   out << std::hex << std::setw(16) << std::setfill('0') << std::bit_cast<std::uint64_t>(x);
                                   return out.str();
                                 }};
      const interval     x   {bits_of(f.at(2)), bits_of(f.at(3))};
      interval           out {};
      if (fn == "sqrt") {
        out = sqrt(x);
      }
      else if (fn == "square") {
        out = square(x);
      }
      else if (fn == "abs") {
        out = abs(x);
      }
      else {
        const interval y {bits_of(f.at(4)), bits_of(f.at(5))};
        if (fn == "add") {
          out = x + y;
        }
        else if (fn == "sub") {
          out = x - y;
        }
        else if (fn == "mul") {
          out = x * y;
        }
        else {
          out = x / y;
        }
      }
      return hex_of(out.lower()) + " " + hex_of(out.upper());
    }
    if (op == "pi" || op == "ln2") {
      const std::size_t   p {std::stoul(f.at(1))};
      const rounding_mode r {mode_of(f.at(2))};
      return text_of(op == "pi" ? algebraical::real::pi(p, r) : algebraical::real::log_two(p, r));
    }
    if (op == "rat") {
      return text_of(bigfloat {algebraical::rational {integer {f.at(3)}, integer {f.at(4)}}, std::stoul(f.at(1)),
                               mode_of(f.at(2))});
    }
    if (op == "dec") {
      return text_of(bigfloat::from_string(f.at(3), std::stoul(f.at(1)), mode_of(f.at(2))));
    }
    if (op == "str") {
      return value_of(f.at(4), std::stoul(f.at(1))).to_string(std::stoul(f.at(2)), mode_of(f.at(3)));
    }
    if (op == "todouble") {
      return hex_of(value_of(f.at(1)).to_double());
    }
    if (op == "fromdouble") {
      return text_of(bigfloat {std::bit_cast<double>(std::stoull(f.at(3), nullptr, 16)), std::stoul(f.at(1)),
                               mode_of(f.at(2))});
    }
    if (op == "toint") {
      return value_of(f.at(2)).to_integer(mode_of(f.at(1))).to_string();
    }
    if (op == "cmp") {
      const auto order {value_of(f.at(1)) <=> value_of(f.at(2))};
      if (order < 0) {
        return "<";
      }
      if (order > 0) {
        return ">";
      }
      return order == 0 ? "=" : "u";
    }
    throw std::runtime_error {"parse"};
  }
} // namespace

int main()
{
  std::string line;
  while (std::getline(std::cin, line)) {
    std::vector<std::string> fields;
    std::istringstream       in {line};
    std::string              field;
    while (in >> field) {
      fields.push_back(field);
    }
    try {
      std::cout << answer(fields) << '\n';
    }
    catch (const std::range_error&) {
      std::cout << "error: range\n";
    }
    catch (const std::domain_error&) {
      std::cout << "error: domain\n";
    }
    catch (const std::invalid_argument&) {
      std::cout << "error: argument\n";
    }
    catch (const std::exception&) {
      std::cout << "parse-error\n";
    }
  }
  return 0;
}
