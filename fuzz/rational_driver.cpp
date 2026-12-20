// The rational layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/rational.py to compare with CPython's fractions.Fraction.
//
// Operands and results are written as `a` or `a/b` in base 10 (`b` positive); the fields of an answer are separated
// by blanks. An exception thrown by the library prints `error:` and its type (`domain`, `length`); a line that does
// not parse prints `parse-error`.
//
//   add x y | sub x y | mul x y | div x y         x + y | x - y | x · y | x / y
//   cmp x y                                       -1, 0 or 1
//   pow x k                                       x^k, k a signed decimal
//   round x                                       floor ceil trunc round (ties to even)
//   double x                                      the nearest double, as C's "%a"
//   fromdouble h                                  the exact value of the double written in hexadecimal ("%a")
//   parse text                                    the value of the text (fraction or decimal notation)
//   radix x base                                  x written in the base (2 to 36), then read back
//   cf x                                          the continued fraction's terms, then the value they give back
//   limit x n                                     the best approximation with a denominator at most n
//   simplest x y                                  the simplest rational of [x, y]
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <algebraical/rational/rational.hpp>

namespace {
  using algebraical::integer;
  using algebraical::rational;

  // The fields of a line, split at blanks.
  std::vector<std::string> split(const std::string& line)
  {
    std::istringstream       in {line};
    std::vector<std::string> fields;
    std::string              field;
    while (in >> field) {
      fields.push_back(field);
    }
    return fields;
  }

  std::int64_t signed_count(const std::string& text)
  {
    std::int64_t value  {0};
    const auto   result {std::from_chars(text.data(), text.data() + text.size(), value)};
    if (result.ec != std::errc {} || result.ptr != text.data() + text.size()) {
      throw std::invalid_argument {"not a count"};
    }
    return value;
  }

  std::string hex_double(double x)
  {
    std::array<char, 64> buffer {};
    const int            length {std::snprintf(buffer.data(), buffer.size(), "%a", x)};
    return std::string(buffer.data(), static_cast<std::size_t>(length));
  }

  std::string answer(const std::vector<std::string>& f)
  {
    const std::string& op {f.at(0)};
    if (op == "parse") {
      return rational {f.at(1)}.to_string();
    }
    if (op == "fromdouble") {
      // Python's float.hex form, "-0x1.8p+1": from_chars takes neither the prefix nor, before it, the sign.
      std::string       digits   {f.at(1)};
      const bool        negative {!digits.empty() && digits[0] == '-'};
      const std::size_t prefix   {negative ? 1U : 0U};
      if (digits.compare(prefix, 2, "0x") != 0) {
        throw std::invalid_argument {"not a double"};
      }
      digits.erase(0, prefix + 2);
      double     x      {0.0};
      const auto result {std::from_chars(digits.data(), digits.data() + digits.size(), x, std::chars_format::hex)};
      if (result.ec != std::errc {} || result.ptr != digits.data() + digits.size()) {
        throw std::invalid_argument {"not a double"};
      }
      return rational::from_double(negative ? -x : x).to_string();
    }
    const rational x {f.at(1)};
    if (op == "double") {
      return hex_double(x.to_double());
    }
    if (op == "round") {
      return algebraical::floor(x).to_string() + " " + algebraical::ceil(x).to_string() + " "
             + algebraical::trunc(x).to_string() + " " + algebraical::round(x).to_string();
    }
    if (op == "cf") {
      const std::vector<integer> terms {algebraical::continued_fraction(x)};
      std::string                out;
      for (const integer& t : terms) {
        out += t.to_string() + " ";
      }
      return out + algebraical::from_continued_fraction(terms).to_string();
    }
    if (op == "pow") {
      return algebraical::pow(x, signed_count(f.at(2))).to_string();
    }
    if (op == "radix") {
      const auto        base {static_cast<unsigned>(signed_count(f.at(2)))};
      const std::string text {x.to_string(base)};
      return text + " " + rational {text, base}.to_string();
    }
    if (op == "limit") {
      return algebraical::limit_denominator(x, integer {f.at(2)}).to_string();
    }
    const rational y {f.at(2)};
    if (op == "add") {
      return (x + y).to_string();
    }
    if (op == "sub") {
      return (x - y).to_string();
    }
    if (op == "mul") {
      return (x * y).to_string();
    }
    if (op == "div") {
      return (x / y).to_string();
    }
    if (op == "cmp") {
      const auto order {x <=> y};
      if (order == 0) {
        return "0";
      }
      return order < 0 ? "-1" : "1";
    }
    if (op == "simplest") {
      return algebraical::simplest_between(x, y).to_string();
    }
    throw std::invalid_argument {"unknown operation"};
  }
} // namespace

int main()
{
  std::ios::sync_with_stdio(false);
  std::string line;
  while (std::getline(std::cin, line)) {
    const std::vector<std::string> fields {split(line)};
    if (fields.empty()) {
      continue;
    }
    try {
      std::cout << answer(fields) << '\n';
    } catch (const std::domain_error&) {
      std::cout << "error: domain\n";
    } catch (const std::length_error&) {
      std::cout << "error: length\n";
    } catch (const std::invalid_argument&) {
      std::cout << "parse-error\n";
    } catch (const std::exception&) {
      std::cout << "error: other\n";
    }
  }
  return 0;
}
