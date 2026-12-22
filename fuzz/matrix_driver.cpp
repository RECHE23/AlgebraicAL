// The matrix layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/matrix.py to compare with SymPy and with its own references.
//
// The ring is `Z`, `Q` or a modulus `n` (the residues modulo n). A matrix is `mxn:` and its entries row by row,
// separated by commas (`2x2:1,2,3,4`; `0x3:` is empty); a rational is `a/b`; a residue is written as its representative
// in [0, n). An exception thrown by the library prints `error:` and its type (`domain`, `argument`); a line that does
// not parse prints `parse-error`.
//
//   add R A B | sub R A B | mul R A B     the sum | the difference | the product
//   transpose R A | trace R A             the transpose | the trace
//   det R A | rank R A                    the determinant | the rank (Z by Bareiss's elimination; Q and residues by
//                                         Gauss's)
//   rref R A                              the reduced row echelon form ; its pivot columns, separated by commas, or `-`
//                                         when there is none (Q and residues)
//   kernel R A | inv R A | solve R A B    the kernel's basis as columns | the inverse | X with A · X = B (Q and
//                                         residues)
//   charpoly R A                          det(x·I − A), its coefficients from the constant up, separated by commas
//   hnf Z A                               the Hermite normal form ; the unimodular U with U · A = H
//   smith Z A                             the Smith normal form
//   lll Z A d                             the basis reduced with δ = d (a rational) ; the unimodular U with U · A = it
//   lllf Z A d                            as lll, with the floating-point pass first (a reduced basis, not the textbook's)
#include <cstddef>
#include <exception>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/matrix/matrix.hpp>

namespace {
  using algebraical::integer;
  using algebraical::matrix;
  using algebraical::rational;
  using algebraical::zmod;

  // The fields of a text, split at a separator, empty ones dropped.
  std::vector<std::string> split(const std::string& line,
                                 char               separator)
  {
    std::vector<std::string> fields;
    std::string              field;
    std::istringstream       in {line};
    while (std::getline(in, field, separator)) {
      if (!field.empty()) {
        fields.push_back(field);
      }
    }
    return fields;
  }

  // The three rings, each with its context, parsing and printing of an entry.
  struct integers
  {
    using type = integer;

    algebraical::no_context context;

    [[nodiscard]] integer parse(const std::string& text) const
    {
      return integer {text};
    }

    [[nodiscard]] static std::string print(const integer& c)
    {
      return c.to_string();
    }
  };
  struct rationals
  {
    using type = rational;

    algebraical::no_context context;

    [[nodiscard]] rational parse(const std::string& text) const
    {
      return rational {text};
    }

    [[nodiscard]] static std::string print(const rational& c)
    {
      return c.to_string();
    }
  };
  struct residues
  {
    using type = zmod;

    integer context;

    [[nodiscard]] zmod parse(const std::string& text) const
    {
      return zmod {integer {text}, context};
    }

    [[nodiscard]] static std::string print(const zmod& c)
    {
      return c.value().to_string();
    }
  };

  template <class Ring>
  matrix<typename Ring::type> parse(const Ring&        ring,
                                    const std::string& text)
  {
    const std::size_t        colon {text.find(':')};
    const std::size_t        times {text.find('x')};
    if (colon == std::string::npos || times == std::string::npos || times > colon) {
      throw std::invalid_argument {"shape"};
    }
    const auto                       rows    {static_cast<std::size_t>(std::stoull(text.substr(0, times)))};
    const auto                       columns {static_cast<std::size_t>(std::stoull(text.substr(times + 1, colon - times - 1)))};
    std::vector<typename Ring::type> entries;
    for (const std::string& c : split(text.substr(colon + 1), ',')) {
      entries.push_back(ring.parse(c));
    }
    return matrix<typename Ring::type> {rows, columns, std::move(entries), ring.context};
  }

  template <class Ring>
  std::string print(const matrix<typename Ring::type>& a)
  {
    std::string out {std::to_string(a.rows()) + "x" + std::to_string(a.columns()) + ":"};
    for (std::size_t k {0}; k < a.entries().size(); ++k) {
      out += (k == 0 ? "" : ",") + Ring::print(a.entries()[k]);
    }
    return out;
  }

  template <class Ring>
  std::string answer(const Ring&                     ring,
                     const std::vector<std::string>& f)
  {
    using R = typename Ring::type;
    const std::string& op {f.at(0)};
    const matrix<R>    a  {parse(ring, f.at(2))};
    if (op == "transpose") {
      return print<Ring>(a.transpose());
    }
    if (op == "trace") {
      return Ring::print(trace(a));
    }
    if (op == "det") {
      return Ring::print(determinant(a));
    }
    if (op == "rank") {
      return std::to_string(rank(a));
    }
    if (op == "charpoly") {
      const algebraical::polynomial<R> p {characteristic_polynomial(a)};
      std::string                      out;
      for (const R& c : p.coefficients()) {
        out += (out.empty() ? "" : ",") + Ring::print(c);
      }
      return out;
    }
    if constexpr (algebraical::field<R>) {
      if (op == "rref") {
        const algebraical::row_echelon<R> form {rref(a)};
        std::string                       pivots;
        for (const std::size_t c : form.pivots) {
          pivots += (pivots.empty() ? "" : ",") + std::to_string(c);
        }
        return print<Ring>(form.reduced) + " ; " + (pivots.empty() ? std::string {"-"} : pivots);
      }
      if (op == "kernel") {
        return print<Ring>(kernel(a));
      }
      if (op == "inv") {
        return print<Ring>(inverse(a));
      }
    }
    const matrix<R> b {parse(ring, f.at(3))};
    if (op == "add") {
      return print<Ring>(a + b);
    }
    if (op == "sub") {
      return print<Ring>(a - b);
    }
    if (op == "mul") {
      return print<Ring>(a * b);
    }
    if constexpr (algebraical::field<R>) {
      if (op == "solve") {
        return print<Ring>(solve(a, b));
      }
    }
    throw std::logic_error {"unknown operation"};
  }

  std::string answer(const std::vector<std::string>& f)
  {
    const std::string& ring {f.at(1)};
    if (f.at(0) == "hnf" || f.at(0) == "smith" || f.at(0) == "lll" || f.at(0) == "lllf") {
      const matrix<integer> a {parse(integers {}, f.at(2))};
      if (f.at(0) == "smith") {
        return print<integers>(smith_form(a));
      }
      if (f.at(0) == "lllf") {
        const algebraical::unimodular_reduction out {lll_floating_with_transform(a, rational {f.at(3)})};
        return print<integers>(out.form) + " ; " + print<integers>(out.transform);
      }
      const algebraical::unimodular_reduction out {f.at(0) == "hnf" ? hermite_with_transform(a) :
                                                                      lll_with_transform(a, rational {f.at(3)})};
      return print<integers>(out.form) + " ; " + print<integers>(out.transform);
    }
    if (ring == "Z") {
      return answer(integers {}, f);
    }
    if (ring == "Q") {
      return answer(rationals {}, f);
    }
    return answer(residues {integer {ring}}, f);
  }
} // namespace

int main()
{
  std::ios::sync_with_stdio(false);
  std::string line;
  while (std::getline(std::cin, line)) {
    const std::vector<std::string> fields {split(line, ' ')};
    if (fields.empty()) {
      continue;
    }
    try {
      std::cout << answer(fields) << '\n';
    } catch (const std::domain_error&) {
      std::cout << "error: domain\n";
    } catch (const std::invalid_argument&) {
      std::cout << "error: argument\n";
    } catch (const std::exception&) {
      std::cout << "parse-error\n";
    }
  }
  return 0;
}
