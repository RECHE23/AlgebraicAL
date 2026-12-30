// The polynomial layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/poly.py to compare with SymPy and with its own references.
//
// The ring is `Z`, `Q` or a modulus `n` (the residues modulo n). A polynomial is its coefficients from the constant
// up, separated by commas (`1,-2,0,3` is 3x³ − 2x + 1; `0` is zero); a rational is `a/b`; a residue is written as its
// representative in [0, n). An answer of several polynomials separates them with ` ; `. An exception thrown by the
// library prints `error:` and its type (`domain`, `length`); a line that does not parse prints `parse-error`.
//
//   add R a b | sub R a b | mul R a b           the sum | the difference | the product
//   divrem R a b                                the quotient ; the remainder (Q and residues)
//   pdivrem R a b                               the pseudo-quotient ; the pseudo-remainder
//   gcd R a b                                   the GCD
//   gcdext R a b                                g ; s ; t with s·a + t·b = g (Q and residues)
//   res R a b | disc R a                        the resultant | the discriminant
//   deriv R a | compose R a b | eval R a x      a′ | a(b) | a(x)
//   content R a                                 the content ; the primitive part (Z and Q)
//   sqf R a | factor R a                        the unit ; each factor^multiplicity, in the library's order (Z, Q and
//                                               prime moduli): the square-free decomposition | the irreducible factors
//   irred R a                                   1 when a is irreducible, 0 otherwise (prime moduli)
//   roots R a                                   each root^multiplicity, separated by ` ; `, increasing; `none` when
//                                               there is none (rational roots over Z and Q, roots over a prime field)
//   realroots R a                               each isolating interval as lower,upper^multiplicity, separated by
//                                               ` ; `, increasing; `none` when there is none (Z and Q)
//   realballs R a P                             each root's ball of P bits as midpoint,radius^multiplicity (both
//                                               rationals), increasing; `none` when there is none (Z and Q)
//   complexroots R a P                          each complex root's balls of P bits as re,re_radius,im,im_radius^
//                                               multiplicity (rationals), separated by ` ; ` (Z and Q)
//   mmul R O n a b                              the product of two polynomials in n variables in the monomial order O
//                                               (lex, grlex or grevlex); a polynomial is its terms e1.e2…en:c
//                                               separated by `|` (`0` for zero), and the product is printed so, its
//                                               terms in the order, the greatest first
//   mdiv R O n a b                              the exact quotient a / b so (`none` when b does not divide a)
//   mgcd R O n a b                              their GCD so (Z, Q or a prime)
//   mgb R O n f1;f2;…                           the reduced Gröbner basis of the polynomials (Q or a prime), its
//                                               elements so, separated by ` ; ` (`none` for the zero ideal)
//   mgbcmp R O n f1;f2;…                        `agree` when groebner_basis (F4, the multimodular method, FGLM)
//                                               and Buchberger's algorithm alone give the same reduced basis, else
//                                               `differ: ` and both, separated by ` | `
//   mfactor R O n a                             the factorisation over R (Z, Q or a prime): the unit, then each irreducible
//                                               factor so with ^multiplicity, separated by ` ; `
//   alg O a i b j                               real algebraic numbers: α the i-th distinct real root of the integer
//                                               polynomial a (from 0, increasing), β b's j-th; O is add, sub, mul or
//                                               div (the minimal polynomial of α O β ; its ball of 200 bits as
//                                               midpoint,radius), or cmp (−1, 0 or 1)
//   alg O a i k                                 α as above to the power k (O pow, k an integer) or its real k-th root
//                                               (O root, k positive), answered as add is
//   calg O a i b j                              complex algebraic numbers: α the i-th complex root of a (by index), β
//                                               b's j-th (b an integer k for pow); O is add, sub, mul, div, pow, conj,
//                                               re, im or eq: the result's minimal polynomial ; its ball (re ; im, each
//                                               midpoint,radius, 200 bits; 1 or 0 for eq) | α's ball | β's ball
#include <concepts>
#include <cstddef>
#include <exception>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;

  // The fields of a line, split at blanks.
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

  // The three rings, each with its context, parsing and printing of a coefficient.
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
  polynomial<typename Ring::type> parse(const Ring&        ring,
                                        const std::string& text)
  {
    std::vector<typename Ring::type> coefficients;
    for (const std::string& c : split(text, ',')) {
      coefficients.push_back(ring.parse(c));
    }
    return polynomial<typename Ring::type> {std::move(coefficients), ring.context};
  }

  template <class Ring>
  std::string print(const polynomial<typename Ring::type>& p)
  {
    if (p.is_zero()) {
      return "0";
    }
    std::string out;
    for (const typename Ring::type& c : p.coefficients()) {
      out += Ring::print(c) + ",";
    }
    out.pop_back();
    return out;
  }

  std::string print_root(const rational& r)
  {
    return r.to_string();
  }

  std::string print_root(const zmod& r)
  {
    return r.value().to_string();
  }

  template <class Ring>
  std::string print(const algebraical::polynomial_factorization<typename Ring::type>& f)
  {
    std::string out {Ring::print(f.unit)};
    for (const algebraical::polynomial_factor<typename Ring::type>& part : f.factors) {
      out += " ; " + print<Ring>(part.factor) + "^" + std::to_string(part.multiplicity);
    }
    return out;
  }

  template <class Ring>
  std::string answer(const Ring&                     ring,
                     const std::vector<std::string>& f)
  {
    using R = typename Ring::type;
    const std::string&   op {f.at(0)};
    const polynomial<R>  a  {parse(ring, f.at(2))};
    if (op == "deriv") {
      return print<Ring>(derivative(a));
    }
    if (op == "disc") {
      if constexpr (std::same_as<R, integer> || algebraical::field<R>) {
        return Ring::print(discriminant(a));
      }
    }
    if (op == "content") {
      if constexpr (std::same_as<R, integer> || std::same_as<R, rational>) {
        return Ring::print(content(a)) + " ; " + print<Ring>(primitive_part(a));
      }
    }
    if (op == "sqf") {
      return print<Ring>(square_free_decomposition(a));
    }
    if (op == "factor") {
      return print<Ring>(factor(a));
    }
    if (op == "roots") {
      std::string out;
      for (const auto& root : roots(a)) {
        out += (out.empty() ? "" : " ; ") + print_root(root.value) + "^" + std::to_string(root.multiplicity);
      }
      return out.empty() ? std::string {"none"} : out;
    }
    if constexpr (!std::same_as<R, zmod>) {
      if (op == "realroots") {
        std::string out;
        for (const auto& root : real_root_intervals(a)) {
          out += (out.empty() ? "" : " ; ") + root.lower.to_string() + "," + root.upper.to_string() + "^" +
                 std::to_string(root.multiplicity);
        }
        return out.empty() ? std::string {"none"} : out;
      }
      if (op == "realballs") {
        std::string out;
        for (const auto& root : real_roots(a, std::stoul(f.at(3)))) {
          out += (out.empty() ? "" : " ; ") + root.value.midpoint().to_rational().to_string() + "," +
                 root.value.radius().to_rational().to_string() + "^" + std::to_string(root.multiplicity);
        }
        return out.empty() ? std::string {"none"} : out;
      }
      if (op == "complexroots") {
        std::string out;
        for (const auto& root : complex_roots(a, std::stoul(f.at(3)))) {
          const auto& re {root.value.real()};
          const auto& im {root.value.imaginary()};
          out += (out.empty() ? "" : " ; ") + re.midpoint().to_rational().to_string() + "," +
                 re.radius().to_rational().to_string() + "," + im.midpoint().to_rational().to_string() + "," +
                 im.radius().to_rational().to_string() + "^" + std::to_string(root.multiplicity);
        }
        return out.empty() ? std::string {"none"} : out;
      }
    }
    if (op == "irred") {
      if constexpr (std::same_as<R, zmod>) {
        return is_irreducible(a) ? "1" : "0";
      }
    }
    if (op == "eval") {
      return Ring::print(a(ring.parse(f.at(3))));
    }
    const polynomial<R> b {parse(ring, f.at(3))};
    if (op == "add") {
      return print<Ring>(a + b);
    }
    if (op == "sub") {
      return print<Ring>(a - b);
    }
    if (op == "mul") {
      return print<Ring>(a * b);
    }
    if (op == "compose") {
      return print<Ring>(compose(a, b));
    }
    if (op == "pdivrem") {
      const algebraical::polynomial_division<R> out {pseudo_div_rem(a, b)};
      return print<Ring>(out.quotient) + " ; " + print<Ring>(out.remainder);
    }
    if (op == "gcd") {
      return print<Ring>(gcd(a, b));
    }
    if (op == "res") {
      return Ring::print(resultant(a, b));
    }
    if constexpr (algebraical::field<R>) {
      if (op == "divrem") {
        const algebraical::polynomial_division<R> out {div_rem(a, b)};
        return print<Ring>(out.quotient) + " ; " + print<Ring>(out.remainder);
      }
      if (op == "gcdext") {
        const algebraical::polynomial_bezout<R> out {gcdext(a, b)};
        return print<Ring>(out.gcd) + " ; " + print<Ring>(out.s) + " ; " + print<Ring>(out.t);
      }
    }
    throw std::invalid_argument {"unknown operation"};
  }

  // The alg operation: two real algebraic numbers and their sum, difference, product, quotient or order; or one's
  // integer power or real root.
  std::string algebraic(const std::vector<std::string>& f)
  {
    using algebraical::real_algebraic;
    const integers       ring {};
    const real_algebraic x    {real_algebraic::roots(parse(ring, f.at(2))).at(std::stoul(f.at(3)))};
    const std::string&   op   {f.at(1)};
    const auto           ball = [](const real_algebraic& out) {
                                  const algebraical::real::ball b {out.to_ball(200)};
                                  return print<integers>(out.minimal_polynomial()) + " ; " +
                                         b.midpoint().to_rational().to_string() + "," + b.radius().to_rational().to_string();
                                };
    if (op == "pow") {
      return ball(pow(x, static_cast<std::int64_t>(std::stoll(f.at(4)))));
    }
    if (op == "root") {
      return ball(root(x, static_cast<std::uint64_t>(std::stoull(f.at(4)))));
    }
    const real_algebraic y {real_algebraic::roots(parse(ring, f.at(4))).at(std::stoul(f.at(5)))};
    if (op == "cmp") {
      const auto order {x <=> y};
      return order < 0 ? "-1" : (order > 0 ? "1" : "0");
    }
    real_algebraic out {};
    if (op == "add") {
      out = x + y;
    }
    else if (op == "sub") {
      out = x - y;
    }
    else if (op == "mul") {
      out = x * y;
    }
    else if (op == "div") {
      out = x / y;
    }
    else {
      throw std::invalid_argument {"unknown operation"};
    }
    return ball(out);
  }

  // The calg operation: complex algebraic numbers, their operations and parts, with the operands' balls so that the
  // checker can tell which roots they are.
  std::string complex_algebraic_op(const std::vector<std::string>& f)
  {
    using algebraical::complex_algebraic;
    const integers          ring {};
    const complex_algebraic x    {complex_algebraic::roots(parse(ring, f.at(2))).at(std::stoul(f.at(3)))};
    const std::string&      op   {f.at(1)};
    const auto              ball = [](const complex_algebraic& z) {
                                     const algebraical::real::complex_ball b {z.to_ball(200)};
                                     return b.real().midpoint().to_rational().to_string() + "," +
                                            b.real().radius().to_rational().to_string() + " ; " +
                                            b.imaginary().midpoint().to_rational().to_string() + "," +
                                            b.imaginary().radius().to_rational().to_string();
                                   };
    const auto              answer = [&](const complex_algebraic& z) {
                                       return print<integers>(z.minimal_polynomial()) + " ; " + ball(z);
                                     };
    if (op == "pow") {
      std::string out;
      try {
        out = answer(pow(x, static_cast<std::int64_t>(std::stoll(f.at(4)))));
      } catch (const std::domain_error&) {
        out = "error: domain";
      }
      return out + " | " + ball(x);
    }
    if (op == "conj") {
      return answer(conj(x)) + " | " + ball(x);
    }
    if (op == "re") {
      return answer(complex_algebraic {x.real()}) + " | " + ball(x);
    }
    if (op == "im") {
      return answer(complex_algebraic {x.imaginary()}) + " | " + ball(x);
    }
    const complex_algebraic y {complex_algebraic::roots(parse(ring, f.at(4))).at(std::stoul(f.at(5)))};
    std::string             out;
    if (op == "eq") {
      out = x == y ? "1" : "0";
    }
    else if (op == "add") {
      out = answer(x + y);
    }
    else if (op == "sub") {
      out = answer(x - y);
    }
    else if (op == "mul") {
      out = answer(x * y);
    }
    else if (op == "div") {
      try {
        out = answer(x / y);
      } catch (const std::domain_error&) {
        out = "error: domain";
      }
    }
    else {
      throw std::invalid_argument {"unknown operation"};
    }
    return out + " | " + ball(x) + " | " + ball(y);
  }

  // A multivariate polynomial: its terms e1.e2…en:c separated by `|`, `0` for zero.
  template <class Ring>
  algebraical::mpolynomial<typename Ring::type> parse_mpoly(const Ring&                  ring,
                                                            std::size_t                  variables,
                                                            algebraical::monomial_order  order,
                                                            const std::string&           text)
  {
    std::vector<algebraical::monomial_term<typename Ring::type>> terms;
    if (text != "0") {
      for (const std::string& term : split(text, '|')) {
        const std::vector<std::string> parts {split(term, ':')};
        std::vector<std::uint64_t>     exponents;
        for (const std::string& e : split(parts.at(0), '.')) {
          exponents.push_back(std::stoull(e));
        }
        terms.push_back({.exponents = std::move(exponents), .coefficient = ring.parse(parts.at(1))});
      }
    }
    return algebraical::mpolynomial<typename Ring::type>::from_terms(variables, terms, ring.context, order);
  }

  // A multivariate polynomial in text: its terms e1.e2…en:c separated by `|`, `0` for zero.
  template <class R, class Ring>
  std::string mpoly_text(const algebraical::mpolynomial<R>& p)
  {
    std::string out;
    for (std::size_t k {0}; k < p.term_count(); ++k) {
      std::string monomial;
      for (const std::uint64_t e : p.exponents(k)) {
        monomial += (monomial.empty() ? "" : ".") + std::to_string(e);
      }
      out += (out.empty() ? "" : "|") + monomial + ":" + Ring::print(p.coefficient(k));
    }
    return out.empty() ? std::string {"0"} : out;
  }

  template <class Ring>
  std::string mpoly_op(const Ring&                     ring,
                       const std::vector<std::string>& f)
  {
    algebraical::monomial_order order {algebraical::monomial_order::lex};
    if (f.at(2) == "grlex") {
      order = algebraical::monomial_order::grlex;
    }
    else if (f.at(2) == "grevlex") {
      order = algebraical::monomial_order::grevlex;
    }
    const std::size_t variables {std::stoul(f.at(3))};
    const auto        a         {parse_mpoly(ring, variables, order, f.at(4))};
    const auto        b         {parse_mpoly(ring, variables, order, f.at(5))};
    using R = typename Ring::type;
    if (f.at(0) == "mdiv") {
      const std::optional<algebraical::mpolynomial<R>> q {divide_if_exact(a, b)};
      return q ? mpoly_text<R, Ring>(*q) : std::string {"none"};
    }
    if (f.at(0) == "mgcd") {
      return mpoly_text<R, Ring>(gcd(a, b));
    }
    return mpoly_text<R, Ring>(a * b);
  }

  template <class Ring>
  std::string mfactor_op(const Ring&                     ring,
                         const std::vector<std::string>& f)
  {
    algebraical::monomial_order order {algebraical::monomial_order::lex};
    if (f.at(2) == "grlex") {
      order = algebraical::monomial_order::grlex;
    }
    else if (f.at(2) == "grevlex") {
      order = algebraical::monomial_order::grevlex;
    }
    using R = typename Ring::type;
    const algebraical::mpolynomial_factorization<R> result {factor(parse_mpoly(ring, std::stoul(f.at(3)), order, f.at(4)))};
    std::string                                     out    {Ring::print(result.unit)};
    for (const algebraical::mpolynomial_factor<R>& g : result.factors) {
      out += " ; " + mpoly_text<R, Ring>(g.factor) + "^" + std::to_string(g.multiplicity);
    }
    return out;
  }

  template <class Ring>
  std::string groebner_op(const Ring&                     ring,
                          const std::vector<std::string>& f)
  {
    algebraical::monomial_order order {algebraical::monomial_order::lex};
    if (f.at(2) == "grlex") {
      order = algebraical::monomial_order::grlex;
    }
    else if (f.at(2) == "grevlex") {
      order = algebraical::monomial_order::grevlex;
    }
    const std::size_t                                          variables {std::stoul(f.at(3))};
    std::vector<algebraical::mpolynomial<typename Ring::type>> generators;
    for (const std::string& text : split(f.at(4), ';')) {
      generators.push_back(parse_mpoly(ring, variables, order, text));
    }
    const auto written = [](const std::vector<algebraical::mpolynomial<typename Ring::type>>& basis) {
                           std::string out;
                           for (const auto& g : basis) {
                             out += (out.empty() ? "" : " ; ") + mpoly_text<typename Ring::type, Ring>(g);
                           }
                           return out.empty() ? std::string {"none"} : out;
                         };
    const std::string basis {written(algebraical::groebner_basis<typename Ring::type>(generators))};
    if (f.at(0) == "mgb") {
      return basis;
    }
    const std::string reference {written(algebraical::detail::buchberger_basis<typename Ring::type>(generators))};
    return basis == reference ? std::string {"agree"} : "differ: " + basis + " | " + reference;
  }

  std::string answer(const std::vector<std::string>& f)
  {
    if (f.at(0) == "alg") {
      return algebraic(f);
    }
    if (f.at(0) == "calg") {
      return complex_algebraic_op(f);
    }
    if (f.at(0) == "mfactor") {
      if (f.at(1) == "Q") {
        return mfactor_op(rationals {}, f);
      }
      if (f.at(1) == "Z") {
        return mfactor_op(integers {}, f);
      }
      return mfactor_op(residues {integer {f.at(1)}}, f);
    }
    if (f.at(0) == "mgb" || f.at(0) == "mgbcmp") {
      if (f.at(1) == "Q") {
        return groebner_op(rationals {}, f);
      }
      return groebner_op(residues {integer {f.at(1)}}, f);
    }
    if (f.at(0) == "mmul" || f.at(0) == "mdiv" || f.at(0) == "mgcd") {
      const std::string& name {f.at(1)};
      if (name == "Z") {
        return mpoly_op(integers {}, f);
      }
      if (name == "Q") {
        return mpoly_op(rationals {}, f);
      }
      return mpoly_op(residues {integer {name}}, f);
    }
    const std::string& ring {f.at(1)};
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
