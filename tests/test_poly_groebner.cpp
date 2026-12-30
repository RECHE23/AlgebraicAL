// Gröbner bases and normal forms: cyclic-4 and katsura-3 over Q, checked by the reduced basis's defining properties
// (monic, no term divisible by another's leading monomial, the generators in the ideal, the basis unique: the same
// from itself and from the generators in reverse), a lex elimination, the zero ideal and the whole ring, a prime field,
// the steps of a reduction (subtract_multiple, take_leading), and the errors.
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <algebraical/field/zmod.hpp>
#include <algebraical/poly/groebner.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::monomial_order;
  using algebraical::mpolynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using Q = mpolynomial<rational>;

  // A count the compiler cannot fold, so that the constant-evaluable calls below run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  template <class R>
  std::vector<mpolynomial<R>> cyclic(std::size_t                                  n,
                                     const typename mpolynomial<R>::context_type& context,
                                     monomial_order                               order)
  {
    std::vector<mpolynomial<R>> x;
    for (std::size_t i {0}; i < n; ++i) {
      x.push_back(mpolynomial<R>::variable(i, n, context, order));
    }
    std::vector<mpolynomial<R>> out;
    for (std::size_t d {1}; d < n; ++d) {
      mpolynomial<R> sum {n, context, order};
      for (std::size_t i {0}; i < n; ++i) {
        mpolynomial<R> term {x[i]};
        for (std::size_t k {1}; k < d; ++k) {
          term *= x[(i + k) % n];
        }
        sum += term;
      }
      out.push_back(sum);
    }
    mpolynomial<R> product {x[0]};
    for (std::size_t i {1}; i < n; ++i) {
      product *= x[i];
    }
    out.push_back(product - mpolynomial<R>::constant(product.one(), n, order));
    return out;
  }

  // x_v^e + c, in n variables, in lex.
  template <class R>
  mpolynomial<R> binomial(std::size_t                                  n,
                          std::size_t                                  v,
                          std::uint64_t                                e,
                          const R&                                     one,
                          const R&                                     c,
                          const typename mpolynomial<R>::context_type& context)
  {
    std::vector<std::uint64_t> top(n, 0);
    top[v] = e;
    return mpolynomial<R>::from_terms(n,
                                      {{.exponents  = top, .coefficient = one},
                                        {.exponents = std::vector<std::uint64_t>(n, 0), .coefficient = c}},
                                      context, monomial_order::lex);
  }

  // Katsura-3: u0 + 2u1 + 2u2 + 2u3 = 1 and Σ_l u_|l| u_|k−l| = u_k for k < 3.
  std::vector<Q> katsura3(monomial_order order)
  {
    constexpr std::size_t n {4};
    const auto            u = [order](std::int64_t i) {
                                const std::int64_t a {i < 0 ? -i : i};
                                return std::cmp_less(a, n) ? Q::variable(static_cast<std::size_t>(a), n, {}, order) : Q {n, {}, order};
                              };
    std::vector<Q> out;
    const Q        two {Q::constant(rational {2}, n, order)};
    out.push_back(u(0) + (two * (u(1) + u(2) + u(3))) - Q::constant(rational {1}, n, order));
    for (std::int64_t k {0}; k < 3; ++k) {
      Q sum {n, {}, order};
      for (std::int64_t l {-3}; l <= 3; ++l) {
        sum += u(l) * u(k - l);
      }
      out.push_back(sum - u(k));
    }
    return out;
  }

  // Whether a list is a reduced Gröbner basis of the ideal the generators span (as far as its properties show):
  // monic, no term of one divisible by another's leading monomial, each generator's normal form zero, and the basis
  // recomputed from itself unchanged.
  template <class R>
  bool is_reduced_basis(const std::vector<mpolynomial<R>>& basis,
                        const std::vector<mpolynomial<R>>& generators)
  {
    bool ok {true};
    for (std::size_t i {0}; i < basis.size(); ++i) {
      ok = ok && basis[i].leading_coefficient() == basis[i].one();
      for (std::size_t j {0}; j < basis.size(); ++j) {
        for (std::size_t k {0}; k < basis[i].term_count() && i != j; ++k) {
          ok = ok && !algebraical::detail::monomial_divides(basis[j].leading_exponents(), basis[i].exponents(k));
        }
      }
    }
    for (const mpolynomial<R>& f : generators) {
      ok = ok && normal_form<R>(f, basis).is_zero();
    }
    return ok && algebraical::groebner_basis<R>(basis) == basis;
  }

  constexpr monomial_order orders[] {monomial_order::lex, monomial_order::grlex, monomial_order::grevlex};
} // namespace

TEST(poly_groebner_bases)
{
  for (const monomial_order order : orders) {
    const std::vector<Q> c4    {cyclic<rational>(opaque(4), {}, order)};
    const std::vector<Q> basis {algebraical::groebner_basis<rational>(c4)};
    EXPECT(is_reduced_basis(basis, c4));
    const std::vector<Q> reversed(c4.rbegin(), c4.rend());
    EXPECT(algebraical::groebner_basis<rational>(reversed) == basis);
    const std::vector<Q> k3 {katsura3(order)};
    EXPECT(is_reduced_basis(algebraical::groebner_basis<rational>(k3), k3));
  }
  // Cyclic-4 in grevlex has 7 elements (as SymPy and Singular find).
  EXPECT(algebraical::groebner_basis<rational>(cyclic<rational>(opaque(4), {}, monomial_order::grevlex)).size() == 7);
  // Lex eliminates: x² + y² − 1 and x − y give x − y and y² − 1/2.
  const Q              x        {Q::variable(0, opaque(2))};
  const Q              y        {Q::variable(1, 2)};
  const Q              one      {Q::constant(rational {1}, 2)};
  const std::vector<Q> circle   {(x * x) + (y * y) - one, x - y};
  const std::vector<Q> expected {x - y, (y * y) - Q::constant(rational {1, 2}, 2)};
  EXPECT(algebraical::groebner_basis<rational>(circle) == expected);
  // The whole ring, the zero ideal.
  const std::vector<Q> whole {x * y - one, x, Q {2}};
  const std::vector<Q> unit  {one};
  EXPECT(algebraical::groebner_basis<rational>(whole) == unit);
  const std::vector<Q> zeros {Q {opaque(2)}};
  EXPECT(algebraical::groebner_basis<rational>(zeros).empty() &&
         algebraical::groebner_basis<rational>(std::span<const Q> {}).empty());
  // A prime field: cyclic-5 modulo 32003 has 20 elements in grevlex.
  const std::vector<mpolynomial<zmod>> c5 {cyclic<zmod>(opaque(5), integer {32003}, monomial_order::grevlex)};
  const std::vector<mpolynomial<zmod>> b5 {algebraical::groebner_basis<zmod>(c5)};
  EXPECT(b5.size() == 20 && is_reduced_basis(b5, c5));
  // Errors: the shapes must agree; modulo 6, 2 is no unit.
  const std::vector<Q> mixed               {x, Q::variable(0, 3)};
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<rational>(mixed)), std::domain_error);
  const std::vector<mpolynomial<zmod>> six {mpolynomial<zmod>::variable(0, 1, integer {6}) *
                                            zmod {integer {2}, integer {6}}};
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<zmod>(six)), std::domain_error);
  // A composite modulus is refused even where every leading coefficient is a unit: no field.
  const std::vector<mpolynomial<zmod>> units {mpolynomial<zmod>::variable(0, 1, integer {6}) +
                                              mpolynomial<zmod>::constant(zmod {integer {1}, integer {6}}, 1)};
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<zmod>(units)), std::domain_error);
  const std::vector<mpolynomial<zmod>> trivial {mpolynomial<zmod>::variable(0, 1, integer {1})};
  EXPECT(algebraical::groebner_basis<zmod>(trivial).empty()); // modulo 1, the zero ideal
}

TEST(poly_groebner_f4)
{
  namespace d = algebraical::detail;
  using Z     = mpolynomial<zmod>;
  const integer p {32003};
  // F4 and Buchberger's algorithm agree: cyclic-6 in grlex and grevlex (thousands of monomials: the table grows).
  for (const monomial_order order : {monomial_order::grlex, monomial_order::grevlex}) {
    const std::vector<Z> c6 {cyclic<zmod>(opaque(6), p, order)};
    EXPECT(algebraical::groebner_basis<zmod>(c6) == d::buchberger_basis<zmod>(c6));
  }
  // Generators led by a multiple of another's leading monomial (xy of x), repeated, zero; the whole ring; zero.
  const monomial_order g     {monomial_order::grevlex};
  const Z              x     {Z::variable(0, opaque(2), p, g)};
  const Z              y     {Z::variable(1, 2, p, g)};
  const Z              one   {Z::constant(zmod {integer {1}, p}, 2, g)};
  const Z              zero  {2, p, g};
  const std::vector<Z> led   {(x * y) + one, x + y, x + y, zero};
  EXPECT(algebraical::groebner_basis<zmod>(led) == d::buchberger_basis<zmod>(led));
  const std::vector<Z> whole {x * y, x + one, one};
  EXPECT(algebraical::groebner_basis<zmod>(whole) == std::vector<Z> {one});
  const std::vector<Z> zeros {zero};
  EXPECT(algebraical::groebner_basis<zmod>(zeros).empty());
  EXPECT(algebraical::groebner_basis<zmod>(std::vector<Z> {}).empty());
  // F4 serves a prime below 2^62 only: not 15.
  EXPECT(!d::f4::word_prime(integer {15}));
  EXPECT(d::f4::word_prime(p));
  // Left to Buchberger's algorithm: lex; a prime past 2^62 (2^63 − 25) and one of two limbs (2^64 + 13).
  EXPECT(algebraical::groebner_basis<zmod>(cyclic<zmod>(opaque(4), p, monomial_order::lex)).size() == 6);
  for (const integer& q : {(integer {1} << 63U) - integer {25}, (integer {1} << 64U) + integer {13}}) {
    EXPECT(algebraical::groebner_basis<zmod>(cyclic<zmod>(opaque(4), q, g)).size() == 7);
  }
}

TEST(poly_groebner_modular)
{
  namespace d = algebraical::detail;
  // The multimodular method over Q agrees with Buchberger's algorithm: cyclic-5 and katsura-3 in grevlex (by their
  // homogenizations), cyclic-5 made homogeneous in grlex and grevlex (directly).
  const monomial_order g  {monomial_order::grevlex};
  const std::vector<Q> c5 {cyclic<rational>(opaque(5), {}, g)};
  EXPECT(algebraical::groebner_basis<rational>(c5) == d::buchberger_basis<rational>(c5));
  const std::vector<Q> k3 {katsura3(g)};
  EXPECT(algebraical::groebner_basis<rational>(k3) == d::buchberger_basis<rational>(k3));
  for (const monomial_order order : {monomial_order::grlex, g}) {
    std::vector<Q> h5   {cyclic<rational>(opaque(5), {}, order)};
    Q              last {Q::variable(4, 5, {}, order)};
    h5.back() = h5.back() + Q::constant(rational {1}, 5, order) - (last * last * last * last * last);
    EXPECT(algebraical::groebner_basis<rational>(h5) == d::buchberger_basis<rational>(h5));
  }
  // Fractions, and a zero among the generators; zeros only: the zero ideal.
  const Q              x         {Q::variable(0, opaque(2), {}, g)};
  const Q              y         {Q::variable(1, 2, {}, g)};
  const Q              one       {Q::constant(rational {1}, 2, g)};
  const Q              third     {Q::constant(rational {1, 3}, 2, g)};
  const std::vector<Q> fractions {(x * x) + (third * y * y), Q {2, {}, g}, (x * y) - (third * third * one)};
  EXPECT(algebraical::groebner_basis<rational>(fractions) == d::buchberger_basis<rational>(fractions));
  EXPECT(algebraical::groebner_basis<rational>(std::vector<Q> {Q {2, {}, g}}).empty());
  // Unlucky primes: 2^62 − 57 and 2^62 − 87, the first two taken, both lose y from the basis {x, y}; the majority
  // switches to the others after three disagree. The first's leading coefficient vanishes: it is skipped.
  const Q              unlucky {Q::constant(rational {((integer {1} << 62U) - integer {57}) * ((integer {1} << 62U) - integer {87})}, 2, g)};
  const std::vector<Q> lost    {x - y, (x * x) - (y * y) + (unlucky * y)};
  EXPECT(algebraical::groebner_basis<rational>(lost) == (std::vector<Q> {x, y}));
  const Q              first   {Q::constant(rational {(integer {1} << 62U) - integer {57}}, 2, g)};
  const std::vector<Q> skipped {(first * x * x) + y, (x * y) - one};
  EXPECT(algebraical::groebner_basis<rational>(skipped) == d::buchberger_basis<rational>(skipped));
  // A coefficient the second prime divides: its term is missing from that image, then reconstructed.
  const Q              second  {Q::constant(rational {(integer {1} << 62U) - integer {87}}, 2, g)};
  const std::vector<Q> divided {x - second};
  EXPECT(algebraical::groebner_basis<rational>(divided) == divided);
  // Wang's reconstruction modulo 101 within 7: 1/2, −1/2; none for 8 (the cofactor too large), nor modulo 100 for 16
  // (4/−6, not reduced).
  EXPECT((d::rational_reconstruction(integer {51}, integer {101}, integer {7}) == std::optional<rational> {rational {1, 2}}));
  EXPECT((d::rational_reconstruction(integer {50}, integer {101}, integer {7}) == std::optional<rational> {rational {-1, 2}}));
  EXPECT(!d::rational_reconstruction(integer {8}, integer {101}, integer {7}).has_value());
  EXPECT(!d::rational_reconstruction(integer {16}, integer {100}, integer {7}).has_value());
  // The certificate fails when a generator does not reduce to zero, or an S-polynomial does not: the first already,
  // of two generators, and of two pairs (that of x²·y; that of x·y·z kept).
  const std::vector<Q> pair         {y, x};
  EXPECT(!d::certified(std::vector<Q> {x}, pair));
  const std::vector<Q> not_groebner {(x * x) - y, (x * y) - one};
  EXPECT(!d::certified(not_groebner, not_groebner));
  const Q              x3           {Q::variable(0, 3, {}, g)};
  const Q              y3           {Q::variable(1, 3, {}, g)};
  const Q              z3           {Q::variable(2, 3, {}, g)};
  const std::vector<Q> three        {(x3 * x3) - y3, (x3 * y3) - Q::constant(rational {1}, 3, g), y3 * z3};
  EXPECT(!d::certified(three, three));
  EXPECT(d::certified(d::buchberger_basis<rational>(not_groebner), not_groebner));
}

TEST(poly_groebner_modular_primes)
{
  namespace d = algebraical::detail;
  using Z     = mpolynomial<zmod>;
  // A candidate reconstructed is confirmed by the next prime (A-38), not after an eighth more: the basis {x − 3^820/7}
  // needs the fewest primes whose product P has P/2 ≥ (3^820)², and takes at most an eighth more, and one to confirm.
  const monomial_order g         {monomial_order::grevlex};
  const Q              x         {Q::variable(0, opaque(1), {}, g)};
  integer              numerator {1};
  for (std::size_t k {0}; k < 820; ++k) {
    numerator *= integer {3};
  }
  std::size_t calls {0};
  const auto  image_of = [&](algebraical::limb prime) -> std::optional<std::vector<Z>> {
                           ++calls;
                           const integer m {prime};
                           const zmod    c {zmod {numerator, m} / zmod {integer {7}, m}};
                           return std::vector<Z> {Z::variable(0, 1, m, g) - Z::constant(c, 1, g)};
                         };
  const std::vector<Q> basis {d::multimodular_basis(x, image_of, [](std::span<const Q>) { return true; })};
  EXPECT(basis == (std::vector<Q> {x - Q::constant(rational {numerator, integer {7}}, 1, g)}));
  std::size_t       needed   {0};
  integer           product  {1};
  algebraical::limb prime    {d::word_prime_start + 1};
  while ((product >> 1U) < numerator * numerator) {
    prime    = d::word_prime_below(prime);
    product *= integer {prime};
    ++needed;
  }
  EXPECT(calls > needed);
  EXPECT(calls <= needed + (needed / 8) + 1); // 43 of 42 here; 49 before
}

TEST(poly_groebner_fglm)
{
  namespace d = algebraical::detail;
  using Z     = mpolynomial<zmod>;
  const monomial_order lex {monomial_order::lex};
  // Modulo a word prime, lex by F4 in grevlex and FGLM: as Buchberger's algorithm finds it.
  const integer        p   {32003};
  const std::vector<Z> c4  {cyclic<zmod>(opaque(4), p, lex)};
  EXPECT(algebraical::groebner_basis<zmod>(c4) == d::buchberger_basis<zmod>(c4));
  EXPECT(algebraical::groebner_basis<zmod>(cyclic<zmod>(opaque(5), p, lex)).size() == 11); // Buchberger's: 3.8 s
  // Not zero-dimensional (Buchberger's then), zero, the whole ring.
  const Z              x    {Z::variable(0, opaque(2), p, lex)};
  const Z              y    {Z::variable(1, 2, p, lex)};
  const Z              one  {Z::constant(zmod {integer {1}, p}, 2, lex)};
  const std::vector<Z> line {(x * y) - one};
  EXPECT(algebraical::groebner_basis<zmod>(line) == line);
  EXPECT(algebraical::groebner_basis<zmod>(std::vector<Z> {Z {2, p, lex}}).empty());
  EXPECT(algebraical::groebner_basis<zmod>(std::vector<Z> {x, x + one}) == std::vector<Z> {one});
  // Over Q: lex and grlex (not homogeneous) from the grevlex basis, cyclic-4 and katsura-3; fractions.
  for (const monomial_order order : {lex, monomial_order::grlex}) {
    const std::vector<Q> q4 {cyclic<rational>(opaque(4), {}, order)};
    EXPECT(algebraical::groebner_basis<rational>(q4) == d::buchberger_basis<rational>(q4));
    const std::vector<Q> k3 {katsura3(order)};
    EXPECT(algebraical::groebner_basis<rational>(k3) == d::buchberger_basis<rational>(k3));
  }
  const Q              u         {Q::variable(0, opaque(2), {}, lex)};
  const Q              v         {Q::variable(1, 2, {}, lex)};
  const Q              q1        {Q::constant(rational {1}, 2, lex)};
  const Q              big       {Q::constant(rational {((integer {1} << 62U) - integer {57}) * ((integer {1} << 62U) - integer {87})}, 2, lex)};
  const std::vector<Q> fractions {u - (v * Q::constant(rational {1, 3}, 2, lex)), (v * v) - q1};
  EXPECT(algebraical::groebner_basis<rational>(fractions) == d::buchberger_basis<rational>(fractions));
  // The first two primes are unlucky for the change of order (y² ≡ 2^124·… · x vanishes): the majority moves on.
  const std::vector<Q> unlucky {(v * v) - (big * u), (u * u) - q1};
  EXPECT(algebraical::groebner_basis<rational>(unlucky) == d::buchberger_basis<rational>(unlucky));
  // A denominator the first prime divides: that prime does not serve FGLM (u·v − tiny: leading monomials not coprime).
  const Q              tiny    {Q::constant(rational {integer {1}, (integer {1} << 62U) - integer {57}}, 2, lex)};
  const std::vector<Q> divided {u - (tiny * v), (v * v) - q1, (u * v) - tiny};
  EXPECT(algebraical::groebner_basis<rational>(divided) == d::buchberger_basis<rational>(divided));
  // A leading coefficient the first prime kills: the next one tells whether FGLM serves.
  const Q              first  {Q::constant(rational {(integer {1} << 62U) - integer {57}}, 2, lex)};
  const std::vector<Q> killed {(first * u * u) - v, (u * v) - q1, (v * v) - u};
  EXPECT(algebraical::groebner_basis<rational>(killed) == d::buchberger_basis<rational>(killed));
  // Not zero-dimensional, zero, the whole ring.
  const std::vector<Q> hyperbola {(u * v) - q1};
  EXPECT(algebraical::groebner_basis<rational>(hyperbola) == hyperbola);
  EXPECT(algebraical::groebner_basis<rational>(std::vector<Q> {Q {2, {}, lex}}).empty());
  EXPECT(algebraical::groebner_basis<rational>(std::vector<Q> {u, u + q1}) == std::vector<Q> {q1});
  // The proof of a change of order: the basis itself; too few standard monomials, too many; one element not in the
  // ideal.
  const monomial_order g      {monomial_order::grevlex};
  const std::vector<Q> graded {algebraical::groebner_basis<rational>(std::vector<Q> {u.with_order(g) - v.with_order(g), (v * v).with_order(g) - q1.with_order(g)})};
  EXPECT(d::changed_order_proven(graded, std::vector<Q> {u - v, (v * v) - q1}));
  EXPECT(!d::changed_order_proven(graded, std::vector<Q> {u - v, v - q1}));
  EXPECT(!d::changed_order_proven(graded, std::vector<Q> {u - v, (v * v * v) - q1})); // too many
  EXPECT(!d::changed_order_proven(graded, std::vector<Q> {u + v, (v * v) - q1}));
  // The change of order refuses a basis of positive dimension, and one past the bound (x^1100 − 1), which the probe of
  // groebner_basis turns away first.
  const Q gx {u.with_order(g)};
  const Q gy {v.with_order(g)};
  const Q g1 {q1.with_order(g)};
  EXPECT(!d::modular_change_order(std::vector<Q> {(gx * gy) - g1}, lex).has_value());
  Q power    {g1};
  for (std::size_t k {0}; k < d::fglm::dimension_bound + 76; ++k) {
    power *= gx;
  }
  EXPECT(!d::modular_change_order(std::vector<Q> {power - g1, gy}, lex).has_value());
}

TEST(poly_groebner_needless_change)
{
  namespace d = algebraical::detail;
  // In lex, Buchberger's algorithm at once where a change of order is needless, and after the graded basis in positive
  // dimension and past the dimension bound (2048 modulo a prime, 1024 over Q): each immediate (FGLM's echelon form
  // would take 2.5 D² words: 200 GB for x^100000 - 1), as it finds them.
  const auto cases = [&]<class R>(const typename mpolynomial<R>::context_type& context, const R& one) {
                       using P = mpolynomial<R>;
                       const monomial_order lex   {monomial_order::lex};
                       const R              minus {-one};
                       // Leading monomials pairwise coprime: a basis already.
                       const std::vector<P> big   {binomial<R>(opaque(1), 0, 100000, one, minus, context)};
                       EXPECT(algebraical::groebner_basis<R>(big) == d::buchberger_basis<R>(big));
                       const std::vector<P> pair  {binomial<R>(2, 0, 300, one, minus, context), binomial<R>(2, 1, 300, one, minus, context)};
                       EXPECT(algebraical::groebner_basis<R>(pair) == d::buchberger_basis<R>(pair));
                       // A parametrisation x = f(t, u), y = g(t, u), z = h(t, u), x > y > z > t > u: also fewer generators than variables.
                       std::vector<P> w;
                       for (std::size_t i {0}; i < 5; ++i) {
                         w.push_back(P::variable(i, opaque(5), context, lex));
                       }
                       const P              c            {P::constant(one, 5, lex)};
                       const std::vector<P> parametrised {w[0] - ((w[3] * w[3] * w[3] * w[4]) + (w[4] * w[4]) + c),
                                                          w[1] - ((w[3] * w[4] * w[4] * w[4] * w[4]) - w[3]),
                                                          w[2] - ((w[3] * w[3]) + (w[4] * w[4] * w[4]))};
                       EXPECT(algebraical::groebner_basis<R>(parametrised) == d::buchberger_basis<R>(parametrised));
                       // Fewer generators than variables, the leading monomials not coprime: positive dimension.
                       const std::vector<P> surfaces {(w[0] * w[1]) - w[2], (w[0] * w[2]) - w[1]};
                       EXPECT(algebraical::groebner_basis<R>(surfaces) == d::buchberger_basis<R>(surfaces));
                       // Past the bound: {x^D - 1, x^D + y - 1}, whose quotient has dimension D, 76 past it.
                       const std::size_t    bound {std::same_as<R, zmod> ? d::fglm::word_dimension_bound : d::fglm::dimension_bound};
                       const P              power {binomial<R>(opaque(2), 0, bound + 76, one, minus, context)};
                       const std::vector<P> past  {power, power + P::variable(1, 2, context, lex)};
                       EXPECT(algebraical::groebner_basis<R>(past) == d::buchberger_basis<R>(past));
                       // Fewer generators than variables that generate the whole ring: {1}, from the graded basis.
                       const std::vector<P> whole {w[0] * w[1], (w[0] * w[1]) + c};
                       EXPECT(algebraical::groebner_basis<R>(whole) == std::vector<P> {c});
                       // As many generators as variables, of positive dimension: {x·y − 1, x²·y − x} is (x·y − 1).
                       const P              u     {P::variable(0, 2, context, lex)};
                       const P              v     {P::variable(1, 2, context, lex)};
                       const P              unit  {P::constant(one, 2, lex)};
                       const std::vector<P> curve {(u * v) - unit, (u * u * v) - u};
                       EXPECT(algebraical::groebner_basis<R>(curve) == std::vector<P> {(u * v) - unit});
                     };
  cases(algebraical::mpolynomial<rational>::context_type {}, rational {1});
  const integer p {32003};
  cases(p, zmod {integer {1}, p});
}

TEST(poly_groebner_normal_form)
{
  const Q              x     {Q::variable(0, opaque(2))};
  const Q              y     {Q::variable(1, 2)};
  const Q              one   {Q::constant(rational {1}, 2)};
  const std::vector<Q> basis {x - y, (y * y) - Q::constant(rational {1, 2}, 2)};
  // x³ ≡ y³ ≡ y/2; a zero element of the list is skipped; a term no leading monomial divides stays.
  EXPECT(normal_form<rational>(x * x * x, basis) == y * Q::constant(rational {1, 2}, 2));
  const std::vector<Q> with_zero {Q {2}, x - y};
  EXPECT(normal_form<rational>((x * x) + one, with_zero) == (y * y) + one);
  EXPECT(normal_form<rational>(Q {2}, basis).is_zero());
  EXPECT_THROWS(static_cast<void>(normal_form<rational>(Q::variable(0, 3), basis)), std::domain_error);
}

TEST(poly_reduction_steps)
{
  const Q                   x       {Q::variable(0, opaque(2))};
  const Q                   y       {Q::variable(1, 2)};
  Q                         p       {(x * x * y) + x};
  const std::uint64_t       shift[] {1, 0};
  const std::uint64_t       wrong[] {1};
  p.subtract_multiple(rational {1}, shift, x * y);
  EXPECT(p == x);
  EXPECT_THROWS(p.subtract_multiple(rational {1}, wrong, x), std::invalid_argument);
  // An exponent past 2^63 − 1, then only a total degree.
  const std::uint64_t far[]  {(std::uint64_t {1} << 63U) - 2, 0};
  EXPECT_THROWS(p.subtract_multiple(rational {1}, far, x * x), std::overflow_error);
  const std::uint64_t wide[] {std::uint64_t {1} << 62U, (std::uint64_t {1} << 62U) - 2};
  EXPECT_THROWS(p.subtract_multiple(rational {1}, wide, x * y), std::overflow_error);
  // Modulo 6, 2 · 3 vanishes: the moved term goes.
  using Z6 = mpolynomial<zmod>;
  Z6                  r      {Z6::variable(0, 1, integer {6})};
  const zmod          two    {integer {2}, integer {6}};
  const zmod          three  {integer {3}, integer {6}};
  const std::uint64_t none[] {0};
  r.subtract_multiple(two, none, Z6::variable(0, 1, integer {6}) * three);
  EXPECT(r == Z6::variable(0, 1, integer {6}));
  // The leading term, taken out.
  Q                                          q      {(x * x) + y};
  const algebraical::monomial_term<rational> lead   {q.take_leading()};
  const std::vector<std::uint64_t>           square {2, 0};
  EXPECT(lead.exponents == square && lead.coefficient == rational {1} && q == y);
  EXPECT_THROWS(static_cast<void>(Q {2}.take_leading()), std::domain_error);
  // The first terms, moved out at once; none; more than there are.
  Q                                                 r3    {(x * x) + (x * y) + y};
  std::vector<algebraical::monomial_term<rational>> moved;
  r3.move_leading(2, moved);
  EXPECT(moved.size() == 2 && moved[1].exponents == (std::vector<std::uint64_t> {1, 1}) && r3 == y);
  r3.move_leading(0, moved);
  EXPECT(moved.size() == 2 && r3 == y);
  EXPECT_THROWS(r3.move_leading(2, moved), std::out_of_range);
}
