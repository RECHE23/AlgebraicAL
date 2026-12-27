/*!
 * \file algebraical/poly/f4.hpp
 * \brief Faugère's F4 algorithm for the Gröbner bases of ideals of \ref algebraical::mpolynomial "polynomials in
 *        several variables" modulo a prime below `2^62`, and the critical pairs it shares with Buchberger's algorithm
 *        (\ref groebner.hpp).
 *
 *        Its one key idea: Buchberger's algorithm reduces one S-polynomial at a time, each reduction a chain of
 *        dependent subtractions of polynomials; F4 takes every pair of the least degree at once, gathers the multiples
 *        of basis elements their reductions could need (the symbolic preprocessing), and reduces them together as the
 *        rows of one sparse matrix whose columns are the monomials in decreasing order. The reducers are then shared
 *        among the pairs, and the elimination runs on words, by Shoup's products.
 */
#ifndef ALGEBRAICAL_POLY_F4_HPP
#define ALGEBRAICAL_POLY_F4_HPP

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <span>
#include <utility>
#include <vector>

#include "../core/limb.hpp"
#include "../core/stop.hpp"
#include "../field/zmod.hpp"
#include "../integer/value.hpp"
#include "../ntheory/multimodular.hpp"
#include "../ntheory/primes.hpp"
#include "multivariate.hpp"

namespace algebraical::detail {

  //! \brief Whether a monomial divides another. \param[in] a,b The exponents. \return Whether `a | b`.
  [[nodiscard]] constexpr bool monomial_divides(std::span<const std::uint64_t> a,
                                                std::span<const std::uint64_t> b) noexcept
  {
    for (std::size_t v {0}; v < a.size(); ++v) {
      if (a[v] > b[v]) {
        return false;
      }
    }
    return true;
  }

  //! \brief Whether two monomials share no variable. \param[in] a,b The exponents. \return Whether coprime.
  [[nodiscard]] constexpr bool monomials_coprime(std::span<const std::uint64_t> a,
                                                 std::span<const std::uint64_t> b) noexcept
  {
    for (std::size_t v {0}; v < a.size(); ++v) {
      if (a[v] != 0 && b[v] != 0) {
        return false;
      }
    }
    return true;
  }

  //! \brief The least common multiple of two monomials. \param[in] a,b The exponents. \return It.
  [[nodiscard]] constexpr std::vector<std::uint64_t> monomial_lcm(std::span<const std::uint64_t> a,
                                                                  std::span<const std::uint64_t> b)
  {
    std::vector<std::uint64_t> out(a.size());
    for (std::size_t v {0}; v < a.size(); ++v) {
      out[v] = std::max(a[v], b[v]);
    }
    return out;
  }

  //! \brief The quotient of two monomials, the first dividing the second. \param[in] a,b The exponents.
  //! \return `b / a`.
  [[nodiscard]] constexpr std::vector<std::uint64_t> monomial_quotient(std::span<const std::uint64_t> a,
                                                                       std::span<const std::uint64_t> b)
  {
    std::vector<std::uint64_t> out(a.size());
    for (std::size_t v {0}; v < a.size(); ++v) {
      out[v] = b[v] - a[v];
    }
    return out;
  }

  //! \brief A pair of basis elements whose S-polynomial is pending, and the lcm of their leading monomials.
  struct critical_pair
  {
    std::size_t                first;    //!< The older element.
    std::size_t                second;   //!< The newer.
    std::vector<std::uint64_t> lcm;      //!< The lcm of their leading monomials.
    std::uint64_t              degree;   //!< Its total degree.
  };

  /*!
   * \brief Gebauer and Möller's update, as Becker and Weispfenning state it, when an element of leading monomial
   *        `lm(h)` joins the basis: of the new pairs `(g, h)`, those whose lcm another new pair's lcm divides are
   *        dropped, then those whose leading monomials are coprime (Buchberger's first criterion); of the old pairs,
   *        those whose lcm `lm(h)` divides strictly on both sides; and the elements whose leading monomial `lm(h)`
   *        divides stop reducing.
   * \param[in] leads The leading monomials of the elements so far. \param[in,out] active Which still reduce and
   *            pair; `h`'s flag appended. \param[in,out] pairs The pending pairs. \param[in] lead `lm(h)`, `h` to be
   *            the element after `leads`'.
   */
  constexpr void pair_update(std::span<const std::span<const std::uint64_t>> leads,
                             std::vector<bool>&                              active,
                             std::vector<critical_pair>&                     pairs,
                             std::span<const std::uint64_t>                  lead)
  {
    const std::size_t          index {leads.size()};
    std::vector<critical_pair> fresh;
    for (std::size_t k {0}; k < index; ++k) {
      if (active[k]) {
        std::vector<std::uint64_t> l {monomial_lcm(lead, leads[k])};
        const std::uint64_t        d {total_degree_of(l)};
        fresh.push_back({.first = k, .second = index, .lcm = std::move(l), .degree = d});
      }
    }
    // A new pair is dropped when another's lcm divides its own: of the ones not yet seen, or of those kept.
    std::vector<critical_pair> kept;
    for (std::size_t k {0}; k < fresh.size(); ++k) {
      const critical_pair& p         {fresh[k]};
      const bool           coprime   {monomials_coprime(lead, leads[p.first])};
      bool                 redundant {false};
      for (std::size_t j {k + 1}; j < fresh.size() && !redundant; ++j) {
        redundant = monomial_divides(fresh[j].lcm, p.lcm);
      }
      for (std::size_t j {0}; j < kept.size() && !redundant; ++j) {
        redundant = monomial_divides(kept[j].lcm, p.lcm);
      }
      if (coprime || !redundant) {
        kept.push_back(p);
      }
    }
    std::vector<critical_pair> out;
    for (critical_pair& p : pairs) {
      const bool divisible {monomial_divides(lead, p.lcm)};
      if (!divisible || monomial_lcm(leads[p.first], lead) == p.lcm || monomial_lcm(lead, leads[p.second]) == p.lcm) {
        out.push_back(std::move(p));
      }
    }
    for (critical_pair& p : kept) {
      if (!monomials_coprime(lead, leads[p.first])) {
        out.push_back(std::move(p));
      }
    }
    pairs = std::move(out);
    for (std::size_t k {0}; k < index; ++k) {
      if (active[k] && monomial_divides(lead, leads[k])) {
        active[k] = false;
      }
    }
    active.push_back(true);
  }

  namespace f4 {

    //! \brief No row, no column.
    inline constexpr std::size_t none {std::numeric_limits<std::size_t>::max()};

    /*!
     * \brief The monomials met during a computation, each stored once and named by its index: their exponents, total
     *        degrees, and a hash table (open addressing, linear probing) from exponents to index.
     */
    class monomial_table
    {
    public:

      /*!
       * \brief No monomial yet. \param[in] variables The number of variables. \param[in] order The order compared in.
       */
      constexpr monomial_table(std::size_t    variables,
                               monomial_order order) :
        n_ {variables},
        order_ {order},
        slots_(initial_slots, 0),
        scratch_(variables, 0)
      {}

      //! \brief The number of monomials. \return It.
      [[nodiscard]] constexpr std::size_t size() const noexcept
      {
        return degrees_.size();
      }

      //! \brief A monomial's exponents. \param[in] id The monomial. \return Them.
      [[nodiscard]] constexpr std::span<const std::uint64_t> exponents(std::size_t id) const
      {
        return std::span<const std::uint64_t> {exponents_}.subspan(id * n_, n_);
      }

      /*!
       * \brief The index of a monomial, stored first if new. \param[in] e Its exponents, one per variable.
       * \return The index. \throws std::overflow_error when its total degree passes \ref max_exponent.
       */
      constexpr std::size_t insert(std::span<const std::uint64_t> e)
      {
        const std::uint64_t h    {hash(e)};
        const std::size_t   mask {slots_.size() - 1};
        std::size_t         slot {static_cast<std::size_t>(h) & mask};
        while (slots_[slot] != 0) {
          const std::size_t id {slots_[slot] - 1};
          if (std::ranges::equal(exponents(id), e)) {
            return id;
          }
          slot = (slot + 1) & mask;
        }
        const std::uint64_t degree {total_degree_of(e)};
        const std::size_t   id     {size()};
        exponents_.insert(exponents_.end(), e.begin(), e.end());
        degrees_.push_back(degree);
        hashes_.push_back(h);
        slots_[slot] = id + 1;
        if (2 * size() > slots_.size()) {
          grow();
        }
        return id;
      }

      //! \brief The product of two monomials. \param[in] a,b Them. \return Its index.
      //! \throws std::overflow_error when an exponent passes \ref max_exponent.
      constexpr std::size_t product(std::size_t a,
                                    std::size_t b)
      {
        for (std::size_t v {0}; v < n_; ++v) {
          scratch_[v] = exponent_sum(exponents_[(a * n_) + v], exponents_[(b * n_) + v]);
        }
        return insert(scratch_);
      }

      //! \brief The quotient of a monomial by one that divides it. \param[in] a The divisor. \param[in] b The
      //!        multiple. \return The index of `b / a`.
      constexpr std::size_t quotient(std::size_t a,
                                     std::size_t b)
      {
        for (std::size_t v {0}; v < n_; ++v) {
          scratch_[v] = exponents_[(b * n_) + v] - exponents_[(a * n_) + v];
        }
        return insert(scratch_);
      }

      //! \brief Whether a monomial divides another. \param[in] a,b Them. \return Whether `a | b`.
      [[nodiscard]] constexpr bool divides(std::size_t a,
                                           std::size_t b) const
      {
        return monomial_divides(exponents(a), exponents(b));
      }

      //! \brief Whether a monomial is greater than another in the order. \param[in] a,b Them. \return Whether.
      [[nodiscard]] constexpr bool greater(std::size_t a,
                                           std::size_t b) const
      {
        return compare_monomials(order_, exponents(a), degrees_[a], exponents(b), degrees_[b]) ==
               std::strong_ordering::greater;
      }

    private:

      //! \brief The slots at first, a power of two.
      static constexpr std::size_t initial_slots {1024};

      //! \brief A hash of exponents: each mixed in, then the bits spread (the finaliser of MurmurHash3).
      //! \param[in] e The exponents. \return The hash.
      [[nodiscard]] static constexpr std::uint64_t hash(std::span<const std::uint64_t> e) noexcept
      {
        std::uint64_t h {0};
        for (const std::uint64_t x : e) {
          h = (h * std::uint64_t {0x9E3779B97F4A7C15}) + x + 1;
        }
        h ^= h >> 33U;
        h *= std::uint64_t {0xFF51AFD7ED558CCD};
        h ^= h >> 33U;
        return h;
      }

      //! \brief The table doubled, every monomial placed again.
      constexpr void grow()
      {
        std::vector<std::size_t> slots(2 * slots_.size(), 0);
        const std::size_t        mask {slots.size() - 1};
        for (std::size_t id {0}; id < size(); ++id) {
          std::size_t slot {static_cast<std::size_t>(hashes_[id]) & mask};
          while (slots[slot] != 0) {
            slot = (slot + 1) & mask;
          }
          slots[slot] = id + 1;
        }
        slots_ = std::move(slots);
      }

      std::size_t                n_;         //!< The number of variables.
      monomial_order             order_;     //!< The order.
      std::vector<std::uint64_t> exponents_; //!< `n_` per monomial.
      std::vector<std::uint64_t> degrees_;   //!< One per monomial.
      std::vector<std::uint64_t> hashes_;    //!< One per monomial.
      std::vector<std::size_t>   slots_;     //!< 0 when empty, else a monomial's index plus one.
      std::vector<std::uint64_t> scratch_;   //!< Exponents being formed.
    };

    //! \brief A polynomial modulo the prime: its monomials in decreasing order and their coefficients, nonzero.
    struct word_poly
    {
      std::vector<std::size_t> monomials;    //!< The monomials' indices, the leading one first.
      std::vector<limb>        coefficients; //!< One per monomial, in `[1, p)`.
    };

    //! \brief A row of the matrix: its columns in increasing order (monomials decreasing) and its entries, nonzero.
    struct sparse_row
    {
      std::vector<std::size_t> columns; //!< The columns.
      std::vector<limb>        values;  //!< One per column.
    };

    /*!
     * \brief The state of F4 modulo a prime: the monomials, the basis so far and which elements still reduce, the
     *        pending pairs.
     */
    class engine
    {
    public:

      /*!
       * \brief No element yet. \param[in] variables The number of variables. \param[in] order The order.
       * \param[in] prime The prime, below `2^62`. \param[in] stop A flag that stops the computation, polled at each
       *            step, each row of the preprocessing and each row reduced; none by default.
       */
      constexpr engine(std::size_t    variables,
                       monomial_order order,
                       limb           prime,
                       stop_flag      stop = nullptr) :
        table_ {variables, order},
        modulus_ {prime},
        stop_ {stop}
      {}

      //! \brief The monomials. \return Them.
      [[nodiscard]] constexpr monomial_table& table() noexcept
      {
        return table_;
      }

      //! \brief A generator joins the basis, made monic. \param[in] g It, nonzero, its terms in decreasing order.
      constexpr void add_generator(word_poly g)
      {
        scale(g.coefficients, word_inverse(g.coefficients.front(), modulus_.value));
        add(std::move(g));
      }

      //! \brief The pairs reduced, those of least degree together, until none is left.
      //! \throws algebraical::stopped when the stop flag is set.
      constexpr void run()
      {
        while (!pairs_.empty()) {
          throw_if_stopped(stop_);
          std::uint64_t least {pairs_.front().degree};
          for (const critical_pair& p : pairs_) {
            least = std::min(least, p.degree);
          }
          std::vector<critical_pair> selected;
          std::vector<critical_pair> rest;
          for (critical_pair& p : pairs_) {
            if (p.degree == least) {
              selected.push_back(std::move(p));
            }
            else {
              rest.push_back(std::move(p));
            }
          }
          pairs_ = std::move(rest);
          step(selected);
        }
      }

      /*!
       * \brief The reduced basis: the elements that still reduce (no leading monomial of one divides another's),
       *        each reduced by the others as the rows of one matrix, back-substituted from the least monomial up.
       * \return Its elements, monic, in decreasing order of leading monomials.
       * \throws algebraical::stopped when the stop flag is set.
       */
      [[nodiscard]] constexpr std::vector<word_poly> reduced()
      {
        // A generator joins unreduced: its leading monomial may be a multiple of another's, which drops it here.
        std::vector<std::size_t> minimal;
        for (std::size_t k {0}; k < basis_.size(); ++k) {
          bool kept {active_[k]};
          for (std::size_t j {0}; j < basis_.size() && kept; ++j) {
            kept = j == k || !active_[j] || !table_.divides(basis_[j].monomials.front(), basis_[k].monomials.front());
          }
          if (kept) {
            minimal.push_back(k);
          }
        }
        std::vector<source> sources;
        sources.reserve(minimal.size());
        for (const std::size_t k : minimal) {
          sources.push_back({.element = k, .monomials = basis_[k].monomials});
        }
        matrix m {preprocess(std::move(sources), minimal)};
        for (std::size_t r {0}; r < minimal.size(); ++r) {
          m.pivots[m.rows[r].columns.front()] = r;
        }
        // Every row is a pivot; from the least leading monomial up, each is reduced by those after it, already done.
        std::vector<std::size_t> by_lead(m.rows.size());
        for (std::size_t r {0}; r < m.rows.size(); ++r) {
          by_lead[r] = r;
        }
        std::ranges::sort(by_lead, [&m](std::size_t a, std::size_t b) {
                            return m.rows[a].columns.front() > m.rows[b].columns.front();
                          });
        std::vector<sparse_row> done(m.rows.size());
        std::vector<limb>       dense(m.columns.size(), 0);
        for (const std::size_t r : by_lead) {
          throw_if_stopped(stop_);
          const std::vector<std::size_t>& columns {m.rows[r].columns};
          const std::vector<limb>&        values  {basis_[m.elements[r]].coefficients};
          for (std::size_t k {0}; k < columns.size(); ++k) {
            dense[columns[k]] = values[k];
          }
          const std::size_t lead {columns.front()};
          eliminate(dense, lead + 1, m.pivots, done);
          done[r] = collect(dense, lead);
        }
        std::vector<word_poly> out;
        for (std::size_t r {0}; r < minimal.size(); ++r) {
          word_poly g {.monomials = {}, .coefficients = std::move(done[r].values)};
          for (const std::size_t c : done[r].columns) {
            g.monomials.push_back(m.columns[c]);
          }
          out.push_back(std::move(g));
        }
        std::ranges::sort(out, [this](const word_poly& a, const word_poly& b) {
                            return table_.greater(a.monomials.front(), b.monomials.front());
                          });
        return out;
      }

    private:

      //! \brief A row before the columns are known: the basis element it is a multiple of, and its monomials.
      struct source
      {
        std::size_t              element;   //!< The element.
        std::vector<std::size_t> monomials; //!< The multiple's monomials, decreasing.
      };

      //! \brief The matrix of a step: its columns' monomials, decreasing, its rows, the pivot of each column.
      struct matrix
      {
        std::vector<std::size_t> columns;  //!< The monomial of each column.
        std::vector<sparse_row>  rows;     //!< The rows, their values left empty: their element's coefficients.
        std::vector<std::size_t> elements; //!< The element of each row.
        std::vector<std::size_t> pivots;   //!< For each column, the row whose leading column it is, or \ref none.
      };

      //! \brief Coefficients multiplied by a factor. \param[in,out] values Them. \param[in] factor The factor.
      constexpr void scale(std::vector<limb>& values,
                           limb               factor) const
      {
        const shoup_factor f {shoup(factor, modulus_)};
        for (limb& x : values) {
          x = shoup_mul(f, x, modulus_.value);
        }
      }

      //! \brief An element joins the basis, monic, its pairs updated. \param[in] h It.
      constexpr void add(word_poly h)
      {
        std::vector<std::span<const std::uint64_t>> leads;
        leads.reserve(basis_.size());
        for (const word_poly& g : basis_) {
          leads.push_back(table_.exponents(g.monomials.front()));
        }
        pair_update(leads, active_, pairs_, table_.exponents(h.monomials.front()));
        basis_.push_back(std::move(h));
      }

      //! \brief An element's monomials times a monomial. \param[in] k The element. \param[in] t The monomial.
      //! \return Them, decreasing.
      [[nodiscard]] constexpr std::vector<std::size_t> multiple(std::size_t k,
                                                                std::size_t t)
      {
        std::vector<std::size_t> out;
        out.reserve(basis_[k].monomials.size());
        for (std::size_t j {0}; j < basis_[k].monomials.size(); ++j) {
          out.push_back(table_.product(t, basis_[k].monomials[j]));
        }
        return out;
      }

      /*!
       * \brief The symbolic preprocessing: each monomial of the rows that a leading monomial of `reducers` divides,
       *        bar the rows' own leading ones, gets one row more, a multiple of such an element (of the fewest terms)
       *        led by it; then the columns, the monomials met in decreasing order, and the rows in them.
       * \param[in] rows The rows given. \param[in] reducers The elements to take the multiples of.
       * \return The matrix, the given rows first; a column's pivot the reducer that leads there, else \ref none.
       */
      [[nodiscard]] constexpr matrix preprocess(std::vector<source>             rows,
                                                std::span<const std::size_t>    reducers)
      {
        std::vector<bool>        seen(table_.size(), false);
        std::vector<std::size_t> met;
        const auto               mark = [&seen, &met](std::size_t id) {
                                          if (id >= seen.size()) {
                                            seen.resize(id + 1, false);
                                          }
                                          const bool fresh {!seen[id]};
                                          if (fresh) {
                                            seen[id] = true;
                                            met.push_back(id);
                                          }
                                          return fresh;
                                        };
        for (const source& r : rows) {
          static_cast<void>(mark(r.monomials.front()));
        }
        const std::size_t given {rows.size()};
        for (std::size_t r {0}; r < rows.size(); ++r) {
          throw_if_stopped(stop_);
          for (std::size_t j {1}; j < rows[r].monomials.size(); ++j) {
            const std::size_t id {rows[r].monomials[j]};
            if (mark(id)) {
              std::size_t best {none};
              for (const std::size_t k : reducers) {
                if (table_.divides(basis_[k].monomials.front(), id) &&
                    (best == none || basis_[k].monomials.size() < basis_[best].monomials.size())) {
                  best = k;
                }
              }
              if (best != none) {
                rows.push_back({.element = best, .monomials = multiple(best, table_.quotient(basis_[best].monomials.front(), id))});
              }
            }
          }
        }
        matrix out {.columns = std::move(met), .rows = {}, .elements = {}, .pivots = {}};
        std::ranges::sort(out.columns, [this](std::size_t a, std::size_t b) {
                            return table_.greater(a, b);
                          });
        std::vector<std::size_t> column_of(table_.size(), none);
        for (std::size_t c {0}; c < out.columns.size(); ++c) {
          column_of[out.columns[c]] = c;
        }
        out.pivots.assign(out.columns.size(), none);
        for (std::size_t r {0}; r < rows.size(); ++r) {
          sparse_row row {.columns = {}, .values = {}};
          row.columns.reserve(rows[r].monomials.size());
          for (const std::size_t id : rows[r].monomials) {
            row.columns.push_back(column_of[id]);
          }
          if (r >= given) {
            out.pivots[row.columns.front()] = r;
          }
          out.rows.push_back(std::move(row));
          out.elements.push_back(rows[r].element);
        }
        return out;
      }

      /*!
       * \brief A dense row reduced, from a column on, by the pivots there: `x_c · pivot` subtracted wherever a pivot
       *        leads at a nonzero entry `x_c`, each pivot monic.
       * \param[in,out] dense The row. \param[in] from The first column. \param[in] pivots Each column's pivot row, else
       *            `none`. \param[in] done The pivots' entries, when their own; else their element's.
       */
      constexpr void eliminate(std::vector<limb>&             dense,
                               std::size_t                    from,
                               std::span<const std::size_t>   pivots,
                               std::span<const sparse_row>    done) const
      {
        const limb p {modulus_.value};
        for (std::size_t c {from}; c < dense.size(); ++c) {
          if (dense[c] != 0 && pivots[c] != none) {
            const sparse_row&  row {done[pivots[c]]};
            const shoup_factor f   {shoup(p - dense[c], modulus_)};
            for (std::size_t k {0}; k < row.columns.size(); ++k) {
              const limb sum {dense[row.columns[k]] + shoup_mul(f, row.values[k], p)};
              dense[row.columns[k]] = sum >= p ? sum - p : sum;
            }
          }
        }
      }

      //! \brief The nonzero entries of a dense row from a column on, the row left zero. \param[in,out] dense The row.
      //! \param[in] from The column. \return Them.
      [[nodiscard]] static constexpr sparse_row collect(std::vector<limb>& dense,
                                                        std::size_t        from)
      {
        sparse_row out {.columns = {}, .values = {}};
        for (std::size_t c {from}; c < dense.size(); ++c) {
          if (dense[c] != 0) {
            out.columns.push_back(c);
            out.values.push_back(dense[c]);
            dense[c] = 0;
          }
        }
        return out;
      }

      /*!
       * \brief One step: the selected pairs' two multiples each, preprocessed; one row per leading column a pivot, the
       *        others reduced by the pivots, then by one another to echelon form; the rows left, whose leading
       *        monomials no leading monomial of the basis divides, join it.
       * \param[in] selected The pairs.
       */
      constexpr void step(std::span<const critical_pair> selected)
      {
        std::vector<std::pair<std::size_t, std::size_t>> wanted; // (element, multiplier)
        for (const critical_pair& pair : selected) {
          const std::size_t lcm {table_.insert(pair.lcm)};
          for (const std::size_t k : {pair.first, pair.second}) {
            wanted.emplace_back(k, table_.quotient(basis_[k].monomials.front(), lcm));
          }
        }
        std::ranges::sort(wanted);
        wanted.erase(std::ranges::unique(wanted).begin(), wanted.end());
        std::vector<source> rows;
        rows.reserve(wanted.size());
        for (const auto& [k, t] : wanted) {
          rows.push_back({.element = k, .monomials = multiple(k, t)});
        }
        std::vector<std::size_t> reducers;
        for (std::size_t k {0}; k < basis_.size(); ++k) {
          if (active_[k]) {
            reducers.push_back(k);
          }
        }
        matrix m {preprocess(std::move(rows), reducers)};
        // The rows' entries: their elements' coefficients.
        std::vector<sparse_row> entries(m.rows.size());
        for (std::size_t r {0}; r < m.rows.size(); ++r) {
          entries[r] = {.columns = std::move(m.rows[r].columns), .values = basis_[m.elements[r]].coefficients};
        }
        // Of the pairs' rows, the first at each leading column is a pivot; the others are reduced.
        std::vector<std::size_t> order(wanted.size());
        for (std::size_t r {0}; r < wanted.size(); ++r) {
          order[r] = r;
        }
        std::ranges::sort(order, [&entries](std::size_t a, std::size_t b) {
                            return std::pair {entries[a].columns.front(), a} < std::pair {entries[b].columns.front(), b};
                          });
        std::vector<std::size_t> todo;
        for (const std::size_t r : order) {
          if (m.pivots[entries[r].columns.front()] == none) {
            m.pivots[entries[r].columns.front()] = r;
          }
          else {
            todo.push_back(r);
          }
        }
        std::vector<limb>        dense(m.columns.size(), 0);
        std::vector<sparse_row>  fresh;
        std::vector<std::size_t> fresh_pivots(m.columns.size(), none);
        for (const std::size_t r : todo) {
          throw_if_stopped(stop_);
          for (std::size_t k {0}; k < entries[r].columns.size(); ++k) {
            dense[entries[r].columns[k]] = entries[r].values[k];
          }
          const std::size_t from {entries[r].columns.front()};
          eliminate(dense, from, m.pivots, entries);
          // What is left leads at a column without an old pivot: reduced by the new ones, it may lead a new one.
          eliminate(dense, from, fresh_pivots, fresh);
          std::size_t lead {from};
          while (lead < dense.size() && dense[lead] == 0) {
            ++lead;
          }
          if (lead < dense.size()) {
            sparse_row row {collect(dense, lead)};
            scale(row.values, word_inverse(row.values.front(), modulus_.value));
            fresh_pivots[lead] = fresh.size();
            fresh.push_back(std::move(row));
          }
        }
        for (sparse_row& row : fresh) {
          word_poly h {.monomials = {}, .coefficients = std::move(row.values)};
          for (const std::size_t c : row.columns) {
            h.monomials.push_back(m.columns[c]);
          }
          add(std::move(h));
        }
      }

      monomial_table                table_;   //!< The monomials.
      ntheory::detail::modulus64    modulus_; //!< The prime.
      std::vector<word_poly>        basis_;   //!< The elements, monic.
      std::vector<bool>             active_;  //!< Which still reduce and pair.
      std::vector<critical_pair>    pairs_;   //!< The pending pairs.
      stop_flag                     stop_;    //!< The flag that stops it, or null.
    };

    /*!
     * \brief Whether F4 serves a modulus: a prime below `2^62`.
     * \param[in] m The modulus. \return Whether.
     */
    [[nodiscard]] constexpr bool word_prime(const integer& m)
    {
      return m.limbs().size() == 1 && m.limbs()[0] < (limb {1} << 62U) && ntheory::detail::is_prime_limb(m.limbs()[0]);
    }

    /*!
     * \brief The reduced Gröbner basis by F4 modulo a prime that \ref word_prime accepts.
     * \param[in] generators The polynomials, nonempty, of one modulus, variables and order.
     * \param[in] stop A flag that stops the computation (see \ref engine); none by default.
     * \return The basis, sorted as \ref algebraical::groebner_basis "groebner_basis" sorts it.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::vector<mpolynomial<zmod>> basis(std::span<const mpolynomial<zmod>> generators,
                                                                 stop_flag                          stop = nullptr)
    {
      const mpolynomial<zmod>& front {generators.front()};
      const integer&           m     {front.context()};
      engine                   e     {front.variables(), front.order(), m.limbs()[0], stop};
      for (const mpolynomial<zmod>& f : generators) {
        if (!f.is_zero()) {
          word_poly g {.monomials = {}, .coefficients = {}};
          for (std::size_t k {0}; k < f.term_count(); ++k) {
            g.monomials.push_back(e.table().insert(f.exponents(k)));
            g.coefficients.push_back(f.coefficient(k).value().limbs()[0]);
          }
          e.add_generator(std::move(g));
        }
      }
      e.run();
      std::vector<mpolynomial<zmod>> out;
      for (const word_poly& g : e.reduced()) {
        std::vector<monomial_term<zmod>> terms;
        terms.reserve(g.monomials.size());
        for (std::size_t k {0}; k < g.monomials.size(); ++k) {
          const std::span<const std::uint64_t> x {e.table().exponents(g.monomials[k])};
          terms.push_back({.exponents = std::vector<std::uint64_t>(x.begin(), x.end()), .coefficient = zmod {integer {g.coefficients[k]}, m}});
        }
        out.push_back(mpolynomial<zmod>::from_terms(front.variables(), terms, m, front.order()));
      }
      return out;
    }
  } // namespace f4
} // namespace algebraical::detail

#endif // ALGEBRAICAL_POLY_F4_HPP
