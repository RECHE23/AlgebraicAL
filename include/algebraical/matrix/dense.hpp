/*!
 * \file algebraical/matrix/dense.hpp
 * \brief \ref algebraical::matrix, a dense matrix over a \ref algebraical::ring (the integers, the rationals, the
 *        residues modulo `n`): its construction, its entries, the transpose and the ring operators.
 *
 *        Its one key idea, as for \ref algebraical::polynomial "polynomial": the matrix keeps its entries row by row
 *        and the ring's context (the modulus, for residues) beside them, so even an empty matrix knows its ring.
 *        The checks that depend on shapes alone live in functions that are not templates, once for every ring.
 */
#ifndef ALGEBRAICAL_MATRIX_DENSE_HPP
#define ALGEBRAICAL_MATRIX_DENSE_HPP

#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../core/size.hpp"
#include "../field/ring.hpp"
#include "../field/zmod.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"

namespace algebraical {

  namespace detail {

    //! \brief Throws unless two shapes are equal. \param[in] rows,columns The first shape.
    //! \param[in] other_rows,other_columns The second. \throws std::invalid_argument when they differ.
    constexpr void require_same_shape(std::size_t rows,
                                      std::size_t columns,
                                      std::size_t other_rows,
                                      std::size_t other_columns)
    {
      if (rows != other_rows || columns != other_columns) {
        throw std::invalid_argument {"matrix: shapes differ"};
      }
    }

    //! \brief Throws unless a product's inner dimensions agree. \param[in] columns The left factor's column count.
    //! \param[in] rows The right factor's row count. \throws std::invalid_argument when they differ.
    constexpr void require_product_shape(std::size_t columns,
                                         std::size_t rows)
    {
      if (columns != rows) {
        throw std::invalid_argument {"matrix: the inner dimensions of a product differ"};
      }
    }

    //! \brief Throws unless a matrix is square. \param[in] rows,columns The shape.
    //! \throws std::invalid_argument when it is not.
    constexpr void require_square(std::size_t rows,
                                  std::size_t columns)
    {
      if (rows != columns) {
        throw std::invalid_argument {"matrix: not square"};
      }
    }

    //! \brief Throws unless an index is inside a shape. \param[in] row,column The index.
    //! \param[in] rows,columns The shape. \throws std::out_of_range when it is not.
    constexpr void require_index(std::size_t row,
                                 std::size_t column,
                                 std::size_t rows,
                                 std::size_t columns)
    {
      if (row >= rows || column >= columns) {
        throw std::out_of_range {"matrix: index out of range"};
      }
    }

    //! \brief Throws unless an entry count fits a shape. \param[in] count The count. \param[in] rows,columns The
    //! shape. \throws std::invalid_argument when it does not.
    constexpr void require_entry_count(std::size_t count,
                                       std::size_t rows,
                                       std::size_t columns)
    {
      if (count != checked_product(rows, columns)) {
        throw std::invalid_argument {"matrix: the entries do not fill the shape"};
      }
    }

    //! \brief The column count of rows given as lists, all of one length. \param[in] lengths The rows' lengths.
    //! \return The common length, 0 for no row. \throws std::invalid_argument when two differ.
    [[nodiscard]] constexpr std::size_t common_length(const std::vector<std::size_t>& lengths)
    {
      for (const std::size_t length : lengths) {
        if (length != lengths.front()) {
          throw std::invalid_argument {"matrix: rows of different lengths"};
        }
      }
      return lengths.empty() ? std::size_t {0} : lengths.front();
    }
  } // namespace detail

  /*!
   * \brief A dense matrix over a ring, its entries row by row, with the ring's context (the modulus, for residues).
   *
   *        Operands of two shapes that do not fit throw `std::invalid_argument`; entries of two rings throw
   *        `std::domain_error`; an index past the shape throws `std::out_of_range`.
   * \tparam R The entry ring.
   */
  template <ring R>
  class matrix
  {
  public:

    using entry_type   = R;                                       //!< The entry ring.
    using context_type = typename ring_traits<R>::context_type;   //!< What the entries share.

    //! \brief The 0 × 0 matrix, over the ring of the default entry (modulo 1, for residues).
    constexpr matrix() = default;

    //! \brief A copy. \param[in] other The matrix.
    constexpr matrix(const matrix& other) = default;

    //! \brief The matrix of `other`, which is left the 0 × 0 matrix over the default entry's ring.
    //! \param[in,out] other The matrix.
    constexpr matrix(matrix&& other) noexcept
      : context_ {std::exchange(other.context_, default_context())}
        , rows_ {std::exchange(other.rows_, std::size_t {0})}
        , columns_ {std::exchange(other.columns_, std::size_t {0})}
        , entries_ {std::move(other.entries_)}
    {}

    //! \brief Copy assignment. \param[in] other The matrix. \return This matrix.
    constexpr matrix& operator=(const matrix& other) = default;

    //! \brief Move assignment; `other` is left the 0 × 0 matrix, unless it is this one.
    //! \param[in,out] other The matrix. \return This matrix.
    constexpr matrix& operator=(matrix&& other) noexcept
    {
      matrix taken {std::move(other)};
      std::swap(context_, taken.context_);
      std::swap(rows_, taken.rows_);
      std::swap(columns_, taken.columns_);
      std::swap(entries_, taken.entries_);
      return *this;
    }

    //! \brief Destroys the matrix.
    constexpr ~matrix() = default;

    /*!
     * \brief The zero matrix of a shape over the ring of the given context.
     * \param[in] rows,columns The shape.
     * \param[in] context The ring's context.
     * \throws std::domain_error when the context is not valid (a modulus that is not positive).
     */
    constexpr matrix(std::size_t  rows,
                     std::size_t  columns,
                     context_type context)
      : context_ {std::move(context)}
        , rows_ {rows}
        , columns_ {columns}
        , entries_(detail::checked_product(rows, columns), zero_of(context_))
    {}

    //! \brief The zero matrix of a shape over a ring that is one ring (the integers, the rationals).
    //! \param[in] rows,columns The shape.
    constexpr matrix(std::size_t rows,
                     std::size_t columns) requires std::is_empty_v<context_type>
      : matrix {rows, columns, context_type {}}
    {}

    /*!
     * \brief The matrix of the given entries, row by row, over the ring of the given context.
     * \param[in] rows,columns The shape.
     * \param[in] entries The entries, row by row, each of the context `context`.
     * \param[in] context The ring's context.
     * \throws std::invalid_argument when the entries do not fill the shape.
     * \throws std::domain_error when an entry's context is not `context`.
     */
    constexpr matrix(std::size_t    rows,
                     std::size_t    columns,
                     std::vector<R> entries,
                     context_type   context)
      : context_ {std::move(context)}
        , rows_ {rows}
        , columns_ {columns}
        , entries_ {std::move(entries)}
    {
      detail::require_entry_count(entries_.size(), rows_, columns_);
      check_entries();
    }

    /*!
     * \brief The matrix of the given rows, over their entries' ring (the default entry's, when there is none).
     * \param[in] rows The rows, of one length, their entries of one context.
     * \throws std::invalid_argument when two rows have different lengths.
     * \throws std::domain_error when two entries have different contexts.
     */
    constexpr matrix(std::initializer_list<std::initializer_list<R>> rows)
      : rows_ {rows.size()}
    {
      std::vector<std::size_t> lengths;
      for (const std::initializer_list<R>& row : rows) {
        lengths.push_back(row.size());
        entries_.insert(entries_.end(), row.begin(), row.end());
      }
      columns_ = detail::common_length(lengths);
      if (!entries_.empty()) {
        context_ = ring_traits<R>::context(entries_.front());
      }
      check_entries();
    }

    /*!
     * \brief The matrix of the given rows of built-in integers, over a ring that is one ring (the integers, the
     *        rationals): `matrix<integer> {{1, 2}, {3, 4}}`. A list of built-in integers has no class temporaries,
     *        which GCC cannot destroy in a constant expression outside a function.
     * \tparam T The built-in integer type.
     * \param[in] rows The rows, of one length.
     * \throws std::invalid_argument when two rows have different lengths.
     */
    template <builtin_integer T>
    requires std::is_empty_v<context_type>
    constexpr matrix(std::initializer_list<std::initializer_list<T>> rows)
      : rows_ {rows.size()}
    {
      std::vector<std::size_t> lengths;
      for (const std::initializer_list<T>& row : rows) {
        lengths.push_back(row.size());
        for (const T value : row) {
          entries_.push_back(ring_traits<R>::from_integer(integer {value}, context_));
        }
      }
      columns_ = detail::common_length(lengths);
    }

    /*!
     * \brief The matrix whose entries are the images of integers in the ring of the given context.
     * \param[in] rows,columns The shape.
     * \param[in] values The integers, row by row.
     * \param[in] context The ring's context (the modulus, for residues).
     * \return The matrix.
     * \throws std::invalid_argument when the values do not fill the shape.
     * \throws std::domain_error when the context is not valid.
     */
    [[nodiscard]] static constexpr matrix from_integers(std::size_t                 rows,
                                                        std::size_t                 columns,
                                                        const std::vector<integer>& values,
                                                        const context_type&         context)
    {
      std::vector<R> entries;
      entries.reserve(values.size());
      for (const integer& value : values) {
        entries.push_back(ring_traits<R>::from_integer(value, context));
      }
      return matrix {rows, columns, std::move(entries), context};
    }

    //! \brief The identity of a size over the ring of a context. \param[in] size The size. \param[in] context The
    //! ring's context. \return The identity.
    [[nodiscard]] static constexpr matrix identity(std::size_t         size,
                                                   const context_type& context)
    {
      matrix out {size, size, context};
      for (std::size_t k {0}; k < size; ++k) {
        out.entries_[(k * size) + k] = ring_traits<R>::from_integer(integer {1}, context);
      }
      return out;
    }

    //! \brief The identity of a size over a ring that is one ring. \param[in] size The size. \return The identity.
    [[nodiscard]] static constexpr matrix identity(std::size_t size) requires std::is_empty_v<context_type>
    {
      return identity(size, context_type {});
    }

    //! \brief The row count. \return It.
    [[nodiscard]] constexpr std::size_t rows() const noexcept
    {
      return rows_;
    }

    //! \brief The column count. \return It.
    [[nodiscard]] constexpr std::size_t columns() const noexcept
    {
      return columns_;
    }

    //! \brief The entries, row by row. \return Them.
    [[nodiscard]] constexpr const std::vector<R>& entries() const noexcept
    {
      return entries_;
    }

    //! \brief The ring's context. \return It (the modulus, for residues).
    [[nodiscard]] constexpr const context_type& context() const noexcept
    {
      return context_;
    }

    //! \brief The ring's zero. \return It.
    [[nodiscard]] constexpr R zero() const
    {
      return zero_of(context_);
    }

    //! \brief The ring's one. \return It.
    [[nodiscard]] constexpr R one() const
    {
      return ring_traits<R>::from_integer(integer {1}, context_);
    }

    /*!
     * \brief The entry at a row and a column.
     * \param[in] row,column The index, from 0.
     * \return The entry.
     * \throws std::out_of_range when the index is past the shape.
     */
    [[nodiscard]] constexpr const R& operator()(std::size_t row,
                                                std::size_t column) const
    {
      detail::require_index(row, column, rows_, columns_);
      return entries_[(row * columns_) + column];
    }

    /*!
     * \brief Sets the entry at a row and a column.
     * \param[in] row,column The index, from 0.
     * \param[in] value The entry, of the matrix's ring.
     * \throws std::out_of_range when the index is past the shape.
     * \throws std::domain_error when the value's ring is not the matrix's.
     */
    constexpr void set(std::size_t row,
                       std::size_t column,
                       R           value)
    {
      detail::require_index(row, column, rows_, columns_);
      same_ring(value);
      entries_[(row * columns_) + column] = std::move(value);
    }

    //! \brief The transpose. \return It.
    [[nodiscard]] constexpr matrix transpose() const
    {
      matrix out {columns_, rows_, context_};
      for (std::size_t i {0}; i < rows_; ++i) {
        for (std::size_t j {0}; j < columns_; ++j) {
          out.entries_[(j * rows_) + i] = entries_[(i * columns_) + j];
        }
      }
      return out;
    }

    /*!
     * \brief The matrix in text, row by row: `[[1, 2], [3, 4]]`; over residues, the representatives and the modulus,
     *        `[[1, 2], [3, 4]] (mod 5)`.
     * \return The text.
     */
    [[nodiscard]] constexpr std::string to_string() const
    {
      std::string out {"["};
      for (std::size_t i {0}; i < rows_; ++i) {
        out += (i == 0 ? "[" : ", [");
        for (std::size_t j {0}; j < columns_; ++j) {
          out += (j == 0 ? "" : ", ") + entry_text(entries_[(i * columns_) + j]);
        }
        out += "]";
      }
      out += "]";
      if constexpr (residue_ring<R>) {
        out += " (mod " + integer {ring_traits<R>::modulus(context_)}.to_string() + ")";
      }
      return out;
    }

    //! \brief The matrix itself. \return A copy.
    [[nodiscard]] constexpr matrix operator+() const
    {
      return *this;
    }

    //! \brief The opposite. \return `−A`.
    [[nodiscard]] constexpr matrix operator-() const
    {
      matrix out {*this};
      for (R& entry : out.entries_) {
        entry = -entry;
      }
      return out;
    }

    //! \brief `A += B`. \param[in] other `B`, of one shape and ring. \return `A`.
    //! \throws std::invalid_argument when the shapes differ. \throws std::domain_error when the rings differ.
    constexpr matrix& operator+=(const matrix& other)
    {
      same_shape(other);
      for (std::size_t k {0}; k < entries_.size(); ++k) {
        entries_[k] += other.entries_[k];
      }
      return *this;
    }

    //! \brief `A −= B`. \param[in] other `B`, of one shape and ring. \return `A`.
    //! \throws std::invalid_argument when the shapes differ. \throws std::domain_error when the rings differ.
    constexpr matrix& operator-=(const matrix& other)
    {
      same_shape(other);
      for (std::size_t k {0}; k < entries_.size(); ++k) {
        entries_[k] -= other.entries_[k];
      }
      return *this;
    }

    //! \brief `A *= c`. \param[in] scalar `c`, of the matrix's ring. \return `A`.
    //! \throws std::domain_error when the rings differ.
    constexpr matrix& operator*=(const R& scalar)
    {
      same_ring(scalar);
      // NOLINTNEXTLINE(performance-unnecessary-copy-initialization): `scalar` may be an entry of this one
      const R factor {scalar};
      for (R& entry : entries_) {
        entry *= factor;
      }
      return *this;
    }

    //! \brief `A + B`. \param[in] a,b The operands, of one shape and ring. \return The sum.
    [[nodiscard]] friend constexpr matrix operator+(matrix        a,
                                                    const matrix& b)
    {
      a += b;
      return a;
    }

    //! \brief `A − B`. \param[in] a,b The operands, of one shape and ring. \return The difference.
    [[nodiscard]] friend constexpr matrix operator-(matrix        a,
                                                    const matrix& b)
    {
      a -= b;
      return a;
    }

    /*!
     * \brief The product `A · B`.
     * \param[in] a,b The factors, `a`'s column count `b`'s row count, of one ring.
     * \return The product.
     * \throws std::invalid_argument when the inner dimensions differ.
     * \throws std::domain_error when the rings differ.
     */
    [[nodiscard]] friend constexpr matrix operator*(const matrix& a,
                                                    const matrix& b)
    {
      detail::require_product_shape(a.columns_, b.rows_);
      a.same_ring(b);
      matrix out {a.rows_, b.columns_, a.context_};
      for (std::size_t i {0}; i < a.rows_; ++i) {
        for (std::size_t k {0}; k < a.columns_; ++k) {
          const R& left {a.entries_[(i * a.columns_) + k]};
          for (std::size_t j {0}; j < b.columns_; ++j) {
            out.entries_[(i * b.columns_) + j] += left * b.entries_[(k * b.columns_) + j];
          }
        }
      }
      return out;
    }

    //! \brief `c · A`. \param[in] scalar `c`. \param[in] a `A`. \return The product.
    [[nodiscard]] friend constexpr matrix operator*(const R& scalar,
                                                    matrix   a)
    {
      a *= scalar;
      return a;
    }

    //! \brief `A · c`. \param[in] a `A`. \param[in] scalar `c`. \return The product.
    [[nodiscard]] friend constexpr matrix operator*(matrix   a,
                                                    const R& scalar)
    {
      a *= scalar;
      return a;
    }

    //! \brief Equality: one ring, one shape, one entry at each place. \param[in] a,b The matrices.
    //! \return Whether they are equal.
    [[nodiscard]] friend constexpr bool operator==(const matrix& a,
                                                   const matrix& b) = default;

    //! \brief Throws unless an entry belongs to the matrix's ring. \param[in] x The entry.
    //! \throws std::domain_error when its context is not the matrix's.
    constexpr void same_ring(const R& x) const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(ring_traits<R>::context(x) == context_)) {
          throw std::domain_error {"matrix: entries of different rings"};
        }
      }
    }

    //! \brief Throws unless two matrices have one ring. \param[in] other The other matrix.
    //! \throws std::domain_error when their contexts differ.
    constexpr void same_ring(const matrix& other) const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        if (!(other.context_ == context_)) {
          throw std::domain_error {"matrix: entries of different rings"};
        }
      }
    }

  private:

    //! \brief The context of the default entry's ring (modulo 1, for residues). \return It.
    [[nodiscard]] static constexpr context_type default_context() noexcept
    {
      return ring_traits<R>::context(R {});
    }

    //! \brief The zero of a ring. \param[in] context Its context. \return Zero.
    [[nodiscard]] static constexpr R zero_of(const context_type& context)
    {
      return ring_traits<R>::from_integer(integer {}, context);
    }

    //! \brief Throws unless two matrices have one shape and one ring. \param[in] other The other matrix.
    constexpr void same_shape(const matrix& other) const
    {
      detail::require_same_shape(rows_, columns_, other.rows_, other.columns_);
      same_ring(other);
    }

    //! \brief Checks the context (a positive modulus) and every entry's. \throws std::domain_error when the context
    //!        is not valid or an entry's differs.
    constexpr void check_entries() const
    {
      if constexpr (!std::is_empty_v<context_type>) {
        static_cast<void>(zero_of(context_));
        for (const R& entry : entries_) {
          same_ring(entry);
        }
      }
    }

    //! \brief An entry in text: its value, the representative in `[0, n)` for a residue. \param[in] x The entry.
    //! \return The text.
    [[nodiscard]] static constexpr std::string entry_text(const R& x)
    {
      if constexpr (residue_ring<R>) {
        return x.value().to_string();
      }
      else {
        return x.to_string();
      }
    }

    context_type   context_ {ring_traits<R>::context(R {})}; //!< The ring's context.
    std::size_t    rows_    {0};                             //!< The row count.
    std::size_t    columns_ {0};                             //!< The column count.
    std::vector<R> entries_;                                 //!< The entries, row by row.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_MATRIX_DENSE_HPP
