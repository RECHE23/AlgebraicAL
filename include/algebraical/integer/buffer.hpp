/*!
 * \file algebraical/integer/buffer.hpp
 * \brief \ref algebraical::natural::limb_buffer, the storage of an integer's magnitude: a vector of limbs whose first
 *        two live inside the object, so that a value below 2^128, and the product of two one-limb values, allocate
 *        nothing.
 *
 *        It offers what the integer layer uses of `std::vector`: size, access, `push_back`, `pop_back`, `resize`,
 *        `assign`, and a contiguous range for the kernels' spans. Everything is `constexpr`: the heap storage comes
 *        from `std::allocator`, every one of its limbs constructed (`std::construct_at`) when it is allocated, so that
 *        a constant evaluation only ever writes to live objects.
 */
#ifndef ALGEBRAICAL_INTEGER_BUFFER_HPP
#define ALGEBRAICAL_INTEGER_BUFFER_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>

#include "../core/limb.hpp"
#include "../core/size.hpp"
#include "natural.hpp"

namespace algebraical::natural {

  /*!
   * \brief A vector of limbs with two of them inside the object.
   *
   *        Past two limbs the limbs move to the heap, whose capacity at least doubles as it grows; it never shrinks
   *        back (a value that grew keeps its storage). A moved-from buffer is empty.
   */
  class limb_buffer
  {
  public:

    //! \brief The count of limbs held inside the object.
    static constexpr std::size_t inline_capacity {2};

    using value_type      = limb;         //!< The element.
    using size_type       = std::size_t;  //!< A size.
    using iterator        = limb*;        //!< A mutable iterator, contiguous.
    using const_iterator  = const limb*;  //!< A constant iterator, contiguous.

    //! \brief Empty. Every member is initialised here rather than by a defaulted constructor: MSVC's constant
    //!        evaluation reads the default member initialisers of a defaulted one as uninitialised.
    // NOLINTNEXTLINE(modernize-use-equals-default,readability-redundant-member-init): MSVC, as above
    constexpr limb_buffer() noexcept : heap_ {nullptr}, size_ {0}, capacity_ {inline_capacity}, local_ {0, 0}
    {}

    /*!
     * \brief `count` copies of `value`.
     * \param[in] count The size.
     * \param[in] value The limb.
     */
    constexpr limb_buffer(std::size_t count,
                          limb        value) :
      limb_buffer()
    {
      assign(count, value);
    }

    /*!
     * \brief A copy of `x`.
     * \param[in] x The limbs.
     */
    constexpr explicit limb_buffer(const_limbs x) :
      limb_buffer()
    {
      assign(x);
    }

    //! \brief A copy. \param[in] other The buffer.
    constexpr limb_buffer(const limb_buffer& other) :
      limb_buffer()
    {
      assign(other.view());
    }

    //! \brief Takes `other`'s limbs, leaving it empty. \param[in,out] other The buffer.
    constexpr limb_buffer(limb_buffer&& other) noexcept :
      limb_buffer()
    {
      take(other);
    }

    //! \brief A copy. \param[in] other The buffer. \return This buffer.
    constexpr limb_buffer& operator=(const limb_buffer& other)
    {
      if (this != &other) {
        assign(other.view());
      }
      return *this;
    }

    //! \brief Takes `other`'s limbs, leaving it empty. \param[in,out] other The buffer. \return This buffer.
    constexpr limb_buffer& operator=(limb_buffer&& other) noexcept
    {
      if (this != &other) {
        release();
        take(other);
      }
      return *this;
    }

    constexpr ~limb_buffer()
    {
      release();
    }

    //! \brief The count of limbs.
    [[nodiscard]] constexpr std::size_t size() const noexcept
    {
      return size_;
    }

    //! \brief Whether there is no limb.
    [[nodiscard]] constexpr bool empty() const noexcept
    {
      return size_ == 0;
    }

    //! \brief The count of limbs held without allocating.
    [[nodiscard]] constexpr std::size_t capacity() const noexcept
    {
      return capacity_;
    }

    //! \brief The first limb.
    [[nodiscard]] constexpr limb* data() noexcept
    {
      return heap_ != nullptr ? heap_ : local_.data();
    }

    //! \brief The first limb.
    [[nodiscard]] constexpr const limb* data() const noexcept
    {
      return heap_ != nullptr ? heap_ : local_.data();
    }

    //! \brief The first limb.
    [[nodiscard]] constexpr limb* begin() noexcept
    {
      return data();
    }

    //! \brief The first limb.
    [[nodiscard]] constexpr const limb* begin() const noexcept
    {
      return data();
    }

    //! \brief Past the last limb.
    [[nodiscard]] constexpr limb* end() noexcept
    {
      return view().data() + size_;
    }

    //! \brief Past the last limb.
    [[nodiscard]] constexpr const limb* end() const noexcept
    {
      return view().data() + size_;
    }

    //! \brief The limb at `index`. \param[in] index Below the size.
    [[nodiscard]] constexpr limb& operator[](std::size_t index) noexcept
    {
      return view()[index];
    }

    //! \brief The limb at `index`. \param[in] index Below the size.
    [[nodiscard]] constexpr const limb& operator[](std::size_t index) const noexcept
    {
      return view()[index];
    }

    //! \brief The last limb. \pre The buffer is not empty.
    [[nodiscard]] constexpr limb& back() noexcept
    {
      return view()[size_ - 1];
    }

    //! \brief The last limb. \pre The buffer is not empty.
    [[nodiscard]] constexpr const limb& back() const noexcept
    {
      return view()[size_ - 1];
    }

    //! \brief Appends `value`. \param[in] value The limb.
    constexpr void push_back(limb value)
    {
      if (size_ == capacity_) {
        grow(algebraical::detail::checked_product(capacity_, 2), view(), 0);
      }
      ++size_;
      back() = value;
    }

    //! \brief Drops the last limb. \pre The buffer is not empty.
    constexpr void pop_back() noexcept
    {
      --size_;
    }

    //! \brief Drops every limb, keeping the storage.
    constexpr void clear() noexcept
    {
      size_ = 0;
    }

    /*!
     * \brief Makes the size `count`: the limbs kept up to it, new ones `value`.
     * \param[in] count The size.
     * \param[in] value The new limbs.
     */
    constexpr void resize(std::size_t count,
                          limb        value = 0)
    {
      if (count > capacity_) {
        grow(std::max(count, algebraical::detail::checked_product(capacity_, 2)), view(), value);
      }
      else if (count > size_) {
        std::fill(end(), end() + static_cast<std::ptrdiff_t>(count - size_), value);
      }
      size_ = count;
    }

    /*!
     * \brief Replaces the limbs by `count` copies of `value`.
     * \param[in] count The size.
     * \param[in] value The limb.
     */
    constexpr void assign(std::size_t count,
                          limb        value)
    {
      if (count > capacity_) {
        grow(count, {}, value);
      }
      else {
        std::fill(begin(), begin() + static_cast<std::ptrdiff_t>(count), value);
      }
      size_ = count;
    }

    /*!
     * \brief Replaces the limbs by a copy of `x`.
     * \param[in] x The limbs, which must not lie in this buffer.
     */
    constexpr void assign(const_limbs x)
    {
      if (x.size() > capacity_) {
        grow(x.size(), x, 0);
      }
      else {
        std::ranges::copy(x, begin());
      }
      size_ = x.size();
    }

    //! \brief Equality of the limbs. \param[in] a,b The buffers.
    [[nodiscard]] friend constexpr bool operator==(const limb_buffer& a,
                                                   const limb_buffer& b) noexcept
    {
      return std::ranges::equal(a.view(), b.view());
    }

  private:

    //! \brief The limbs, as a span.
    [[nodiscard]] constexpr limbs view() noexcept
    {
      return limbs {data(), size_};
    }

    //! \brief The limbs, as a span.
    [[nodiscard]] constexpr const_limbs view() const noexcept
    {
      return const_limbs {data(), size_};
    }

    /*!
     * \brief Moves to heap storage of `capacity` limbs, every one constructed once: the first from `from`, the rest
     *        `fill`. The size is left to the caller.
     * \param[in] capacity The new capacity, above the current one.
     * \param[in] from     The first limbs, at most `capacity` (this buffer's own, to keep them).
     * \param[in] fill     The other limbs.
     */
    constexpr void grow(std::size_t capacity,
                        const_limbs from,
                        limb        fill)
    {
      std::allocator<limb> allocator;
      limb* const          fresh {allocator.allocate(capacity)};
      for (std::size_t i {0}; i < capacity; ++i) {
        std::construct_at(fresh + i, i < from.size() ? from[i] : fill);
      }
      release();
      heap_     = fresh;
      capacity_ = capacity;
    }

    //! \brief Gives the heap storage back, if any.
    constexpr void release() noexcept
    {
      if (heap_ != nullptr) {
        std::allocator<limb> {}.deallocate(heap_, capacity_);
        heap_     = nullptr;
        capacity_ = inline_capacity;
      }
    }

    //! \brief Takes `other`'s limbs, this buffer holding no heap storage; leaves `other` empty.
    //! \param[in,out] other The buffer.
    constexpr void take(limb_buffer& other) noexcept
    {
      size_ = other.size_;
      if (other.heap_ != nullptr) {
        heap_           = other.heap_;
        capacity_       = other.capacity_;
        other.heap_     = nullptr;
        other.capacity_ = inline_capacity;
      }
      else {
        local_[0] = other.local_[0];
        local_[1] = other.local_[1];
      }
      other.size_ = 0;
    }

    // Initialised by the default constructor, which every other one delegates to.
    limb*                             heap_;     //!< The heap storage, or none.
    std::size_t                       size_;     //!< The count of limbs.
    std::size_t                       capacity_; //!< The count held without allocating.
    std::array<limb, inline_capacity> local_;    //!< The limbs, while they fit.
  };
} // namespace algebraical::natural

#endif // ALGEBRAICAL_INTEGER_BUFFER_HPP
