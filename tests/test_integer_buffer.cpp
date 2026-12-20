// The magnitude's storage: two limbs inside the object, the heap past them. Every way in and out (copies and moves
// between inline and heap storage, growth by push_back, resize and assign, self-assignment), checked against
// std::vector, and during compilation.
#include <cstddef>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::limb;
  using algebraical::natural::limb_buffer;

  bool same(const limb_buffer&       b,
            const std::vector<limb>& v)
  {
    if (b.size() != v.size() || b.empty() != v.empty()) {
      return false;
    }
    for (std::size_t i {0}; i < v.size(); ++i) {
      if (b[i] != v[i]) {
        return false;
      }
    }
    return true;
  }

  // Growth from inline to heap and back through moves, during compilation.
  constexpr bool lifecycle()
  {
    limb_buffer a;
    for (limb k {1}; k <= 9; ++k) {
      a.push_back(k);
    }
    limb_buffer b {std::move(a)};
    limb_buffer c {b};
    c.resize(3);
    limb_buffer d;
    d = c;  // a copy takes the size it copies: 3 limbs on the heap
    d.pop_back();
    limb_buffer e {std::move(d)};
    // NOLINTNEXTLINE(bugprone-use-after-move): a moved-from buffer is empty, by contract
    return a.empty() && b.size() == 9 && b.back() == 9 && c.size() == 3 && c[2] == 3 && e.size() == 2 &&
           e.capacity() == 3;
  }

  static_assert(lifecycle());

  // A size GCC cannot see through: with constant sizes, its -Warray-bounds follows the inlined copies into storage
  // it believes too small (a known false positive, as in the integer tests).
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }
} // namespace

TEST(integer_buffer_inline_and_heap)
{
  limb_buffer b;
  EXPECT(b.empty() && b.capacity() == limb_buffer::inline_capacity);
  b.push_back(7);
  b.push_back(8);
  EXPECT(b.capacity() == limb_buffer::inline_capacity && b.back() == 8);
  b.push_back(9);  // to the heap
  EXPECT(b.capacity() > limb_buffer::inline_capacity && same(b, {7, 8, 9}));
  b.resize(opaque(6), 5);
  EXPECT(same(b, {7, 8, 9, 5, 5, 5}));
  b.resize(2);
  EXPECT(same(b, {7, 8}));
  b.resize(opaque(4), 3); // within the capacity
  EXPECT(same(b, {7, 8, 3, 3}));
  b.resize(opaque(40));   // past twice the capacity
  EXPECT(b.size() == 40 && b[39] == 0 && b[1] == 8);
  b.clear();
  EXPECT(b.empty());
  b.assign(opaque(3), 4);
  EXPECT(same(b, {4, 4, 4}));
  const std::vector<limb> wide(opaque(100), 6);
  b.assign(algebraical::natural::const_limbs {wide});
  EXPECT(same(b, wide));
  limb_buffer small(1, 2);
  small.assign(opaque(5), 1);  // inline storage too small: to the heap, nothing kept
  EXPECT(same(small, {1, 1, 1, 1, 1}));
  const limb_buffer from_span {algebraical::natural::const_limbs {wide}.first(2)};
  EXPECT(same(from_span, {6, 6}) && from_span.capacity() == limb_buffer::inline_capacity);
  EXPECT(*from_span.begin() == 6 && from_span.end() - from_span.begin() == 2);
}

TEST(integer_buffer_copies_and_moves)
{
  for (const std::size_t size : {std::size_t {0}, std::size_t {1}, std::size_t {2}, std::size_t {3}, std::size_t {17}}) {
    std::vector<limb> v;
    limb_buffer       b;
    for (std::size_t i {0}; i < size; ++i) {
      v.push_back((i * 3) + 1);
      b.push_back((i * 3) + 1);
    }
    const limb_buffer copy {b};
    EXPECT(same(copy, v) && copy == b);
    limb_buffer assigned(25, 9);  // on the heap, about to take an inline or a heap buffer
    assigned = copy;
    EXPECT(same(assigned, v));
    limb_buffer moved {std::move(assigned)};
    EXPECT(same(moved, v) && assigned.empty()); // NOLINT(bugprone-use-after-move): moved-from is empty, by contract
    limb_buffer target(4, 1);
    target = std::move(moved);
    EXPECT(same(target, v) && moved.empty());   // NOLINT(bugprone-use-after-move): moved-from is empty, by contract
    limb_buffer& self {target};
    target = self;
    target = std::move(self);
    EXPECT(same(target, v));
    EXPECT(!(target == limb_buffer(size + 1, 0)));
  }
}

TEST(integer_buffer_compile_time)
{
  EXPECT(lifecycle());
}
