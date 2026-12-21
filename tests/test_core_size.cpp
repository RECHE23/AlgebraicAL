// Sizes computed without wrapping: products and sums of sizes, exact below the limit and std::length_error past it.
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <algebraical/core/size.hpp>
#include <sciforge/test/framework.hpp>

TEST(core_size_checked)
{
  using algebraical::detail::checked_product;
  using algebraical::detail::checked_sum;
  constexpr std::size_t top {std::numeric_limits<std::size_t>::max()};
  EXPECT_EQ(checked_product(6, 7), std::size_t {42});
  EXPECT_EQ(checked_product(top, 0), std::size_t {0});
  EXPECT_EQ(checked_product(0, top), std::size_t {0});
  EXPECT_EQ(checked_product(top, 1), top);
  EXPECT_THROWS(static_cast<void>(checked_product((top / 2) + 1, 2)), std::length_error);
  EXPECT_EQ(checked_sum(top - 1, 1), top);
  EXPECT_THROWS(static_cast<void>(checked_sum(top, 1)), std::length_error);
  static_assert(checked_product(3, 5) == 15 && checked_sum(3, 5) == 8);
}
