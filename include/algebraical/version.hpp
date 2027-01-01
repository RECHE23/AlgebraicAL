/*!
 * \file algebraical/version.hpp
 * \brief AlgebraicAL's version, as macros a consumer can test with `#if`, and the C++20 guard (from
 *        `core/config.hpp`, which every header reaches, so that each refuses an older standard alone).
 *
 *        It includes only `core/config.hpp`, itself free of includes. The version is a calendar one: the year, the
 *        month, the release's rank in the month. `make release-bump` rewrites the four lines that hold it from
 *        pyproject.toml's, and `make version-check` compares them with it.
 */
#ifndef ALGEBRAICAL_VERSION_HPP
#define ALGEBRAICAL_VERSION_HPP

#include "core/config.hpp" // the C++20 guard, which every header reaches through the core

// Macros, not constants: a consumer tests them with `#if`. `make release-bump` rewrites the four lines whole.
// NOLINTBEGIN(cppcoreguidelines-macro-to-enum,modernize-macro-to-enum,cppcoreguidelines-macro-usage)
//! \brief The year of the release.
#define ALGEBRAICAL_VERSION_MAJOR 2026
//! \brief The month of the release.
#define ALGEBRAICAL_VERSION_MINOR 12
//! \brief The release's rank in its month.
#define ALGEBRAICAL_VERSION_PATCH 23
//! \brief The version as text, `"MAJOR.MINOR.PATCH"`.
#define ALGEBRAICAL_VERSION_STRING "2026.12.23"
//! \brief The version as one number, `MAJOR · 10000 + MINOR · 100 + PATCH`, for comparisons.
#define ALGEBRAICAL_VERSION_NUMBER \
        ((ALGEBRAICAL_VERSION_MAJOR * 10000) + (ALGEBRAICAL_VERSION_MINOR * 100) + ALGEBRAICAL_VERSION_PATCH)
// NOLINTEND(cppcoreguidelines-macro-to-enum,modernize-macro-to-enum,cppcoreguidelines-macro-usage)

#endif // ALGEBRAICAL_VERSION_HPP
