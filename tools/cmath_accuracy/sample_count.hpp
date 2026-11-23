// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The sample count and the other numbers on the command line of the error programs.
// See README.md in this directory.

#ifndef BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP
#define BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>

// The whole number in s, or false
inline auto whole_number(const char* const s, long& v) -> bool
{
    char* end {nullptr};
    errno = 0;
    v = std::strtol(s, &end, 10);
    return end != s && *end == '\0' && errno == 0;
}

// The finite number in s, or false
inline auto finite_number(const char* const s, double& v) -> bool
{
    char* end {nullptr};
    v = std::strtod(s, &end);
    return end != s && *end == '\0' && std::isfinite(v);
}

// The first argument, or n without one. The program stops if it is not a whole number above 0.
inline auto sample_count(const int argc, char** argv, const long n) -> long
{
    if (argc == 1)
    {
        return n;
    }
    long v {};
    if (argc != 2 || !whole_number(argv[1], v) || v <= 0)
    {
        std::printf("usage: %s [samples above 0]\n", argv[0]);
        std::exit(2);
    }
    return v;
}

#endif // BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP
