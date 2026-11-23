// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The sample count on the command line of the error programs.
// See README.md in this directory.

#ifndef BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP
#define BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP

#include <cerrno>
#include <cstdio>
#include <cstdlib>

// The first argument, or n without one. The program stops if it is not a whole number above 0.
inline auto sample_count(const int argc, char** argv, const long n) -> long
{
    if (argc == 1)
    {
        return n;
    }
    char* end {nullptr};
    errno = 0;
    const long v {std::strtol(argv[1], &end, 10)};
    if (argc != 2 || end == argv[1] || *end != '\0' || errno != 0 || v <= 0)
    {
        std::printf("usage: %s [samples above 0]\n", argv[0]);
        std::exit(2);
    }
    return v;
}

#endif // BOOST_DECIMAL_TOOLS_SAMPLE_COUNT_HPP
