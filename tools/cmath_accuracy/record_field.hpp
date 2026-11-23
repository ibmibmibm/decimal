// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The fields of a record that rounding_grid writes and bound_mutants reads, and of a line of a list.
// See README.md in this directory.

#ifndef BOOST_DECIMAL_TOOLS_RECORD_FIELD_HPP
#define BOOST_DECIMAL_TOOLS_RECORD_FIELD_HPP

#include <boost/decimal.hpp>
#include <cctype>
#include <cstddef>
#include <limits>
#include <string>
#include <system_error>

// A special value as the records write it: nan, inf or -inf. false for each other field, also for a second sign.
template <typename T>
auto parse_special(const std::string& s, T& x) -> bool
{
    if (s != "nan" && s != "inf" && s != "-inf")
    {
        return false;
    }
    const T inf {std::numeric_limits<T>::infinity()};
    x = s == "nan" ? std::numeric_limits<T>::quiet_NaN() : s == "inf" ? inf : -inf;
    return true;
}

template <class U> std::string ustr(U s)
{
    if (s == 0)
        return "0";
    std::string r;
    while (s != 0)
    {
        r.insert(r.begin(), char('0' + static_cast<int>(s % 10)));
        s /= 10;
    }
    return r;
}

template <class T> std::string show(T x)
{
    if (isnan(x))
        return "nan";
    if (isinf(x))
        return signbit(x) ? "-inf" : "inf";
    int e;
    auto s = frexp10(x, &e);
    return std::string(signbit(x) ? "-" : "") + ustr(s) + "e" + std::to_string(e);
}

// The digits of a field [-]d[.d][e[-]d] with no zeros at the two ends, and the exponent of the last digit
inline bool field_digits(const std::string &s, std::string &d, long &e)
{
    std::size_t i = !s.empty() && s[0] == '-' ? 1 : 0;
    long frac = 0;
    bool dot = false, any = false;
    for (; i < s.size() && (std::isdigit(static_cast<unsigned char>(s[i])) || (s[i] == '.' && !dot)); ++i)
    {
        if (s[i] == '.')
        {
            dot = true;
            continue;
        }
        any = true;
        if (!d.empty() || s[i] != '0')
            d += s[i];
        frac += dot ? 1 : 0;
    }
    e = 0;
    if (any && i < s.size() && (s[i] == 'e' || s[i] == 'E'))
    {
        // An exponent needs digits, and one of more than 9 digits, which a long of 32 bits cannot hold, is not valid
        const bool eneg = i + 1 < s.size() && s[i + 1] == '-';
        const std::size_t j = i + 1 + (i + 1 < s.size() && (s[i + 1] == '-' || s[i + 1] == '+') ? 1 : 0);
        for (i = j; i < s.size() && i < j + 9 && s[i] >= '0' && s[i] <= '9'; ++i)
            e = e * 10 + (s[i] - '0');
        e = eneg ? -e : e;
        if (i == j)
            return false;
    }
    e -= frac;
    for (; !d.empty() && d.back() == '0'; ++e)
        d.pop_back();
    return any && i == s.size();
}
template <class T> bool list_argument(const std::string &s, T &x)
{
    if (parse_special(s, x))
        return true;
    const bool neg = !s.empty() && s[0] == '-';
    const char *last = s.data() + s.size();
    const auto r = from_chars(s.data() + (neg ? 1 : 0), last, x);
    if (r.ec != std::errc() || r.ptr != last)
        return false;
    x = neg ? -x : x;
    // The decimal must hold the value of the field: its digits and exponent are compared, with no binary conversion.
    // A second sign, too many digits or an overflow is not valid.
    std::string want, have;
    long ew = 0, eh = 0;
    return field_digits(s, want, ew) && isfinite(x) && field_digits(show(x), have, eh) && want == have &&
           (want.empty() || ew == eh);
}

#endif // BOOST_DECIMAL_TOOLS_RECORD_FIELD_HPP
