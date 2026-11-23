// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The checks of the error bounds in the headers that bound_mutate.py writes.
// See README.md in this directory.

#ifndef BOOST_DECIMAL_TOOLS_BOUND_RUNTIME_HPP
#define BOOST_DECIMAL_TOOLS_BOUND_RUNTIME_HPP

#include <cstdint>

namespace boost_mut {

struct site_count
{
    unsigned long long calls;
    unsigned long long nears;
};

// A check of a site with its digits and its bound, for bound_margin.hpp
struct bound_event
{
    int site;
    std::uint64_t digits_high;
    std::uint64_t digits_low;
    std::uint64_t bound_high;
    std::uint64_t bound_low;
};

constexpr int max_sites {512};
constexpr int max_hits {32};
constexpr int max_events {64};

inline int site {0};
inline int target {-1};
inline unsigned shift {0};
inline site_count counts[max_sites] {};
inline int hits[max_hits];
inline int hit_count {0};
inline bound_event events[max_events];
inline int event_count {0};
inline bool record_events {false};
// The hits and the events that had no place, which make a run fail
inline unsigned long long dropped {0};

constexpr auto set(const int id) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        site = id;
    }
    return true;
}

// The bound of the selected site gets smaller by 2^shift. A shift of 99 or more removes the check.
template <typename W>
constexpr auto adjust(const W w) noexcept -> W
{
    if (__builtin_is_constant_evaluated() || site != target)
    {
        return w;
    }
    return shift >= 99U ? W {0U} : static_cast<W>(w >> shift);
}

// Whether the check of the selected site is removed, also where a window of zero still accepts an exact boundary
constexpr auto removed() noexcept -> bool
{
    return !__builtin_is_constant_evaluated() && site == target && shift >= 99U;
}

template <typename U>
inline auto high_word(const U& u) noexcept -> std::uint64_t
{
    if constexpr (sizeof(U) > 8U)
    {
        return u.high;
    }
    else
    {
        return 0U;
    }
}

template <typename U>
inline auto low_word(const U& u) noexcept -> std::uint64_t
{
    if constexpr (sizeof(U) > 8U)
    {
        return u.low;
    }
    else
    {
        return static_cast<std::uint64_t>(u);
    }
}

template <typename D, typename W>
inline void note(const bool is_near, const D& d, const W& w) noexcept
{
    // The counts are those of the runs without a cut
    if (target >= 0)
    {
        return;
    }
    ++counts[site].calls;
    if (is_near)
    {
        ++counts[site].nears;
        bool known {false};
        for (int i {0}; i < hit_count; ++i)
        {
            known = known || hits[i] == site;
        }
        if (!known && hit_count < max_hits)
        {
            hits[hit_count++] = site;
        }
        else if (!known)
        {
            ++dropped;
        }
    }
    if (record_events && event_count < max_events)
    {
        events[event_count++] = bound_event {site, high_word(d), low_word(d), high_word(w), low_word(w)};
    }
    else if (record_events)
    {
        ++dropped;
    }
}

template <typename D, typename R, typename W, typename M>
constexpr auto near(const D& d, const R& r, W w, const M& m) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note(r < w || r > m - w, d, w);
    }
    w = adjust(w);
    return w != W {0U} && (r < w || r > m - w);
}

// The check of fx_near_rounding: r of m and the next 64 bits rest of the fraction are within w of a boundary. The bound
// is in units of rest, below one unit of the digits d, thus the margin report leaves it out.
template <typename D>
constexpr auto near_rest(const D& d, const std::uint64_t r, const std::uint64_t m, const std::uint64_t rest, std::uint64_t w) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note((r == 0U && rest < w) || (r == m - 1U && rest > ~w), d, std::uint64_t {});
    }
    w = adjust(w);
    return w != 0U && ((r == 0U && rest < w) || (r == m - 1U && rest > ~w));
}

// The check of fx_boundary_near without a fraction: r of m is at most w from a boundary, and a w of zero is an exact one
template <typename D>
constexpr auto near_closed(const D& d, const std::uint64_t r, std::uint64_t w, const std::uint64_t m) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note(r <= w || r >= m - w, d, w);
    }
    w = adjust(w);
    return !removed() && (r <= w || r >= m - w);
}

// The check of fx_try_round_mode and fx_near_boundary_mode: near, or for the nearest modes, d is less than w above low, the least d of a decade.
// A cut does not change the test of a d below low, which is no error bound.
template <typename D>
constexpr auto near_decade(const D& d, const std::uint64_t r, std::uint64_t w, const std::uint64_t m, const bool nearest, const D& low) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note(r < w || r > m - w || (nearest && d < low + w), d, w);
    }
    w = adjust(w);
    return (w != 0U && (r < w || r > m - w)) || (nearest && d < low + w);
}

template <typename D, typename R, typename U, typename W>
constexpr auto near_trig(const D& d, const R& r, const U& rem, W w, const U& unit) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note((r == 0U && rem < w) || (r == 499U && rem >= unit - w), d, w);
    }
    w = adjust(w);
    return w != W {0U} && ((r == 0U && rem < w) || (r == 499U && rem >= unit - w));
}

template <typename D, typename U>
constexpr auto poly_ambiguous(const D& d, U units, const U& h, const U& r) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note(units >= h || r <= units || r + units + 1U >= h, d, units);
    }
    units = adjust(units);
    return !removed() && (units >= h || r <= units || r + units + 1U >= h);
}

// The check f(bits) of a window of d * 2^-bits of the digits d, which is the bound of the event: a cut makes it smaller
template <typename D, typename F>
constexpr auto near_bits(const D& d, const unsigned bits, const F f) noexcept -> bool
{
    if (__builtin_is_constant_evaluated())
    {
        return f(bits);
    }
    const bool is_near {f(bits)};
    note(is_near, d, bits < 128U ? d >> bits : D {});
    return site != target ? is_near : shift < 99U && f(bits + shift);
}

// The check of poly_try: the fraction frac of the digits d is within eps of an integer. eps is below one digit unit,
// thus the event has no bound and the margin report leaves it out
template <typename D>
constexpr auto poly_near(const D& d, const std::uint64_t frac, std::uint64_t eps) noexcept -> bool
{
    if (!__builtin_is_constant_evaluated())
    {
        note(!(frac > eps && frac < ~eps), d, std::uint64_t {});
    }
    eps = adjust(eps);
    return !removed() && !(frac > eps && frac < ~eps);
}

} // namespace boost_mut

#endif
