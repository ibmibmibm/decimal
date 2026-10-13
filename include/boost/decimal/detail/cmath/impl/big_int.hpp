// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_IMPL_BIG_INT_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_IMPL_BIG_INT_HPP

#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/int128.hpp>
#include <boost/decimal/detail/power_tables.hpp>
#include <boost/decimal/detail/cmath/impl/fixed_point.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <cstdint>
#endif

namespace boost {
namespace decimal {
namespace detail {

// A signed integer in room words from w of the caller, low word first, so that one function serves each size. ok is true
// while each result is exact: an operation turns it false when the operand lengths leave no room, also for a result that
// fits.
struct big_span
{
    std::uint64_t* w;
    int room;
    int len;
    bool neg;
    bool ok;
};

constexpr auto big_trim(big_span& r) noexcept -> void
{
    while (r.len > 0 && r.w[r.len - 1] == 0U)
    {
        --r.len;
    }
}

// a in r, by the words that a uses
constexpr auto big_copy(const big_span& a, big_span& r) noexcept -> void
{
    for (int i {}; i < a.len; ++i)
    {
        r.w[i] = a.w[i];
    }
    r.len = a.len;
    r.neg = a.neg;
    r.ok = a.ok;
}

// a * f in a, for f > 0: zero has no words, and a product with 0 keeps those of a
constexpr auto big_mul_u(big_span& a, const std::uint64_t f) noexcept -> void
{
    BOOST_DECIMAL_ASSERT(f != 0U);
    std::uint64_t carry {};
    for (int i {}; i < a.len; ++i)
    {
        const auto t {static_cast<boost::int128::uint128_t>(a.w[i]) * f + carry};
        a.w[i] = t.low;
        carry = t.high;
    }
    a.ok = a.ok && (carry == 0U || a.len < a.room);
    if (carry != 0U && a.ok)
    {
        a.w[a.len++] = carry;
    }
}

constexpr auto big_mul_pow10(big_span& a, int j) noexcept -> void
{
    for (; j > 0 && a.ok; j -= 19)
    {
        big_mul_u(a, pow10(static_cast<std::uint64_t>(j < 19 ? j : 19)));
    }
}

// a * f in a, for f > 0
constexpr auto big_mul_wide(big_span& a, const boost::int128::uint128_t& f) noexcept -> void
{
    std::uint64_t c0 {};
    std::uint64_t c1 {};
    for (int i {}; i < a.len; ++i)
    {
        // a.w[i] * f + (c1, c0) is below 2^192
        const auto lo {static_cast<boost::int128::uint128_t>(a.w[i]) * f.low + c0};
        const auto hi {static_cast<boost::int128::uint128_t>(a.w[i]) * f.high + lo.high + c1};
        a.w[i] = lo.low;
        c0 = hi.low;
        c1 = hi.high;
    }
    a.ok = a.ok && a.len + 2 <= a.room;
    if (a.ok)
    {
        a.w[a.len++] = c0;
        a.w[a.len++] = c1;
    }
    big_trim(a);
}

// a / 10^j in a, where 10^j divides a
constexpr auto big_div_pow10(big_span& a, int j) noexcept -> void
{
    for (; j > 0 && a.ok; j -= 19)
    {
        const auto f {pow10(static_cast<std::uint64_t>(j < 19 ? j : 19))};
        std::uint64_t rem {};
        for (int i {a.len - 1}; i >= 0; --i)
        {
            a.w[i] = boost::int128::detail::udiv_2by1(rem, a.w[i], f, rem);
        }
        big_trim(a);
    }
}

// v * 10^j in r
constexpr auto big_set(big_span& r, const boost::int128::uint128_t& v, const int j) noexcept -> void
{
    r.w[0] = v.low;
    r.w[1] = v.high;
    r.len = 2;
    r.neg = false;
    r.ok = true;
    big_trim(r);
    big_mul_pow10(r, j);
}

// a * b in r, which is neither
constexpr auto big_mul(const big_span& a, const big_span& b, big_span& r) noexcept -> void
{
    r.ok = a.ok && b.ok && a.len + b.len <= r.room;
    r.len = r.ok ? a.len + b.len : 0;
    r.neg = a.neg != b.neg;
    for (int i {}; i < r.len; ++i)
    {
        r.w[i] = 0U;
    }
    for (int i {}; i < (r.ok ? a.len : 0); ++i)
    {
        std::uint64_t carry {};
        for (int j {}; j < b.len; ++j)
        {
            const auto t {static_cast<boost::int128::uint128_t>(a.w[i]) * b.w[j] + r.w[i + j] + carry};
            r.w[i + j] = t.low;
            carry = t.high;
        }
        r.w[i + b.len] = carry;
    }
    big_trim(r);
}

// a * f in a for f of up to three words, from the low word up with the carry in three words
constexpr auto big_mul_short(big_span& a, const big_span& f) noexcept -> void
{
    const std::uint64_t f0 {f.len > 0 ? f.w[0] : UINT64_C(0)};
    const std::uint64_t f1 {f.len > 1 ? f.w[1] : UINT64_C(0)};
    const std::uint64_t f2 {f.len > 2 ? f.w[2] : UINT64_C(0)};
    std::uint64_t c[3] {};
    for (int i {}; i < a.len; ++i)
    {
        // a.w[i] * f + c is below 2^256
        const std::uint64_t t {a.w[i]};
        const auto p0 {static_cast<boost::int128::uint128_t>(t) * f0 + c[0]};
        const auto p1 {static_cast<boost::int128::uint128_t>(t) * f1 + c[1] + p0.high};
        const auto p2 {static_cast<boost::int128::uint128_t>(t) * f2 + c[2] + p1.high};
        a.w[i] = p0.low;
        c[0] = p1.low;
        c[1] = p2.low;
        c[2] = p2.high;
    }
    a.ok = a.ok && f.ok && a.len + 3 <= a.room;
    for (int k {}; k < 3 && a.ok; ++k)
    {
        a.w[a.len++] = c[k];
    }
    big_trim(a);
}

// a * f in a, where f is not a: from the top word of a down, each word gives its products to the words above it
constexpr auto big_mul_in(big_span& a, const big_span& f) noexcept -> void
{
    if (f.len <= 3)
    {
        big_mul_short(a, f);
        return;
    }
    a.ok = a.ok && f.ok && a.len + f.len <= a.room;
    if (!a.ok)
    {
        return;
    }
    const int flen {f.len};
    const int alen {a.len};
    std::uint64_t* const aw {a.w};
    const std::uint64_t* const fw {f.w};
    for (int i {alen}; i < alen + flen; ++i)
    {
        aw[i] = 0U;
    }
    for (int i {alen - 1}; i >= 0; --i)
    {
        const std::uint64_t t {aw[i]};
        std::uint64_t carry {};
        aw[i] = mul_add(t, fw[0], 0U, carry);
        for (int j {1}; j < flen; ++j)
        {
            const auto low {mul_add(t, fw[j], aw[i + j], carry)};
            aw[i + j] = low;
        }
        // The product of the words from i up fits in the words below a.len + f.len, so the carry ends there
        for (int k {i + flen}; carry != 0U; ++k)
        {
            aw[k] += carry;
            carry = aw[k] < carry ? 1U : 0U;
        }
    }
    a.len += flen;
    big_trim(a);
}

// The order of |a| and |b|: -1, 0 or 1
constexpr auto big_cmp(const big_span& a, const big_span& b) noexcept -> int
{
    if (a.len != b.len)
    {
        return a.len < b.len ? -1 : 1;
    }
    for (int i {a.len - 1}; i >= 0; --i)
    {
        if (a.w[i] != b.w[i])
        {
            return a.w[i] < b.w[i] ? -1 : 1;
        }
    }
    return 0;
}

// The order of |a| and 2 |b|: -1, 0 or 1
constexpr auto big_cmp_twice(const big_span& a, const big_span& b) noexcept -> int
{
    const int len {b.len + (b.len > 0 && (b.w[b.len - 1] >> 63U) != 0U ? 1 : 0)};
    if (a.len != len)
    {
        return a.len < len ? -1 : 1;
    }
    for (int i {len - 1}; i >= 0; --i)
    {
        const std::uint64_t hi {i < b.len ? b.w[i] << 1U : UINT64_C(0)};
        const std::uint64_t lo {i > 0 ? b.w[i - 1] >> 63U : UINT64_C(0)};
        if (a.w[i] != (hi | lo))
        {
            return a.w[i] < (hi | lo) ? -1 : 1;
        }
    }
    return 0;
}

// r + a in r, for r and a that are not negative
constexpr auto big_add_to(big_span& r, const big_span& a) noexcept -> void
{
    const int len {r.len > a.len ? r.len : a.len};
    r.ok = r.ok && a.ok && len < r.room;
    if (!r.ok)
    {
        return;
    }
    std::uint64_t carry {};
    for (int i {}; i < len; ++i)
    {
        const std::uint64_t t {(i < r.len ? r.w[i] : UINT64_C(0)) + carry};
        const std::uint64_t v {i < a.len ? a.w[i] : UINT64_C(0)};
        r.w[i] = t + v;
        carry = (t < carry ? 1U : 0U) + (r.w[i] < t ? 1U : 0U);
    }
    r.w[len] = carry;
    r.len = len + 1;
    big_trim(r);
}

// r + f a in r, or r - f a for sub, where a is not r
constexpr auto big_add_mul(big_span& r, const boost::int128::uint128_t& f, const big_span& a, const bool sub) noexcept -> void
{
    // One word more than each term, so that the top bit is the sign of a difference
    const int len {(r.len > a.len + 2 ? r.len : a.len + 2) + 1};
    r.ok = r.ok && a.ok && len <= r.room;
    if (!r.ok)
    {
        return;
    }
    for (int i {r.len}; i < len; ++i)
    {
        r.w[i] = 0U;
    }
    // |r| + f |a|, or |r| - f |a| modulo 2^(64 len)
    const bool aneg {a.neg != sub};
    const bool minus {r.neg != aneg};
    const std::uint64_t fw[2] {f.low, f.high};
    for (int j {}; j < 2; ++j)
    {
        std::uint64_t carry {};
        for (int i {}; fw[j] != 0U && i + j < len && (i < a.len || carry != 0U); ++i)
        {
            const auto t {static_cast<boost::int128::uint128_t>(i < a.len ? a.w[i] : 0U) * fw[j] + carry};
            const auto v {r.w[i + j]};
            r.w[i + j] = minus ? v - t.low : v + t.low;
            carry = t.high + ((minus ? v < t.low : r.w[i + j] < v) ? 1U : 0U);
        }
    }
    r.len = len;
    if (minus && (r.w[len - 1] >> 63U) != 0U)
    {
        std::uint64_t carry {1U};
        for (int i {}; i < len; ++i)
        {
            r.w[i] = ~r.w[i] + carry;
            carry = carry != 0U && r.w[i] == 0U ? 1U : 0U;
        }
        r.neg = aneg;
    }
    big_trim(r);
}

} // namespace detail
} // namespace decimal
} // namespace boost

#endif // BOOST_DECIMAL_DETAIL_CMATH_IMPL_BIG_INT_HPP
