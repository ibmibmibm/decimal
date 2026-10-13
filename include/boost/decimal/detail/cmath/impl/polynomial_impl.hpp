// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_IMPL_POLYNOMIAL_IMPL_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_IMPL_POLYNOMIAL_IMPL_HPP

#include <boost/decimal/fwd.hpp> // NOLINT(llvm-include-order)
#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/int128.hpp>
#include <boost/decimal/detail/u256.hpp>
#include <boost/decimal/detail/countl.hpp>
#include <boost/decimal/detail/power_tables.hpp>
#include <boost/decimal/detail/cmath/frexp10.hpp>
#include <boost/decimal/detail/remove_trailing_zeros.hpp>
#include <boost/decimal/detail/cmath/impl/fixed_point.hpp>
#include <boost/decimal/detail/cmath/impl/rns.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <cstdint>
#include <limits>
#endif

// GCC before 9 folds a call with constant arguments at compile time with no bound on its work, and there the exact
// integers of poly_resolve take all the memory
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ < 9
#  define BOOST_DECIMAL_POLY_RESOLVE_CONSTEXPR inline
#else
#  define BOOST_DECIMAL_POLY_RESOLVE_CONSTEXPR constexpr
#endif

namespace boost {
namespace decimal {
namespace detail {
namespace poly_detail {

using u128 = boost::int128::uint128_t;

// R_(k+1) = (a x + b) R_k - c R_(k-1), R_0 = 1. (a, b, c) and P: hermite (2, 0, 2k) and R_n, laguerre (-1, 2k + m + 1,
// k (k + m)) and R_n / n!, legendre of order m (2k + 2m + 1, 0, k (k + 2m)) and (2m - 1)!! (1 - x^2)^(m/2) R_n / n!
enum class poly_kind { hermite, legendre, laguerre };

struct poly_step
{
    std::uint64_t a;
    std::uint64_t b;
    std::uint64_t c;
    bool a_neg;
};

constexpr auto poly_coeffs(const poly_kind kind, const std::uint64_t k, const std::uint64_t m) noexcept -> poly_step
{
    return kind == poly_kind::hermite ? poly_step {2U, 0U, 2U * k, false}
         : kind == poly_kind::legendre ? poly_step {2U * k + 2U * m + 1U, 0U, k * (k + 2U * m), false}
         : poly_step {1U, 2U * k + m + 1U, k * (k + m), true};
}

// m * 2^e with m in [1, 2), or zero
template <int N>
struct poly_float
{
    fx<N> m;
    int e;
    bool neg;
};

// As m is in [1, 2) or zero, its top word is zero only for zero
template <int N>
constexpr auto pf_is_zero(const poly_float<N>& a) noexcept -> bool
{
    return a.m.w[N - 1] == 0U;
}

template <int N>
constexpr auto pf_norm(const fx<N>& m, const int e, const bool neg) noexcept -> poly_float<N>
{
    const int l {fx_countl_zero(m)};
    return l == 64 * N ? poly_float<N> {m, 0, neg} : poly_float<N> {fx_shift(m, l - 1), e - (l - 1), neg};
}

// v as a float, normalized and truncated to N words
template <int N>
constexpr auto pf_from(const u128& v, const bool neg = false) noexcept -> poly_float<N>
{
    poly_float<N> r {fx<N> {}, 0, neg};
    if (v != 0U)
    {
        // t has its leading one at bit 126, and for z = 0 the last bit of v goes to the next word
        const int z {v.high != 0U ? countl_zero(v.high) : 64 + countl_zero(v.low)};
        const auto t {z == 0 ? v >> 1U : v << static_cast<unsigned>(z - 1)};
        r.m.w[N - 1] = t.high;
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N > 1))
        {
            r.m.w[N > 1 ? N - 2 : 0] = t.low;
        }
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N > 2))
        {
            r.m.w[N > 2 ? N - 3 : 0] = z == 0 ? v.low << 63U : 0U;
        }
        r.e = 127 - z;
    }
    return r;
}

// m * 2^e for m in [1, 4), with m brought into [1, 2)
template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pf_half(const fx<N>& m, const int e, const bool neg) noexcept -> poly_float<N>
{
    const auto s {static_cast<unsigned>(m.w[N - 1] >> 63U)};
    return poly_float<N> {fx_shr01(m, s), e + static_cast<int>(s), neg};
}

// In line: a float that comes back through memory stalls the loads after its stores
template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pf_mul(const poly_float<N>& a, const poly_float<N>& b) noexcept -> poly_float<N>
{
    return pf_is_zero(a) || pf_is_zero(b) ? poly_float<N> {} : pf_half(fx_mul(a.m, b.m), a.e + b.e, a.neg != b.neg);
}

// a * c for 0 < c < 2^63: a * c / 2^s is in [1/2, 2) for c in [2^(s - 1), 2^s)
template <int N>
constexpr auto pf_mul_u(const poly_float<N>& a, const std::uint64_t c) noexcept -> poly_float<N>
{
    if (pf_is_zero(a) || c == 0U)
    {
        return poly_float<N> {};
    }
    const auto s {static_cast<unsigned>(64 - countl_zero(c))};
    if (s == 1U)
    {
        return a;
    }
    const auto r {fx_mul_shr(a.m, c, s)};
    return r.w[N - 1] < (UINT64_C(1) << 62U) ? poly_float<N> {fx_shl(r, 1U), a.e + static_cast<int>(s) - 1, a.neg} : poly_float<N> {r, a.e + static_cast<int>(s), a.neg};
}

// a * k for k = first, first + step, ... up to last, with the factors gathered in one word while their product is
// below 2^63
template <int N>
constexpr auto pf_mul_range(poly_float<N> a, const std::uint64_t first, const std::uint64_t last, const std::uint64_t step) noexcept -> poly_float<N>
{
    std::uint64_t c {1U};
    for (std::uint64_t k {first}; k <= last; k += step)
    {
        if (128 - countl_zero(c) - countl_zero(k) > 63)
        {
            a = pf_mul_u(a, c);
            c = 1U;
        }
        c *= k;
    }
    return pf_mul_u(a, c);
}

// c as a float, for 0 < c < 2^63
template <int N>
constexpr auto pf_u(const std::uint64_t c) noexcept -> poly_float<N>
{
    poly_float<N> r {};
    const int b {64 - countl_zero(c)};
    r.m.w[N - 1] = c << (63 - b);
    r.e = b - 1;
    return r;
}

// a + b, or a - b for sub
template <int N>
constexpr auto pf_add(poly_float<N> a, poly_float<N> b, const bool sub) noexcept -> poly_float<N>
{
    b.neg = b.neg != sub;
    if (pf_is_zero(b))
    {
        return a;
    }
    if (pf_is_zero(a))
    {
        return b;
    }
    if (a.e < b.e)
    {
        const auto t {a};
        a = b;
        b = t;
    }
    const auto bm {fx_shift(b.m, b.e - a.e)};
    if (a.neg == b.neg)
    {
        return pf_half(fx_add(a.m, bm), a.e, a.neg);
    }
    return fx_less(a.m, bm) ? pf_norm(fx_sub(bm, a.m), a.e, b.neg) : pf_norm(fx_sub(a.m, bm), a.e, a.neg);
}

template <int N>
constexpr auto pf_recip(const poly_float<N>& a) noexcept -> poly_float<N>
{
    return pf_norm(fx_recip(a.m), -a.e, a.neg);
}

// r * b^n by squaring
template <int N>
constexpr auto pf_mul_pow(poly_float<N> r, poly_float<N> b, unsigned n) noexcept -> poly_float<N>
{
    while (n != 0U)
    {
        if ((n & 1U) != 0U)
        {
            r = pf_mul(r, b);
        }
        n >>= 1U;
        if (n != 0U)
        {
            b = pf_mul(b, b);
        }
    }
    return r;
}

// 10^k for |k| <= 38 from the table, with an error below one unit, and e = floor(k log2(10)) = floor(1701k / 512)
template <int N>
constexpr auto pf_pow10_small(const int k) noexcept -> std::enable_if_t<(N <= 3), poly_float<N>>
{
    return poly_float<N> {fx_top<N>(fx_table::pow10_bin[k + 38]), k >= 0 ? (k * 1701) >> 9 : -((511 - k * 1701) >> 9), false};
}

// The same in more words from 10^|k|, and its reciprocal for k < 0
template <int N>
constexpr auto pf_pow10_small(const int k) noexcept -> std::enable_if_t<(N > 3), poly_float<N>>
{
    const auto t {pf_from<N>(pow10(static_cast<u128>(k < 0 ? -k : k)))};
    return k < 0 ? pf_recip(t) : t;
}

// 10^k with a relative error below 2 units for |k| < 2^20. Each square doubles the error before it, so squaring gives
// about |k| units, and a reciprocal adds some: in one word more they stay below one unit of N words.
template <int N>
constexpr auto pf_pow10(const int k) noexcept -> poly_float<N>
{
    const auto n {static_cast<unsigned>(k < 0 ? -k : k)};
    if (n <= 38U && (N <= 3 || k >= 0))
    {
        return pf_pow10_small<N>(k);
    }
    auto r {n <= 38U ? pf_pow10_small<N + 1>(k) : pf_mul_pow(poly_float<N + 1> {fx_one<N + 1>(), 0, false}, pf_from<N + 1>(u128 {10U}), n)};
    r = k < 0 && n > 38U ? pf_recip(r) : r;
    return poly_float<N> {fx_top<N>(r.m), r.e, r.neg};
}

// (2m - 1)!! (1 - x^2)^(m/2) with a relative error below 16m + 32 units, from (10^q - sig) (10^q + sig) / 10^2q
// for x = sig * 10^-q where 10^q fits, with ten = 10^-2q, or else 1 - x^2 with x below 10^-4
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto pf_legendre_scale(const unsigned m, const u128& sig, const int e, const poly_float<N>& x, const poly_float<N>& ten) noexcept -> poly_float<N>
{
    const poly_float<N> one {fx_one<N>(), 0, false};
    const int q {e < 0 ? -e : 0};
    const auto t {pow10(static_cast<u128>(q <= 38 ? q : 0))};
    const auto y {q <= 38 ? pf_mul(pf_mul(pf_from<N>(t - sig), pf_from<N>(t + sig)), ten) : pf_add(one, pf_mul(x, x), true)};
    // (2m - 1)!! in one word up to m = 16
    std::uint64_t w {1U};
    for (std::uint64_t k {3}; k < 2U * std::uint64_t {m} && k < 32U; k += 2U)
    {
        w *= k;
    }
    auto r {m <= 16U ? pf_u<N>(w) : pf_mul_range(one, 1U, 2U * std::uint64_t {m}, 2U)};
    r = pf_mul_pow(r, y, m / 2U);
    if ((m & 1U) != 0U)
    {
        const bool odd {(y.e & 1) != 0};
        r = pf_mul(r, pf_norm(fx_sqrt(odd ? fx_shl(y.m, 1U) : y.m), (y.e - (odd ? 1 : 0)) / 2, false));
    }
    return r;
}

// An upper bound m * 2^e
struct poly_bound
{
    std::uint64_t m;
    int e;
};

// v * 2^e rounded up to a mantissa of at most 2^31, so that products and sums fit in 64 bits
constexpr auto pb_make(const std::uint64_t v, const int e) noexcept -> poly_bound
{
    const int bits {64 - countl_zero(v)};
    if (bits <= 31)
    {
        return {v, e};
    }
    const int s {bits - 31};
    return {(v >> s) + ((v & ((UINT64_C(1) << s) - 1U)) != 0U ? 1U : 0U), e + s};
}

constexpr auto pb_mul(const poly_bound& a, const poly_bound& b) noexcept -> poly_bound
{
    return pb_make(a.m * b.m, a.e + b.e);
}

constexpr auto pb_add(poly_bound a, poly_bound b) noexcept -> poly_bound
{
    if (a.m == 0U || (b.m != 0U && a.e < b.e))
    {
        const auto t {a};
        a = b;
        b = t;
    }
    if (b.m == 0U)
    {
        return a;
    }
    const int d {a.e - b.e};
    return d >= 32 ? pb_make(a.m + 1U, a.e) : pb_make((a.m << d) + b.m, b.e);
}

// a1 b1 + a2 b2 rounded up, for products below 2^63
constexpr auto pb_dot(const poly_bound& a1, const poly_bound& b1, const poly_bound& a2, const poly_bound& b2) noexcept -> poly_bound
{
    auto p {a1.m * b1.m};
    auto e {a1.e + b1.e};
    auto q {a2.m * b2.m};
    auto f {a2.e + b2.e};
    if (p == 0U || (q != 0U && e < f))
    {
        const auto t {p};
        p = q;
        q = t;
        const int g {e};
        e = f;
        f = g;
    }
    if (q == 0U)
    {
        return pb_make(p, e);
    }
    return pb_make(p + (e - f >= 63 ? 1U : (q >> (e - f)) + 1U), e);
}

// A coefficient as a bound, kept whole below 2^32 for pb_dot
constexpr auto pb_coef(const std::uint64_t v) noexcept -> poly_bound
{
    return v < (UINT64_C(1) << 32U) ? poly_bound {v, 0} : pb_make(v, 0);
}

template <int N>
constexpr auto pb_of(const poly_float<N>& a) noexcept -> poly_bound
{
    return pf_is_zero(a) ? poly_bound {0U, 0} : poly_bound {(a.m.w[N - 1] >> 32U) + 1U, a.e - 30};
}

// A bound as an integer, at most 2^126
constexpr auto pb_int(const poly_bound& a) noexcept -> u128
{
    if (a.e >= 0)
    {
        return a.e > 94 ? u128 {1U} << 126U : static_cast<u128>(a.m) << a.e;
    }
    return a.e <= -32 ? u128 {1U} : static_cast<u128>((a.m >> -a.e) + 1U);
}

// a, or -a for neg, modulo 2^(64N)
template <int N>
constexpr auto poly_cneg(fx<N> a, const bool neg) noexcept -> fx<N>
{
    const std::uint64_t mask {neg ? UINT64_MAX : 0U};
    std::uint64_t c {neg ? 1U : 0U};
    BOOST_DECIMAL_FX_UNROLL
    for (int i {}; i < N; ++i)
    {
        const std::uint64_t v {(a.w[i] ^ mask) + c};
        c = v < c ? 1U : 0U;
        a.w[i] = v;
    }
    return a;
}

// a * n * 2^-s for 64 <= s, truncated, out of line with its arguments by value so that they stay in registers
template <int N>
constexpr auto poly_mul_shift_far(const fx<N> a, const std::uint64_t n, const int s) noexcept -> fx<N>
{
    fx<N + 1> p {};
    const auto carry {fx_mul_add(fx_make_span<N>(p.w), fx_make_span(a.w), n)};
    p.w[N] = carry;
    p = fx_shift(p, -s);
    fx<N> r {};
    for (int i {}; i < N; ++i)
    {
        r.w[i] = p.w[i];
    }
    return r;
}

// a * n * 2^-s for a in one word, truncated, for s >= 0 and a result below 2
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_mul_shift1(const std::uint64_t a, const std::uint64_t n, const int s) noexcept -> std::uint64_t
{
    std::uint64_t hi {};
    const auto lo {boost::int128::detail::umul(a, n, hi)};
    if (s >= 64)
    {
        return s >= 128 ? 0U : hi >> static_cast<unsigned>(s - 64);
    }
    const auto b {static_cast<unsigned>(s)};
    return (lo >> b) | ((hi << 1U) << (63U - b));
}

// 1/n! for n <= 20, normalized from the table, where its leading one is in the top word
template <int N>
constexpr auto pf_inv_factorial(const unsigned n) noexcept -> poly_float<N>
{
    const auto& t {fx_table::inv_factorial[n]};
    const int z {countl_zero(t.w[2]) - 1};
    return {fx_top<N>(fx_extend<(N > 3 ? N : 3)>(z == 0 ? t : fx_shl(t, static_cast<unsigned>(z)))), -z, false};
}

// The factor f that turns R_n into P: 1 / n! and, for legendre of order m, times (2m - 1)!! (1 - x^2)^(m/2), with
// a relative error below rho u
template <int N>
struct poly_factor
{
    poly_float<N> f;
    std::uint64_t rho;
};

// n! in one word, for n <= 20
constexpr auto poly_factorial(const unsigned n) noexcept -> std::uint64_t
{
    std::uint64_t w {1U};
    for (std::uint64_t k {2}; k <= n; ++k)
    {
        w *= k;
    }
    return w;
}

// 1 / n! in more than two words, or for n > 20
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_inverse_factorial(const unsigned n) noexcept -> poly_float<N>
{
    return pf_recip(n <= 20U ? pf_u<N>(poly_factorial(n)) : pf_mul_range(poly_float<N> {fx_one<N>(), 0, false}, 2U, n, 1U));
}

template <int N, bool Assoc>
constexpr auto poly_factor_of(const unsigned n, const unsigned m, const u128& sig, const int e, const poly_float<N>& x) noexcept -> poly_factor<N>
{
    // In one or two words 1/n! comes from the table, which keeps at least 128 bits of it up to n = 20
    poly_factor<N> r {N <= 2 && n <= 20U ? pf_inv_factorial<N>(n) : poly_inverse_factorial<N>(n), std::uint64_t {n} + 4U};
    if (fx_is(Assoc))
    {
        // The power of ten returns before the scale starts, so that the stack holds one of them only
        const auto ten {pf_pow10<N>(e < 0 && e >= -38 ? 2 * e : 0)};
        r.f = pf_mul(r.f, pf_legendre_scale(m, sig, e, x, ten));
        r.rho += 16U * std::uint64_t {m} + 32U;
    }
    return r;
}

// The digits of a result: d * 10^e10 with 38 or 39 digits and an error below units. e10 is apart, as smaller members
// after the 128-bit ones would pad the struct.
struct poly_out
{
    u128 d;
    u128 units;
};

// x = sig * 10^e with the sign neg
struct poly_arg
{
    u128 sig;
    int e;
    bool neg;
};

// An approximation r.d * 10^e10 of |P| with the sign neg
struct poly_estimate
{
    poly_out r;
    int e10;
    bool neg;
};

// The digits d * 10^e10 with the sign neg that the resolver gives
struct poly_decimal
{
    u128 d;
    int e10;
    bool neg;
};

// R_n in N words, with a bound of its error in err: the error of R_(k+1) is below |a x + b| times that of R_k, plus c
// times that of R_(k-1), plus the rounding of the step
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_eval_loop(const poly_kind kind, const unsigned n, const unsigned m, const poly_float<N>& x, poly_bound& err) noexcept -> poly_float<N>
{
    const poly_bound u {1U, -(64 * N - 8)};
    const auto bx {pb_of(x)};
    fx<N> f0 {};
    auto f1 {fx_shr(fx_one<N>(), 1U)};
    int d0 {};
    int d1 {1};
    poly_bound bnd0 {0U, 0};
    poly_bound bnd1 {1U, 0};
    // R_k = S_k 2^d_k with 2^d_k <= 8 B_k. For big = |a x| + |b| with a margin for x, a step has a rounding error below
    // u (44 big B_k + 3 c B_(k-1)), and R_k an error below 47 k u B_k for B_(k+1) = big B_k + c B_(k-1) >= |R_(k+1)|
    const auto bxm {pb_add(bx, pb_mul(bx, poly_bound {1U, -40}))};
    for (std::uint64_t k {}; k < n; ++k)
    {
        const auto s {poly_coeffs(kind, k, m)};
        auto coef {pf_mul_u(x, s.a)};
        coef.neg = coef.neg != s.a_neg;
        if (s.b != 0U)
        {
            coef = pf_add(coef, pf_u<N>(s.b), false);
        }
        const auto big {pb_dot(pb_coef(s.a), bxm, pb_coef(s.b), poly_bound {1U, 0})};
        const auto bnd2 {pb_dot(big, bnd1, pb_coef(s.c), bnd0)};
        const bool n1 {(f1.w[N - 1] >> 63U) != 0U};
        const bool n0 {(f0.w[N - 1] >> 63U) != 0U};
        const auto a1 {poly_cneg(f1, n1)};
        const auto a0 {poly_cneg(f0, n0)};
        const auto sc {static_cast<unsigned>(65 - countl_zero(s.c))};
        // Each term is below 2^(d2 - 1), and a zero takes no part
        const int l1 {fx_countl_zero(a1)};
        const int l0 {fx_countl_zero(a0)};
        const int e1 {l1 == 64 * N ? (std::numeric_limits<int>::min)() / 4 : coef.e + d1 + 3 - l1};
        const int e0 {l0 == 64 * N ? (std::numeric_limits<int>::min)() / 4 : static_cast<int>(sc) + d0 + 1 - l0};
        const int d2 {(e1 > e0 ? e1 : e0) + 1};
        const auto t1 {fx_shift(fx_mul(coef.m, a1), d1 + coef.e - d2)};
        const auto t2 {fx_shift(fx_mul_shr(a0, s.c, sc), d0 + static_cast<int>(sc) - d2)};
        const auto f2 {fx_add(poly_cneg(t1, n1 != coef.neg), poly_cneg(t2, !n0))};
        f0 = f1;
        f1 = f2;
        d0 = d1;
        d1 = d2;
        bnd0 = bnd1;
        bnd1 = bnd2;
    }
    const bool fneg {(f1.w[N - 1] >> 63U) != 0U};
    err = pb_mul(pb_mul(u, pb_make(47U * std::uint64_t {n}, 0)), bnd1);
    return pf_norm(poly_cneg(f1, fneg), d1, fneg);
}

// P(x) for x = sig * 10^e in N words, with the sign neg and amb set where the error can reach a rounding boundary. The
// recurrence, the factor and the powers of ten run in turns, so that the stack holds one of them only.
template <int N, bool Assoc>
constexpr auto poly_eval(const poly_kind kind, const unsigned n, const unsigned m, const u128& sig, const int e, const bool xneg, const int p, int& e10,
                         bool& neg, bool& amb) noexcept -> poly_out
{
    const poly_bound u {1U, -(64 * N - 8)};
    const auto x {pf_mul(pf_from<N>(sig, xneg), pf_pow10<N>(e))};
    poly_bound err {};
    auto value {poly_eval_loop<N>(kind, n, m, x, err)};
    if (kind != poly_kind::hermite)
    {
        const auto q {poly_factor_of<N, Assoc>(n, m, sig, e, x)};
        value = pf_mul(value, q.f);
        err = pb_add(pb_mul(pb_mul(err, pb_of(q.f)), pb_make((UINT64_C(1) << 40U) + 1U, -40)), pb_mul(pb_mul(u, pb_make(q.rho, 0)), pb_of(value)));
    }

    // A zero value leaves |P| at most err < 10^(t + 1): the units saturate, and the exact integers decide from there
    poly_out out {0U, 0U};
    neg = value.neg;
    amb = true;
    if (pf_is_zero(value))
    {
        e10 = fx_floor_log10_2(err.e + 64 - countl_zero(err.m)) - 35;
        out.units = u128 {1U} << 126U;
        return out;
    }

    // |value| in [2^E, 2^(E + 1)) with 10^t <= 2^E < 10^(t + 1), or t one less: |value| * 10^(37 - t) is in
    // [10^37, 2.1 * 10^38)
    const int t {fx_floor_log10_2(value.e)};
    const int k10 {37 - t};
    const auto ten {pf_pow10<N>(k10)};
    const auto v {pf_mul(value, ten)};
    u128 hi {};
    hi.high = v.m.w[N - 1];
    hi.low = v.m.w[N - 2];
    // v = hi * 2^(v.e - 126), with the words below hi left out
    out.d = v.e >= 126 ? hi << (v.e - 126) : hi >> (126 - v.e);
    e10 = -k10;

    // err * 10^k10 + |v| (2 + 8 <= 40) units, and 4 for the words left out
    auto total {pb_add(pb_mul(err, pb_of(ten)), pb_mul(pb_mul(u, pb_make(40U, 0)), pb_of(v)))};
    const auto units {pb_int(total) + 4U};
    // units saturates at 2^126, which is at least h
    const auto h {pow10(static_cast<u128>(37 - p)) * 5U};
    const auto r {out.d % h};
    out.units = units;
    amb = units >= h || r <= units || r + units + 1U >= h;
    return out;
}

template <bool b>
struct poly_table_imp
{
    // ceil(256 log2(1 + (t + 1) / 64)) at t
    static constexpr std::uint16_t lg[64] = {
        UINT16_C(6), UINT16_C(12), UINT16_C(17), UINT16_C(23), UINT16_C(28), UINT16_C(34), UINT16_C(39), UINT16_C(44), UINT16_C(49), UINT16_C(54), UINT16_C(59), UINT16_C(64), UINT16_C(69), UINT16_C(74), UINT16_C(78), UINT16_C(83),
        UINT16_C(88), UINT16_C(92), UINT16_C(97), UINT16_C(101), UINT16_C(105), UINT16_C(110), UINT16_C(114), UINT16_C(118), UINT16_C(122), UINT16_C(126), UINT16_C(130), UINT16_C(135), UINT16_C(139), UINT16_C(142), UINT16_C(146), UINT16_C(150),
        UINT16_C(154), UINT16_C(158), UINT16_C(162), UINT16_C(165), UINT16_C(169), UINT16_C(173), UINT16_C(176), UINT16_C(180), UINT16_C(183), UINT16_C(187), UINT16_C(190), UINT16_C(194), UINT16_C(197), UINT16_C(201), UINT16_C(204), UINT16_C(207),
        UINT16_C(210), UINT16_C(214), UINT16_C(217), UINT16_C(220), UINT16_C(223), UINT16_C(226), UINT16_C(230), UINT16_C(233), UINT16_C(236), UINT16_C(239), UINT16_C(242), UINT16_C(245), UINT16_C(248), UINT16_C(251), UINT16_C(254), UINT16_C(256)
    };

    // ceil(256 log2(1 + 2^(-16j / 256))) at j
    static constexpr std::uint16_t add[160] = {
        UINT16_C(256), UINT16_C(249), UINT16_C(241), UINT16_C(233), UINT16_C(226), UINT16_C(219), UINT16_C(212), UINT16_C(205), UINT16_C(198), UINT16_C(191), UINT16_C(185), UINT16_C(179), UINT16_C(173), UINT16_C(167), UINT16_C(161), UINT16_C(156),
        UINT16_C(150), UINT16_C(145), UINT16_C(140), UINT16_C(135), UINT16_C(130), UINT16_C(125), UINT16_C(121), UINT16_C(117), UINT16_C(112), UINT16_C(108), UINT16_C(104), UINT16_C(100), UINT16_C(97), UINT16_C(93), UINT16_C(90), UINT16_C(86),
        UINT16_C(83), UINT16_C(80), UINT16_C(77), UINT16_C(74), UINT16_C(71), UINT16_C(68), UINT16_C(66), UINT16_C(63), UINT16_C(61), UINT16_C(58), UINT16_C(56), UINT16_C(54), UINT16_C(52), UINT16_C(50), UINT16_C(48), UINT16_C(46),
        UINT16_C(44), UINT16_C(42), UINT16_C(41), UINT16_C(39), UINT16_C(37), UINT16_C(36), UINT16_C(34), UINT16_C(33), UINT16_C(32), UINT16_C(31), UINT16_C(29), UINT16_C(28), UINT16_C(27), UINT16_C(26), UINT16_C(25), UINT16_C(24),
        UINT16_C(23), UINT16_C(22), UINT16_C(21), UINT16_C(20), UINT16_C(19), UINT16_C(19), UINT16_C(18), UINT16_C(17), UINT16_C(16), UINT16_C(16), UINT16_C(15), UINT16_C(15), UINT16_C(14), UINT16_C(13), UINT16_C(13), UINT16_C(12),
        UINT16_C(12), UINT16_C(11), UINT16_C(11), UINT16_C(10), UINT16_C(10), UINT16_C(10), UINT16_C(9), UINT16_C(9), UINT16_C(9), UINT16_C(8), UINT16_C(8), UINT16_C(8), UINT16_C(7), UINT16_C(7), UINT16_C(7), UINT16_C(6),
        UINT16_C(6), UINT16_C(6), UINT16_C(6), UINT16_C(6), UINT16_C(5), UINT16_C(5), UINT16_C(5), UINT16_C(5), UINT16_C(5), UINT16_C(4), UINT16_C(4), UINT16_C(4), UINT16_C(4), UINT16_C(4), UINT16_C(4), UINT16_C(4),
        UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(3), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2),
        UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(2), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1),
        UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1), UINT16_C(1)
    };

    // floor(256 log2(k)) + 1 at k, and 0 at 0
    static constexpr std::uint16_t lgk[256] = {
        UINT16_C(0), UINT16_C(1), UINT16_C(257), UINT16_C(406), UINT16_C(513), UINT16_C(595), UINT16_C(662), UINT16_C(719), UINT16_C(769), UINT16_C(812), UINT16_C(851), UINT16_C(886), UINT16_C(918), UINT16_C(948), UINT16_C(975), UINT16_C(1001),
        UINT16_C(1025), UINT16_C(1047), UINT16_C(1068), UINT16_C(1088), UINT16_C(1107), UINT16_C(1125), UINT16_C(1142), UINT16_C(1159), UINT16_C(1174), UINT16_C(1189), UINT16_C(1204), UINT16_C(1218), UINT16_C(1231), UINT16_C(1244), UINT16_C(1257), UINT16_C(1269),
        UINT16_C(1281), UINT16_C(1292), UINT16_C(1303), UINT16_C(1314), UINT16_C(1324), UINT16_C(1334), UINT16_C(1344), UINT16_C(1354), UINT16_C(1363), UINT16_C(1372), UINT16_C(1381), UINT16_C(1390), UINT16_C(1398), UINT16_C(1406), UINT16_C(1415), UINT16_C(1422),
        UINT16_C(1430), UINT16_C(1438), UINT16_C(1445), UINT16_C(1453), UINT16_C(1460), UINT16_C(1467), UINT16_C(1474), UINT16_C(1481), UINT16_C(1487), UINT16_C(1494), UINT16_C(1500), UINT16_C(1506), UINT16_C(1513), UINT16_C(1519), UINT16_C(1525), UINT16_C(1531),
        UINT16_C(1537), UINT16_C(1542), UINT16_C(1548), UINT16_C(1553), UINT16_C(1559), UINT16_C(1564), UINT16_C(1570), UINT16_C(1575), UINT16_C(1580), UINT16_C(1585), UINT16_C(1590), UINT16_C(1595), UINT16_C(1600), UINT16_C(1605), UINT16_C(1610), UINT16_C(1614),
        UINT16_C(1619), UINT16_C(1624), UINT16_C(1628), UINT16_C(1633), UINT16_C(1637), UINT16_C(1641), UINT16_C(1646), UINT16_C(1650), UINT16_C(1654), UINT16_C(1658), UINT16_C(1662), UINT16_C(1666), UINT16_C(1671), UINT16_C(1675), UINT16_C(1678), UINT16_C(1682),
        UINT16_C(1686), UINT16_C(1690), UINT16_C(1694), UINT16_C(1698), UINT16_C(1701), UINT16_C(1705), UINT16_C(1709), UINT16_C(1712), UINT16_C(1716), UINT16_C(1719), UINT16_C(1723), UINT16_C(1726), UINT16_C(1730), UINT16_C(1733), UINT16_C(1737), UINT16_C(1740),
        UINT16_C(1743), UINT16_C(1746), UINT16_C(1750), UINT16_C(1753), UINT16_C(1756), UINT16_C(1759), UINT16_C(1762), UINT16_C(1766), UINT16_C(1769), UINT16_C(1772), UINT16_C(1775), UINT16_C(1778), UINT16_C(1781), UINT16_C(1784), UINT16_C(1787), UINT16_C(1790),
        UINT16_C(1793), UINT16_C(1795), UINT16_C(1798), UINT16_C(1801), UINT16_C(1804), UINT16_C(1807), UINT16_C(1809), UINT16_C(1812), UINT16_C(1815), UINT16_C(1818), UINT16_C(1820), UINT16_C(1823), UINT16_C(1826), UINT16_C(1828), UINT16_C(1831), UINT16_C(1833),
        UINT16_C(1836), UINT16_C(1839), UINT16_C(1841), UINT16_C(1844), UINT16_C(1846), UINT16_C(1849), UINT16_C(1851), UINT16_C(1854), UINT16_C(1856), UINT16_C(1858), UINT16_C(1861), UINT16_C(1863), UINT16_C(1866), UINT16_C(1868), UINT16_C(1870), UINT16_C(1873),
        UINT16_C(1875), UINT16_C(1877), UINT16_C(1880), UINT16_C(1882), UINT16_C(1884), UINT16_C(1886), UINT16_C(1889), UINT16_C(1891), UINT16_C(1893), UINT16_C(1895), UINT16_C(1897), UINT16_C(1899), UINT16_C(1902), UINT16_C(1904), UINT16_C(1906), UINT16_C(1908),
        UINT16_C(1910), UINT16_C(1912), UINT16_C(1914), UINT16_C(1916), UINT16_C(1918), UINT16_C(1920), UINT16_C(1922), UINT16_C(1925), UINT16_C(1927), UINT16_C(1929), UINT16_C(1931), UINT16_C(1933), UINT16_C(1934), UINT16_C(1936), UINT16_C(1938), UINT16_C(1940),
        UINT16_C(1942), UINT16_C(1944), UINT16_C(1946), UINT16_C(1948), UINT16_C(1950), UINT16_C(1952), UINT16_C(1954), UINT16_C(1955), UINT16_C(1957), UINT16_C(1959), UINT16_C(1961), UINT16_C(1963), UINT16_C(1965), UINT16_C(1966), UINT16_C(1968), UINT16_C(1970),
        UINT16_C(1972), UINT16_C(1974), UINT16_C(1975), UINT16_C(1977), UINT16_C(1979), UINT16_C(1981), UINT16_C(1982), UINT16_C(1984), UINT16_C(1986), UINT16_C(1987), UINT16_C(1989), UINT16_C(1991), UINT16_C(1993), UINT16_C(1994), UINT16_C(1996), UINT16_C(1998),
        UINT16_C(1999), UINT16_C(2001), UINT16_C(2002), UINT16_C(2004), UINT16_C(2006), UINT16_C(2007), UINT16_C(2009), UINT16_C(2011), UINT16_C(2012), UINT16_C(2014), UINT16_C(2015), UINT16_C(2017), UINT16_C(2018), UINT16_C(2020), UINT16_C(2022), UINT16_C(2023),
        UINT16_C(2025), UINT16_C(2026), UINT16_C(2028), UINT16_C(2029), UINT16_C(2031), UINT16_C(2032), UINT16_C(2034), UINT16_C(2035), UINT16_C(2037), UINT16_C(2038), UINT16_C(2040), UINT16_C(2041), UINT16_C(2043), UINT16_C(2044), UINT16_C(2046), UINT16_C(2047)
    };
};

template <bool b>
constexpr std::uint16_t poly_table_imp<b>::lg[64];

template <bool b>
constexpr std::uint16_t poly_table_imp<b>::add[160];

template <bool b>
constexpr std::uint16_t poly_table_imp<b>::lgk[256];

using poly_table = poly_table_imp<true>;

// An upper bound of 256 log2(v) for v >= 1, from the six bits after the leading one
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_lg256(const std::uint64_t v) noexcept -> int
{
    const int z {countl_zero(v)};
    return 256 * (63 - z) + poly_table::lg[((v << static_cast<unsigned>(z)) >> 57U) & 63U];
}

// An upper bound of 256 log2(2^(a/256) + 2^(b/256)): 256 log2(1 + 2^(-d/256)) falls as d = |a - b| grows, and is
// below 1 from d = 2560
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_add256(const int a, const int b) noexcept -> int
{
    const int d {a > b ? a - b : b - a};
    return (a > b ? a : b) + (d < 2560 ? poly_table::add[d >> 4] : 1);
}

// An upper bound of 256 log2 |a| as poly_lg256 for a nonzero float
template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pf_lg256(const poly_float<N>& a) noexcept -> int
{
    return 256 * a.e + poly_table::lg[(a.m.w[N - 1] >> 56U) & 63U];
}

// The 256 log2 bound of zero
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int poly_none {(std::numeric_limits<int>::min)() / 8};

// g_(k+1) as an upper bound of 256 log2 B_(k+1) from g_k and g_(k-1) for |x| < 2^(lx / 256), with the coefficients of
// poly_coeffs from lgk for n + m <= 128, and d_(k+1) = ceil(g_(k+1) / 256) + 1
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_grow256(const poly_kind kind, const std::uint64_t k, const std::uint64_t m, const int lx, const bool xz, int& g0, int& g1) noexcept -> int
{
    const auto& t {poly_table::lgk};
    const bool lag {kind == poly_kind::laguerre};
    const int la {xz ? poly_none : t[kind == poly_kind::hermite ? 2U : lag ? 1U : 2U * k + 2U * m + 1U] + lx};
    const int l {!lag ? la : la == poly_none ? t[2U * k + m + 1U] : poly_add256(la, t[2U * k + m + 1U])};
    const int lc {t[kind == poly_kind::hermite ? 2U : k + (lag ? m : 2U * m)] + t[k]};
    const int g2 {k == 0U ? l + g1 : poly_add256(l + g1, lc + g0)};
    g0 = g1;
    g1 = g2;
    return (g2 >= 0 ? (g2 + 255) / 256 : -(-g2 / 256)) + 1;
}

// The loop of poly_try: R_n = f 2^d with B_n <= 2^(g / 256) <= 2^(d - 1)
template <int N>
struct poly_run
{
    fx<N> f;
    int g;
    int d;
};

// The loop of poly_try in one word for each kind, with plain words
template <poly_kind kind>
constexpr auto poly_loop1(const unsigned n, const unsigned m, const poly_float<1>& x) noexcept -> poly_run<1>
{
    // B_k = 2^(g_k / 256) with g_k from upper bounds of 256 log2, and 2^(d_k - 1) >= B_k. |x| < 2^(lx / 256), and
    // lgk also covers a margin of 2^-40.
    const int lx {pf_lg256(x)};
    const bool xz {pf_is_zero(x)};
    const std::uint64_t xm {x.m.w[0]};
    int g0 {poly_none};
    int g1 {};
    std::uint64_t f0 {};
    std::uint64_t f1 {fx_shr(fx_one<1>(), 1U).w[0]};
    int d0 {};
    int d1 {1};
    for (std::uint64_t k {}; k < n; ++k)
    {
        const auto s {poly_coeffs(kind, k, m)};
        const int d2 {poly_grow256(kind, k, m, lx, xz, g0, g1)};
        const bool n1 {(f1 >> 63U) != 0U};
        const bool n0 {(f0 >> 63U) != 0U};
        const std::uint64_t a1 {n1 ? 0U - f1 : f1};
        const std::uint64_t a0 {n0 ? 0U - f0 : f0};
        // a x R_k, b R_k and c R_(k-1) in units of 2^d2, each with the factor 2 in n and 1 more in the shift
        std::uint64_t t {};
        if (!xz)
        {
            std::uint64_t hi {};
            const auto lo {boost::int128::detail::umul(xm, a1, hi)};
            t = poly_mul_shift1((lo >> 62U) + (hi << 2U), 2U * s.a, d2 - d1 - x.e + 1);
            t = n1 != (x.neg != s.a_neg) ? 0U - t : t;
        }
        if (s.b != 0U)
        {
            const auto v {poly_mul_shift1(a1, 2U * s.b, d2 - d1 + 1)};
            t += n1 ? 0U - v : v;
        }
        if (s.c != 0U)
        {
            const auto v {poly_mul_shift1(a0, 2U * s.c, d2 - d0 + 1)};
            t += n0 ? v : 0U - v;
        }
        f0 = f1;
        f1 = t;
        d0 = d1;
        d1 = d2;
    }
    fx<1> f {};
    f.w[0] = f1;
    return {f, g1, d1};
}

// One word has no other laguerre loop, as it runs past degree 11 only for x < 0
constexpr auto poly_loop(const poly_kind kind, const unsigned n, const unsigned m, const poly_float<1>& x, const bool) noexcept -> poly_run<1>
{
    return kind == poly_kind::hermite ? poly_loop1<poly_kind::hermite>(n, m, x)
         : kind == poly_kind::legendre ? poly_loop1<poly_kind::legendre>(n, m, x)
         : poly_loop1<poly_kind::laguerre>(n, m, x);
}

// p = a * n for a in two words, and p * 2^-s truncated to two words, for s >= 0
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_mul_shift2(const std::uint64_t lo, const std::uint64_t hi, const std::uint64_t n, const int s, std::uint64_t& rl, std::uint64_t& rh) noexcept -> void
{
    std::uint64_t c {};
    const auto p0 {mul_add(lo, n, 0U, c)};
    const auto p1 {mul_add(hi, n, 0U, c)};
    const auto b {static_cast<unsigned>(s) & 63U};
    if (s >= 64)
    {
        // Whole words leave first, in registers: words that come back through memory stall their loads
        const std::uint64_t x0 {s < 128 ? p1 : s < 192 ? c : 0U};
        const std::uint64_t x1 {s < 128 ? c : 0U};
        rl = (x0 >> b) | ((x1 << 1U) << (63U - b));
        rh = x1 >> b;
        return;
    }
    rl = (p0 >> b) | ((p1 << 1U) << (63U - b));
    rh = (p1 >> b) | ((c << 1U) << (63U - b));
}

// lo, hi negated modulo 2^128 for neg
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_cneg2(std::uint64_t& lo, std::uint64_t& hi, const bool neg) noexcept -> void
{
    const std::uint64_t mask {neg ? UINT64_MAX : 0U};
    lo = (lo ^ mask) + (neg ? 1U : 0U);
    hi = (hi ^ mask) + (neg && lo == 0U ? 1U : 0U);
}

// lo, hi plus vl, vh modulo 2^128
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_add2(std::uint64_t& lo, std::uint64_t& hi, const std::uint64_t vl, const std::uint64_t vh) noexcept -> void
{
    lo += vl;
    hi += vh + (lo < vl ? 1U : 0U);
}

// x * a in two words as in fx_mul_body, times 2^2 in rl, rh
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_xmul2(const std::uint64_t xl, const std::uint64_t xh, const std::uint64_t al, const std::uint64_t ah, std::uint64_t& rl,
                                                     std::uint64_t& rh) noexcept -> void
{
    std::uint64_t c {};
    const auto p1 {mul_add(xl, ah, 0U, c)};
    std::uint64_t p2 {c};
    c = 0U;
    const auto q1 {mul_add(xh, al, p1, c)};
    p2 = mul_add(xh, ah, p2, c);
    rl = (q1 >> 62U) | (p2 << 2U);
    rh = (p2 >> 62U) | (c << 2U);
}

// p = a * n for a in three words, and p * 2^-s truncated to three words, for s >= 0
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_mul_shift3(const std::uint64_t a0, const std::uint64_t a1, const std::uint64_t a2, const std::uint64_t n, const int s,
                                                          std::uint64_t& r0, std::uint64_t& r1, std::uint64_t& r2) noexcept -> void
{
    std::uint64_t c {};
    const auto p0 {mul_add(a0, n, 0U, c)};
    const auto p1 {mul_add(a1, n, 0U, c)};
    const auto p2 {mul_add(a2, n, 0U, c)};
    const auto b {static_cast<unsigned>(s) & 63U};
    if (s >= 64)
    {
        // Whole words leave first, as in poly_mul_shift2
        const std::uint64_t x0 {s < 128 ? p1 : s < 192 ? p2 : s < 256 ? c : 0U};
        const std::uint64_t x1 {s < 128 ? p2 : s < 192 ? c : 0U};
        const std::uint64_t x2 {s < 128 ? c : 0U};
        r0 = (x0 >> b) | ((x1 << 1U) << (63U - b));
        r1 = (x1 >> b) | ((x2 << 1U) << (63U - b));
        r2 = x2 >> b;
        return;
    }
    r0 = (p0 >> b) | ((p1 << 1U) << (63U - b));
    r1 = (p1 >> b) | ((p2 << 1U) << (63U - b));
    r2 = (p2 >> b) | ((c << 1U) << (63U - b));
}

// a0, a1, a2 negated modulo 2^192 for neg
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_cneg3(std::uint64_t& a0, std::uint64_t& a1, std::uint64_t& a2, const bool neg) noexcept -> void
{
    const std::uint64_t mask {neg ? UINT64_MAX : 0U};
    a0 = (a0 ^ mask) + (neg ? 1U : 0U);
    const std::uint64_t c1 {neg && a0 == 0U ? 1U : 0U};
    a1 = (a1 ^ mask) + c1;
    a2 = (a2 ^ mask) + (c1 != 0U && a1 == 0U ? 1U : 0U);
}

// a0, a1, a2 plus v0, v1, v2 modulo 2^192
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_add3(std::uint64_t& a0, std::uint64_t& a1, std::uint64_t& a2, const std::uint64_t v0, const std::uint64_t v1, const std::uint64_t v2) noexcept -> void
{
    const u128 v {v1, v0};
    const auto r {u128 {a1, a0} + v};
    a2 += v2 + (r < v ? 1U : 0U);
    a1 = r.high;
    a0 = r.low;
}

// x * a in three words as in fx_mul_body, times 2^2 in r0, r1, r2
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_xmul3(const std::uint64_t x0, const std::uint64_t x1, const std::uint64_t x2, const std::uint64_t a0, const std::uint64_t a1,
                                                     const std::uint64_t a2, std::uint64_t& r0, std::uint64_t& r1, std::uint64_t& r2) noexcept -> void
{
    std::uint64_t c {};
    std::uint64_t p2 {mul_add(x0, a2, 0U, c)};
    std::uint64_t p3 {c};
    c = 0U;
    p2 = mul_add(x1, a1, p2, c);
    p3 = mul_add(x1, a2, p3, c);
    std::uint64_t p4 {c};
    c = 0U;
    p2 = mul_add(x2, a0, p2, c);
    p3 = mul_add(x2, a1, p3, c);
    p4 = mul_add(x2, a2, p4, c);
    r0 = (p2 >> 62U) | (p3 << 2U);
    r1 = (p3 >> 62U) | (p4 << 2U);
    r2 = (p4 >> 62U) | (c << 2U);
}

// a * n * 2^-s truncated, for s >= 0, as poly_mul_shift3 in more words
template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_mul_shift(const fx<N>& a, const std::uint64_t n, const int s) noexcept -> fx<N>
{
    if (s >= 64)
    {
        return poly_mul_shift_far(a, n, s);
    }
    fx<N + 1> p {};
    std::uint64_t c {};
    BOOST_DECIMAL_FX_UNROLL
    for (int i {}; i < N; ++i)
    {
        p.w[i] = mul_add(a.w[i], n, 0U, c);
    }
    p.w[N] = c;
    const auto b {static_cast<unsigned>(s)};
    fx<N> r {};
    BOOST_DECIMAL_FX_UNROLL
    for (int i {}; i < N; ++i)
    {
        r.w[i] = (p.w[i] >> b) | ((p.w[i + 1] << 1U) << (63U - b));
    }
    return r;
}

// The value of a loop step: plain words for two and three words, which GCC keeps in registers, and fx<N> for more.
// The pw functions below are the arithmetic of a step for each of them.
struct poly_w2
{
    std::uint64_t w0;
    std::uint64_t w1;
};

struct poly_w3
{
    std::uint64_t w0;
    std::uint64_t w1;
    std::uint64_t w2;
};

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_from(const fx<2>& a) noexcept -> poly_w2
{
    return {a.w[0], a.w[1]};
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_from(const fx<3>& a) noexcept -> poly_w3
{
    return {a.w[0], a.w[1], a.w[2]};
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_from(const fx<N>& a) noexcept -> fx<N>
{
    return a;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_fx(const poly_w2 a) noexcept -> fx<2>
{
    fx<2> r {};
    r.w[0] = a.w0;
    r.w[1] = a.w1;
    return r;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_fx(const poly_w3 a) noexcept -> fx<3>
{
    fx<3> r {};
    r.w[0] = a.w0;
    r.w[1] = a.w1;
    r.w[2] = a.w2;
    return r;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_fx(const fx<N>& a) noexcept -> fx<N>
{
    return a;
}

// Whether a is negative, as a value modulo 2^64N
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_neg(const poly_w2 a) noexcept -> bool
{
    return (a.w1 >> 63U) != 0U;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_neg(const poly_w3 a) noexcept -> bool
{
    return (a.w2 >> 63U) != 0U;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_neg(const fx<N>& a) noexcept -> bool
{
    return (a.w[N - 1] >> 63U) != 0U;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_cneg(poly_w2 a, const bool neg) noexcept -> poly_w2
{
    poly_cneg2(a.w0, a.w1, neg);
    return a;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_cneg(poly_w3 a, const bool neg) noexcept -> poly_w3
{
    poly_cneg3(a.w0, a.w1, a.w2, neg);
    return a;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_cneg(const fx<N>& a, const bool neg) noexcept -> fx<N>
{
    return poly_cneg(a, neg);
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_add(poly_w2 a, const poly_w2 v) noexcept -> poly_w2
{
    poly_add2(a.w0, a.w1, v.w0, v.w1);
    return a;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_add(poly_w3 a, const poly_w3 v) noexcept -> poly_w3
{
    poly_add3(a.w0, a.w1, a.w2, v.w0, v.w1, v.w2);
    return a;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_add(const fx<N>& a, const fx<N>& v) noexcept -> fx<N>
{
    return fx_add(a, v);
}

// x * a, times 2^2
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_xmul(const poly_w2 x, const poly_w2 a) noexcept -> poly_w2
{
    poly_w2 r {};
    poly_xmul2(x.w0, x.w1, a.w0, a.w1, r.w0, r.w1);
    return r;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_xmul(const poly_w3 x, const poly_w3 a) noexcept -> poly_w3
{
    poly_w3 r {};
    poly_xmul3(x.w0, x.w1, x.w2, a.w0, a.w1, a.w2, r.w0, r.w1, r.w2);
    return r;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_xmul(const fx<N>& x, const fx<N>& a) noexcept -> fx<N>
{
    return fx_mul(x, a);
}

// a * n * 2^-s truncated, for s >= 0
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_mul_shift(const poly_w2 a, const std::uint64_t n, const int s) noexcept -> poly_w2
{
    poly_w2 r {};
    poly_mul_shift2(a.w0, a.w1, n, s, r.w0, r.w1);
    return r;
}

BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_mul_shift(const poly_w3 a, const std::uint64_t n, const int s) noexcept -> poly_w3
{
    poly_w3 r {};
    poly_mul_shift3(a.w0, a.w1, a.w2, n, s, r.w0, r.w1, r.w2);
    return r;
}

template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto pw_mul_shift(const fx<N>& a, const std::uint64_t n, const int s) noexcept -> fx<N>
{
    return poly_mul_shift(a, n, s);
}

// An upper bound of 256 log2 k with the margin of lgk: the table up to 255, and poly_lg256 past it
BOOST_DECIMAL_FORCE_INLINE constexpr auto poly_lgk(const std::uint64_t k) noexcept -> int
{
    return k < 256U ? poly_table::lgk[k] : poly_lg256(k);
}

// The loop of poly_try in two words and more for laguerre: S_k = k! (L_k - L_(k-1)), S_(k+1) = (k + m) S_k - x R_k and
// R_(k+1) = (k + 1) R_k + S_(k+1). The bounds stay near |R_k| for small x, and the errors grow as the bounds do.
template <int N>
constexpr auto poly_loop_laguerre(const unsigned n, const unsigned m, const poly_float<N>& x) noexcept -> poly_run<N>
{
    const int lx {pf_lg256(x)};
    const bool xz {pf_is_zero(x)};
    const auto xw {pw_from(x.m)};
    int gs {};
    int gr {};
    auto as {pw_from(fx_shr(fx_one<N>(), 1U))};
    bool ns {};
    auto r {as};
    int ds {1};
    int dr {1};
    for (std::uint64_t k {}; k < n; ++k)
    {
        const std::uint64_t km {k + m};
        const int ls {km == 0U ? poly_none : poly_lgk(km) + gs};
        gs = xz ? ls : ls == poly_none ? lx + gr : poly_add256(ls, lx + gr);
        const int ds2 {(gs >= 0 ? (gs + 255) / 256 : -(-gs / 256)) + 1};
        const bool nr {pw_neg(r)};
        const auto ar {pw_cneg(r, nr)};
        auto t {pw_from(fx<N> {})};
        if (km != 0U)
        {
            t = pw_cneg(pw_mul_shift(as, 2U * km, ds2 - ds + 1), ns);
        }
        if (!xz)
        {
            t = pw_add(t, pw_cneg(pw_mul_shift(pw_xmul(xw, ar), 2U, ds2 - dr - x.e + 1), nr == x.neg));
        }
        gr = poly_add256(poly_lgk(k + 1U) + gr, gs);
        const int dr2 {(gr >= 0 ? (gr + 255) / 256 : -(-gr / 256)) + 1};
        const bool nt {pw_neg(t)};
        as = pw_cneg(t, nt);
        ns = nt;
        r = pw_add(pw_cneg(pw_mul_shift(ar, 2U * (k + 1U), dr2 - dr + 1), nr), pw_cneg(pw_mul_shift(as, 2U, dr2 - ds2 + 1), nt));
        ds = ds2;
        dr = dr2;
    }
    return {pw_fx(r), gr, dr};
}

// The loop of poly_loop1 in two words and more for each kind
template <poly_kind kind, int N>
constexpr auto poly_loop_words(const unsigned n, const unsigned m, const poly_float<N>& x) noexcept -> poly_run<N>
{
    const int lx {pf_lg256(x)};
    const bool xz {pf_is_zero(x)};
    const auto xw {pw_from(x.m)};
    int g0 {poly_none};
    int g1 {};
    auto a0 {pw_from(fx<N> {})};
    bool n0 {};
    auto f1 {pw_from(fx_shr(fx_one<N>(), 1U))};
    int d0 {};
    int d1 {1};
    for (std::uint64_t k {}; k < n; ++k)
    {
        const auto s {poly_coeffs(kind, k, m)};
        const int d2 {poly_grow256(kind, k, m, lx, xz, g0, g1)};
        const bool n1 {pw_neg(f1)};
        const auto a1 {pw_cneg(f1, n1)};
        // a x R_k, b R_k and c R_(k-1) as in poly_loop1
        auto t {pw_from(fx<N> {})};
        if (!xz)
        {
            t = pw_cneg(pw_mul_shift(pw_xmul(xw, a1), 2U * s.a, d2 - d1 - x.e + 1), n1 != (x.neg != s.a_neg));
        }
        if (s.b != 0U)
        {
            t = pw_add(t, pw_cneg(pw_mul_shift(a1, 2U * s.b, d2 - d1 + 1), n1));
        }
        if (s.c != 0U)
        {
            t = pw_add(t, pw_cneg(pw_mul_shift(a0, 2U * s.c, d2 - d0 + 1), !n0));
        }
        a0 = a1;
        n0 = n1;
        f1 = t;
        d0 = d1;
        d1 = d2;
    }
    return {pw_fx(f1), g1, d1};
}

// Two words and more take poly_loop_words as one word takes poly_loop1, and poly_loop_laguerre with diff
template <int N>
constexpr auto poly_loop(const poly_kind kind, const unsigned n, const unsigned m, const poly_float<N>& x, const bool diff) noexcept -> poly_run<N>
{
    return kind == poly_kind::hermite ? poly_loop_words<poly_kind::hermite, N>(n, m, x)
         : kind == poly_kind::legendre ? poly_loop_words<poly_kind::legendre, N>(n, m, x)
         : diff ? poly_loop_laguerre(n, m, x) : poly_loop_words<poly_kind::laguerre, N>(n, m, x);
}

// The error lt of a try is in units of 2^(1/256): one more word divides the error by 2^64, and poly_no_lt is no bound
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int poly_word_lt {256 * 64};
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int poly_no_lt {(std::numeric_limits<int>::min)() / 2};

// A try in N words: ok where value is P(x) rounded once. A value that is not zero sets lt: its error in N words is below
// 2^(lt / 256) units of the p + 1 or p + 2 digits.
template <typename T>
struct poly_try_out
{
    T value;
    int lt;
    bool ok;
};

// P(x) as above, rounded once where the error interval holds no rounding boundary, with the scale of each step from a
// bound B_k of |R_k|: where B_k is far above |R_k|, the value keeps few bits, as for laguerre without diff at a high n.
template <int N, bool Assoc, poly_kind kind, typename T>
constexpr auto poly_try(const unsigned n, const unsigned m, const poly_arg& xa, const bool diff) noexcept -> poly_try_out<T>
{
    constexpr int p {precision_v<T>};
    constexpr int lo10 {etiny_v<T>};
    constexpr int hi10 {std::numeric_limits<T>::max_exponent10 - p};
    const u128& sig {xa.sig};
    const int e {xa.e};
    poly_try_out<T> out {T {}, poly_no_lt, false};
    const poly_bound u {1U, -(64 * N - 8)};
    const auto x {pf_mul(pf_from<N>(sig, xa.neg), pf_pow10<N>(e))};
    const auto r {poly_loop(kind, n, m, x, diff && kind == poly_kind::laguerre)};
    const auto& f1 {r.f};
    const int d1 {r.d};
    const bool fneg {(f1.w[N - 1] >> 63U) != 0U};
    auto value {pf_norm(poly_cneg(f1, fneg), d1, fneg)};
    // The error is below 2^(l / 256) with l from upper bounds of 256 log2, and 47 n u 2^(d1 - 1) for R_n
    int l {(N == 1 ? r.g : 256 * (d1 - 1)) + poly_lg256(47U * std::uint64_t {n > 0U ? n : 1U}) + 256 * u.e};
    if (fx_is(kind != poly_kind::hermite))
    {
        // err |f| (1 + 2^-30) + rho u |value|
        const auto q {poly_factor_of<N, Assoc>(n, m, sig, e, x)};
        value = pf_mul(value, q.f);
        l = poly_add256(l + pf_lg256(q.f) + 1, poly_lg256(q.rho) + 256 * u.e + pf_lg256(value));
    }
    if (!pf_is_zero(value))
    {
        // |value| 10^(p - t) = D + F / 2^64 with D of p + 1 or p + 2 digits, to round once in lo10 <= e10 <= hi10 where
        // the error interval holds no integer: the digits past D are then not all zero
        const int k10 {p - fx_floor_log10_2(value.e)};
        const auto ten {pf_pow10<N>(k10)};
        const auto v {pf_mul(value, ten)};
        // err |ten| + 40 u |v| below 2^(lt / 256) <= 2^-3
        const int lt {poly_add256(l + pf_lg256(ten), poly_lg256(40U) + 256 * u.e + pf_lg256(v))};
        out.lt = lt;
        const int shift {64 * N - 66 - v.e};
        if ((N == 1 || shift >= 0) && lt <= -768)
        {
            // In one word D and F share the word, as D has few digits
            fx<N> w {};
            BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 1))
            {
                w.w[0] = v.m.w[0] << static_cast<unsigned>(v.e + 2);
            }
            else
            {
                w = fx_shift(v.m, -shift);
            }
            // 2^(lt / 256 + 64) <= 2^(h + 64) (1 + r / 256) for lt = 256 h + r, as 2^y <= 1 + y for y in [0, 1]
            const int h {-((255 - lt) / 256)};
            const std::uint64_t eps {h >= -56 ? (static_cast<std::uint64_t>(256 + lt - 256 * h) << static_cast<unsigned>(h + 56)) + 3U : 259U};
            u128 dd {N == 1 ? v.m.w[0] >> static_cast<unsigned>(62 - v.e) : w.w[N > 1 ? 1 : 0]};
            BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N > 2))
            {
                dd.high = w.w[2];
            }
            int e10 {-k10};
            if (dd >= pow10(static_cast<u128>(p + 1)))
            {
                // One word where it fits, as a 128-bit division takes a loop
                dd = dd.high == 0U ? u128 {dd.low / 10U} : dd / 10U;
                ++e10;
            }
            if (((w.w[0] > eps && w.w[0] < ~eps) || e10 > hi10) && e10 + 1 >= lo10)
            {
                out.value = fx_round_kept<T>(static_cast<typename T::significand_type>(dd), e10, value.neg);
                out.ok = true;
            }
        }
    }
    return out;
}

// The most bits of the power of ten in the integers G_n, a cheap first limit before the residues. The bounds of G_n and
// of the two sides of a comparison are larger, and rns_sum_of tests those against rns_prime_bits.
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int poly_exact_bits {36864};

// P(x) in exact integers G_k = R_k 10^(qk) for x = sig * 10^(up - q), by their residues: G_0 = f * fu in place of 1
// multiplies P by f * fu, and flip says that P has the other sign
struct poly_ints
{
    u128 sig;
    u128 f;
    std::uint64_t fu;
    poly_kind kind;
    unsigned n;
    unsigned m;
    int q;
    int up;
    bool xneg;
    bool flip;
};

// A boundary to compare with: for a = |G_n| and the divisor wn! of P, the sign of a 10^j - bound wn! for j >= 0 and of
// a - bound wn! 10^-j else, or of the same with squares. The sign of G_n is neg, and off leaves G_n itself.
struct poly_side
{
    u128 bound;
    int j;
    bool neg;
    bool square;
    bool off;
};

// The divisor wn! of P: P(0) of laguerre is the binomial of n + m over n, which takes the lower of n and m
constexpr auto poly_divisor(const poly_ints& z) noexcept -> unsigned
{
    return z.kind == poly_kind::hermite ? 0U : z.kind == poly_kind::laguerre && z.sig == 0U && z.m < z.n ? z.m : z.n;
}

// v rounded up to a bound
constexpr auto pb_wide(const u128& v) noexcept -> poly_bound
{
    const int s {v.high != 0U ? 65 - countl_zero(v.high) : 0};
    return s == 0 ? pb_make(v.low, 0) : pb_make((v >> static_cast<unsigned>(s)).low + 1U, s);
}

constexpr auto pb_pow10(int k) noexcept -> poly_bound
{
    poly_bound r {1U, 0};
    poly_bound b {10U, 0};
    for (; k > 0; k >>= 1)
    {
        if ((k & 1) != 0)
        {
            r = pb_mul(r, b);
        }
        b = pb_mul(b, b);
    }
    return r;
}

// The bits of a bound
constexpr auto pb_bits(const poly_bound& a) noexcept -> int
{
    return a.m == 0U ? 0 : a.e + 64 - countl_zero(a.m);
}

// An upper bound of the bits of n!
constexpr auto poly_factorial_bits(const std::uint64_t n) noexcept -> int
{
    poly_bound b {1U, 0};
    for (std::uint64_t k {2}; k <= n; ++k)
    {
        b = pb_mul(b, pb_coef(k));
    }
    return pb_bits(b);
}

// An upper bound of the bits of |G_n|, from the recurrence with the absolute value of each term
constexpr auto poly_ints_bits(const poly_ints& z) noexcept -> int
{
    auto b1 {pb_mul(pb_wide(z.f), pb_coef(z.fu))};
    if (z.kind == poly_kind::laguerre && z.sig == 0U)
    {
        const std::uint64_t hi {z.n < z.m ? z.m : z.n};
        for (std::uint64_t k {1}; k <= poly_divisor(z); ++k)
        {
            b1 = pb_mul(b1, pb_coef(hi + k));
        }
        return pb_bits(b1);
    }
    const auto bx {pb_mul(pb_wide(z.sig), pb_pow10(z.up))};
    const auto bq {pb_pow10(z.q)};
    const auto bq2 {pb_mul(bq, bq)};
    poly_bound b0 {0U, 0};
    for (std::uint64_t k {}; k < z.n; ++k)
    {
        const auto s {poly_coeffs(z.kind, k, z.m)};
        const auto big {pb_dot(pb_coef(s.a), bx, pb_coef(s.b), bq)};
        const auto b2 {pb_dot(big, b1, pb_mul(pb_coef(s.c), bq2), b0)};
        b0 = b1;
        b1 = b2;
    }
    return pb_bits(b1);
}

// The recurrence of G_k modulo the prime 2^63 - c, with 10^q modulo the prime in tq
struct poly_lane
{
    std::uint64_t c;
    std::uint64_t tq;
    std::uint64_t u;
    std::uint64_t du;
    std::uint64_t v;
    std::uint64_t dv;
    std::uint64_t ddv;
    std::uint64_t g0;
    std::uint64_t g1;
};

// G_(k+1) = u_k G_k - v_k G_(k-1) for u_k = a sig 10^up + b 10^q with the sign of a x on sig, and v_k = c 10^2q. u_k is
// a line in k and v_k a parabola from 0, so sums give the next ones.
constexpr auto poly_lane_first(const poly_ints& z, const std::uint64_t c) noexcept -> poly_lane
{
    const auto tq {rns_pow(10U, static_cast<std::uint64_t>(z.q), c)};
    const auto tq2 {rns_mul(tq, tq, c)};
    auto xs {rns_mul(rns_red(z.sig, c), rns_pow(10U, static_cast<std::uint64_t>(z.up), c), c)};
    xs = (z.kind == poly_kind::laguerre) != z.xneg && xs != 0U ? (UINT64_C(1) << 63U) - c - xs : xs;
    const auto t0 {poly_coeffs(z.kind, 0U, z.m)};
    const auto t1 {poly_coeffs(z.kind, 1U, z.m)};
    const auto t2 {poly_coeffs(z.kind, 2U, z.m)};
    return {c, tq, rns_dot(t0.a, xs, t0.b, tq, c), rns_dot(t1.a - t0.a, xs, t1.b - t0.b, tq, c), 0U, rns_mul(t1.c, tq2, c),
            rns_mul(t2.c - 2U * t1.c, tq2, c), 0U, rns_mul(rns_red(z.f, c), rns_red(z.fu, c), c)};
}

constexpr auto poly_lane_step(poly_lane& a) noexcept -> void
{
    const auto m {(UINT64_C(1) << 63U) - a.c};
    const auto g2 {rns_dot(a.u, a.g1, m - a.v, a.g0, a.c)};
    a.g0 = a.g1;
    a.g1 = g2;
    a.u += a.du;
    a.u -= a.u >= m ? m : 0U;
    a.v += a.dv;
    a.v -= a.v >= m ? m : 0U;
    a.dv += a.ddv;
    a.dv -= a.dv >= m ? m : 0U;
}

// G_n modulo the prime of a after the last step, or with s the difference that it gives. For legendre of order m, s
// takes L = G_n (2m - 1)!! M^(m/2) with M = 10^2q - sig^2 in place of G_n, or L^2 for an odd m.
template <bool Assoc>
constexpr auto poly_lane_last(const poly_ints& z, const poly_side& s, const poly_lane& a) noexcept -> std::uint64_t
{
    const auto c {a.c};
    const auto m {(UINT64_C(1) << 63U) - c};
    if (s.off)
    {
        return a.g1;
    }
    // |G_n| by the sign that the caller knows, and bound wn! with the factors of wn! gathered below 2^62
    auto g1 {s.neg != z.flip && a.g1 != 0U ? m - a.g1 : a.g1};
    auto t2 {rns_red(s.bound, c)};
    std::uint64_t part {1U};
    for (std::uint64_t k {2}; k <= poly_divisor(z); ++k)
    {
        part *= k;
        if (part >= (UINT64_C(1) << 46U) || k == poly_divisor(z))
        {
            t2 = rns_mul(t2, part, c);
            part = 1U;
        }
    }
    BOOST_DECIMAL_IF_CONSTEXPR (Assoc)
    {
        for (std::uint64_t k {1}; k <= z.m; ++k)
        {
            g1 = rns_mul(g1, 2U * k - 1U, c);
        }
        const auto sm {rns_red(z.sig, c)};
        const auto ss {rns_mul(sm, sm, c)};
        const auto tq2 {rns_mul(a.tq, a.tq, c)};
        const auto mm {tq2 >= ss ? tq2 - ss : tq2 + m - ss};
        g1 = rns_mul(g1, rns_pow(mm, z.m / 2U, c), c);
        if (s.square)
        {
            g1 = rns_mul(rns_mul(g1, g1, c), mm, c);
            t2 = rns_mul(t2, t2, c);
        }
    }
    const auto ten {rns_pow(10U, static_cast<std::uint64_t>(s.j < 0 ? -s.j : s.j), c)};
    g1 = s.j > 0 ? rns_mul(g1, ten, c) : g1;
    t2 = s.j < 0 ? rns_mul(t2, ten, c) : t2;
    return g1 >= t2 ? g1 - t2 : g1 + m - t2;
}

// The results of poly_lane_last for prime i and the next prime, in r. The two primes go in turns, so that the steps of
// one do not wait for those of the other.
template <bool Assoc>
constexpr auto poly_residues(const poly_ints& z, const poly_side& s, const unsigned i, std::uint64_t* const r) noexcept -> void
{
    auto a {poly_lane_first(z, rns_offset(i))};
    auto b {poly_lane_first(z, rns_offset(i + 1U))};
    if (z.kind == poly_kind::laguerre && z.sig == 0U)
    {
        const std::uint64_t hi {z.n < z.m ? z.m : z.n};
        for (std::uint64_t k {1}; k <= poly_divisor(z); ++k)
        {
            a.g1 = rns_mul(a.g1, hi + k, a.c);
            b.g1 = rns_mul(b.g1, hi + k, b.c);
        }
    }
    else
    {
        for (unsigned k {}; k < z.n; ++k)
        {
            poly_lane_step(a);
            poly_lane_step(b);
        }
    }
    r[0] = poly_lane_last<Assoc>(z, s, a);
    r[1] = poly_lane_last<Assoc>(z, s, b);
}

// The integer v of s, by its residues for prime i and the next prime
template <bool Assoc>
struct poly_integer
{
    const poly_ints& z;
    const poly_side& s;

    constexpr auto operator()(const unsigned i, std::uint64_t* const r) const noexcept -> void
    {
        poly_residues<Assoc>(z, s, i, r);
    }
};

// The sign of |P| * 10^k10 - bound for bound > 0 and P with the sign neg, within two times of each other, or
// rns_unknown where the primes do not hold the integers of the two sides
template <bool Assoc>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_compare(const poly_ints& z, const u128& bound, const int k10, const bool neg) noexcept -> int
{
    rns_sum a {};
    const bool square {Assoc && (z.m & 1U) != 0U};
    const int qn {z.q * static_cast<int>(z.n + (Assoc ? z.m : 0U))};
    const poly_side s {bound, (square ? 2 : 1) * (k10 - qn), neg, square, false};
    // The side of bound is below 2^b, and the other side is below 4 times that
    const int b {(square ? 2 : 1) * (128 + poly_factorial_bits(poly_divisor(z))) + (s.j < 0 ? ((-s.j * 1701) >> 9) + 1 : 0)};
    return rns_sum_of(poly_integer<Assoc> {z, s}, b + 6, 0, a);
}

// G_n as a float in v, without its sign: returns the sign, 0 for G_n = 0, or rns_unknown where the primes do not hold
// G_n. The relative error of v is below 2^-170.
template <bool Assoc>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_value(const poly_ints& z, poly_float<4>& v) noexcept -> int
{
    rns_sum a {};
    const poly_side s {0U, 0, false, false, true};
    const int sign {rns_sum_of(poly_integer<Assoc> {z, s}, poly_ints_bits(z) + 2, 3, a)};
    if (sign == 0 || sign == rns_unknown)
    {
        return sign;
    }
    // The four words from the top word, times M
    fx<4> f {};
    for (int k {}; k < 4; ++k)
    {
        f.w[k] = a.w[a.top - 3 + k];
    }
    v = pf_norm(f, 254 + 64 * (a.top - 3 - a.words), false);
    for (unsigned i {}; i < a.count; ++i)
    {
        v = pf_mul_u(v, (UINT64_C(1) << 63U) - rns_offset(i));
    }
    return sign;
}

// The decimal digits of v, for the bounds of poly_ints_setup
constexpr auto poly_digits(std::uint64_t v) noexcept -> int
{
    int d {};
    for (; v != 0U; v /= 10U)
    {
        ++d;
    }
    return d;
}

// The integers for P(x), or where x = sig * 10^e is tiny, for the lowest term L: P(0), or P'(0) x for an odd P. Returns
// the side of P where L 10^k10 is the bound, or 0 for P itself, and the shift of k10.
template <bool Assoc>
constexpr auto poly_ints_setup(poly_ints& z, const poly_kind kind, const unsigned n, const unsigned m, const u128& sig, const int e, const bool xneg,
                               const int k10, const int p, int& shift) noexcept -> int
{
    shift = 0;
    const int q {-e};
    const bool odd {kind != poly_kind::laguerre && (n & 1U) != 0U};
    const int skew {k10 < 0 ? -k10 : 0};
    // |P(x) - L| < 4 rho |L|, rho = (n + m + 2)^4 x^2 or n |x| for laguerre. L decides from k10 if 10^k10 times this is
    // below 1 / (2^(n + m) 10^(q odd + max(-k10, 0))), as it is the denominator of L 10^k10, and |L| 10^k10 < 3 * 10^38
    const int need {kind == poly_kind::laguerre ? 40 + poly_digits(n) + p + skew
                    : 40 + 4 * poly_digits(std::uint64_t {n} + m + 2U) + 2 * p + static_cast<int>((std::uint64_t {n} + m) * 302U / 1000U) + 1 + skew};
    if (e >= 0 || (odd || kind == poly_kind::laguerre ? q : 2 * q) < need)
    {
        z = {sig, 1U, 1U, kind, n, m, e < 0 ? -e : 0, e > 0 ? e : 0, xneg, false};
        return 0;
    }
    if (odd)
    {
        // P'(0) = f P_(n-1)(0) for f = 2n for hermite, and l + m for legendre of degree l = n + m. L has the sign of
        // P'(0) for x > 0, and the other sign for x < 0.
        z = {0U, sig, kind == poly_kind::hermite ? 2U * std::uint64_t {n} : std::uint64_t {n} + 2U * m, kind, n - 1U, m, 0, 0, false, xneg};
        shift = -q;
    }
    else
    {
        z = {0U, 1U, 1U, kind, n, m, 0, 0, false, false};
    }
    // By the differential equation of P at 0, the next term moves P toward zero, or away from zero for laguerre with
    // x < 0
    return kind == poly_kind::laguerre && xneg ? 1 : -1;
}

// The digits d of |P| * 10^k10 with an error below 4 units, from G_n = v: k10 gives d in [10^37, 2.1 * 10^38), as in
// poly_eval. d is 0 below the least exponent.
template <bool Assoc>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_value_digits(const poly_ints& z, poly_float<4> v, const int shift, const int tiny, int& k10) noexcept -> u128
{
    if (z.kind != poly_kind::hermite)
    {
        const auto xf {pf_mul(pf_from<4>(z.sig, z.xneg), pf_pow10<4>(z.up - z.q))};
        v = pf_mul(v, poly_factor_of<4, Assoc>(poly_divisor(z), z.m, z.sig, z.up - z.q, xf).f);
    }
    v = pf_mul(v, pf_pow10<4>(shift - z.q * static_cast<int>(z.n)));
    k10 = 37 - fx_floor_log10_2(v.e);
    if (k10 > 40 - tiny)
    {
        return 0U;
    }
    const auto w {pf_mul(v, pf_pow10<4>(k10))};
    u128 hi {};
    hi.high = w.m.w[3];
    hi.low = w.m.w[2];
    return w.e >= 126 ? hi << (w.e - 126) : hi >> (126 - w.e);
}

// What poly_resolve_digits proves of its digits: they are the exact value, they round as the value does, or nothing, as
// the primes do not hold the integers and the digits are those of the approximation
enum class poly_proof { exact, rounds, none };

// P(x) for p digits from an approximation a whose error interval holds a rounding boundary, in out. It has no type, so
// that the compiler makes it once.
template <bool Assoc>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_resolve_digits(const poly_kind kind, const unsigned n, const unsigned m, const poly_arg& x, const poly_estimate& a,
                                                       const int p, const int tiny, poly_decimal& out) noexcept -> poly_proof
{
    const poly_out& r {a.r};
    const auto h {pow10(static_cast<u128>(37 - p)) * 5U};
    const auto p37 {pow10(static_cast<u128>(37))};
    out.d = r.d;
    out.e10 = a.e10;
    out.neg = a.neg;
    // The exact integers with x without its trailing zeros
    const auto tz {remove_trailing_zeros(x.sig)};
    const auto sx {static_cast<u128>(tz.trimmed_number)};
    const int ex {x.e + static_cast<int>(tz.number_of_removed_zeros)};
    int shift {};
    poly_ints z {};
    const int side {poly_ints_setup<Assoc>(z, kind, n, m, sx, ex, x.neg, -a.e10, p, shift)};
    // The last step takes integers near 10^(|e| n), so it is clear here where they are too large
    if ((std::int64_t {z.q} + z.up) * z.n * 3321 / 1000 > poly_exact_bits)
    {
        return poly_proof::none;
    }
    auto d {r.d};
    auto units {r.units};
    int k10 {-a.e10};
    bool neg {a.neg};
    if (r.units >= h / 2U || r.d < p37 + r.units)
    {
        // Several boundaries, or a value next to a root: the digits of P come from the exact integer G_n, and its sign
        poly_float<4> v {};
        const int sign {poly_value<Assoc>(z, v)};
        if (sign == rns_unknown || (sign == 0 && side != 0))
        {
            return poly_proof::none;
        }
        if (sign == 0)
        {
            out.d = 0U;
            out.e10 = 0;
            out.neg = false;
            return poly_proof::exact;
        }
        neg = (sign < 0) != z.flip;
        d = poly_value_digits<Assoc>(z, v, shift, tiny, k10);
        if (d == 0U)
        {
            // Below the least exponent, P rounds as 10^37 - 1 does
            out.d = p37 - 1U;
            out.e10 = tiny - 40;
            out.neg = neg;
            return poly_proof::rounds;
        }
        units = 4U;
    }
    out.e10 = -k10;
    out.neg = neg;
    const auto rest {d % h};
    if (rest > units && rest + units + 1U < h)
    {
        out.d = d;
        return poly_proof::rounds;
    }
    const auto bound {rest <= units ? d - rest : d - rest + h};
    int c {poly_compare<Assoc>(z, bound, k10 + shift, neg)};
    if (c == rns_unknown)
    {
        out.d = r.d;
        out.e10 = a.e10;
        out.neg = a.neg;
        return poly_proof::none;
    }
    c = c == 0 ? side : c;
    // |P| * 10^k10 is the boundary, or above it and below the next one, or below it and above the one before
    out.d = c >= 0 ? bound : bound - 1U;
    return c == 0 ? poly_proof::exact : poly_proof::rounds;
}

// P(x) rounded once from an approximation r whose error interval holds a rounding boundary, out of line so that the
// search takes no stack in the common path
template <typename T, bool Assoc>
BOOST_DECIMAL_NO_INLINE BOOST_DECIMAL_POLY_RESOLVE_CONSTEXPR auto poly_resolve(const poly_kind kind, const unsigned n, const unsigned m, const u128& sig, const int e, const bool xneg, const poly_out& r,
                                                    const int r10, const bool rneg) noexcept -> T
{
    poly_decimal out {};
    const auto proof {poly_resolve_digits<Assoc>(kind, n, m, {sig, e, xneg}, {r, r10, rneg}, precision_v<T>, etiny_v<T>, out)};
    return proof == poly_proof::exact ? T {out.d, out.e10, out.neg} : fx_round<T>(out.d, out.e10, out.neg);
}

// a * b in r, which may be a, or false where it can reach 2^126
constexpr auto poly_mul_fits(const u128& a, const u128& b, u128& r) noexcept -> bool
{
    const bool fits {256 - countl_zero(a) - countl_zero(b) <= 126};
    r = a * b;
    return fits;
}

// m1 - m2 or m1 + m2 by the signs n1 and n2, with the sign of the result in n1
constexpr auto poly_add_signed(u128& m1, bool& n1, const u128& m2, const bool n2) noexcept -> void
{
    const bool swap {n1 != n2 && m1 < m2};
    m1 = n1 == n2 ? m1 + m2 : swap ? m2 - m1 : m1 - m2;
    n1 = swap ? n2 : n1;
}

// P(x) rounded once in out where its exact integers G_k of poly_ints fit in 128 bits, as for a short x and a low
// degree: P = G_n / (n! 10^(qn)), from p + 1 digits of the quotient or more, and a last digit for the rest
template <bool Assoc, typename T, typename Sig>
constexpr auto poly_exact_small(const poly_kind kind, const unsigned n, const unsigned m, const Sig sig, const int e, const bool xneg, T& out) noexcept -> bool
{
    constexpr int p {precision_v<T>};
    const auto tz {remove_trailing_zeros(sig)};
    const int ex {e + static_cast<int>(tz.number_of_removed_zeros)};
    const int q {ex < 0 ? -ex : 0};
    u128 s {tz.trimmed_number};
    const auto tq {pow10(static_cast<u128>(q < 38 ? q : 38))};
    const unsigned nm {Assoc ? n + m : n};
    if ((kind != poly_kind::hermite && n > 20U) || ex > 38 || q > 19 || (Assoc && m % 2U != 0U) ||
        (ex > 0 && !poly_mul_fits(s, pow10(static_cast<u128>(ex)), s)))
    {
        return false;
    }
    const std::uint64_t w {kind == poly_kind::hermite ? 1U : poly_factorial(n)};
    // G_n has near n times the bits of s or 10^q, and those of n!, of 4^n for hermite and of (2m - 1)!!
    const auto bits {std::uint64_t {nm} * static_cast<std::uint64_t>(128 - countl_zero(s > tq ? s : tq)) +
                     (kind == poly_kind::hermite ? 2U * std::uint64_t {n} : static_cast<std::uint64_t>(64 - countl_zero(w))) +
                     (Assoc ? std::uint64_t {m} * static_cast<std::uint64_t>(64 - countl_zero(std::uint64_t {2U * m})) : 0U)};
    if (bits > 136U)
    {
        return false;
    }
    const auto tq2 {tq * tq};
    u128 g0 {};
    u128 g1 {1U};
    bool n0 {};
    bool n1 {};
    for (unsigned k {}; k < n; ++k)
    {
        // G_(k+1) = a s G_k + b 10^q G_k - c 10^2q G_(k-1)
        const auto c {poly_coeffs(kind, k, m)};
        u128 u {};
        u128 t1 {};
        u128 t2 {};
        u128 t3 {};
        if (!poly_mul_fits(s, u128 {c.a}, u) || !poly_mul_fits(u, g1, t1) || !poly_mul_fits(tq, u128 {c.b}, u) ||
            !poly_mul_fits(u, g1, t2) || !poly_mul_fits(tq2, u128 {c.c}, u) || !poly_mul_fits(u, g0, t3))
        {
            return false;
        }
        bool nr {(c.a_neg != xneg) != n1};
        poly_add_signed(t1, nr, t2, n1);
        poly_add_signed(t1, nr, t3, !n0);
        g0 = g1;
        n0 = n1;
        g1 = t1;
        n1 = nr;
    }
    for (unsigned k {1}; fx_is(Assoc) && k <= m; ++k)
    {
        // G_n takes (2m - 1)!! (10^2q - s^2)^(m/2) for an even m, and qn is q (n + m): 2k - 1 for each k, and for each
        // other k 10^2q - s^2 with s < 10^q as |x| < 1
        if (!poly_mul_fits(g1, u128 {2U * k - 1U}, g1) || ((k & 1U) == 0U && !poly_mul_fits(g1, tq2 - s * s, g1)))
        {
            return false;
        }
    }
    if (g1 == 0U)
    {
        out = T {0};
        return true;
    }
    // G_n / w to p + 1 digits or more by long division, 19 digits at a time: as the rest r is below w, r 10^j / w is
    // below 2^64
    std::uint64_t r {};
    const auto low {boost::int128::detail::udiv_2by1(g1.high % w, g1.low, w, r)};
    u128 d {g1.high / w, low};
    int k10 {};
    for (int nd {num_digits(d)}; nd <= p; nd = num_digits(d))
    {
        const int j {p + 1 - nd < 19 ? p + 1 - nd : 19};
        const auto t {u128 {r} * pow10(static_cast<std::uint64_t>(j))};
        d = d * pow10(static_cast<u128>(j)) + boost::int128::detail::udiv_2by1(t.high, t.low, w, r);
        k10 += j;
    }
    // The constructor sees a last 0 as exact and a last 5 as a tie, so a rest makes it 1 or 6
    if (r != 0U && (d.high % 5U + d.low % 5U) % 5U == 0U)
    {
        d += 1U;
    }
    out = T {d, -k10 - q * static_cast<int>(nm), n1};
    return true;
}

// poly_try out of line, for the tries after the first one in the words of T: they take no stack in the others
template <int N, bool Assoc, poly_kind kind, typename T>
BOOST_DECIMAL_NO_INLINE constexpr auto poly_try_more(const unsigned n, const unsigned m, const poly_arg& xa, const bool diff) noexcept -> poly_try_out<T>
{
    return poly_try<N, Assoc, kind, T>(n, m, xa, diff);
}

// The highest degree of hermite and laguerre: a step adds less than 20500 to the binary exponent of R_k
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE unsigned poly_max_degree {65535U};

// The sign of |x| - 1 for x = sig * 10^e with p digits, or x = 0
constexpr auto poly_versus_one(const u128& sig, const int e, const int p) noexcept -> int
{
    return sig == 0U || e + p < 1 ? -1 : e + p > 1 || sig != pow10(static_cast<u128>(p - 1)) ? 1 : 0;
}

// The degrees of the tries: laguerre past poly_diff_degree takes diff, decimal64_t past poly_two_word_degree takes three
// words at once, and the tries end at poly_try_degree
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE unsigned poly_diff_degree {22U};
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE unsigned poly_two_word_degree {48U};
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE unsigned poly_try_degree {128U};
// P(x) rounded once in the current mode. Where the error interval covers several rounding boundaries, the approximation
// runs again in two more words, and next to the boundaries a search with the exact integers decides, where they fit.
template <poly_kind kind, bool Assoc = false, typename T>
constexpr auto poly_fixed(const unsigned n, const unsigned m, const T x) noexcept -> T
{
    constexpr int p {precision_v<T>};
    constexpr int words {p <= 16 ? 2 : 3};
    int e {};
    const auto sig_x {frexp10(x, &e)};
    const auto sig {static_cast<u128>(sig_x)};
    const bool xneg {signbit(x)};
    // In 64 bits, as the sum of the two arguments of assoc_laguerre can pass 32 bits
    const std::uint64_t nm {std::uint64_t {n} + m};
    // An odd hermite or legendre, and assoc_legendre for an odd l - m, is +0 at x = 0
    if (sig == 0U && kind != poly_kind::laguerre && (n & 1U) != 0U)
    {
        return T {0};
    }
    // A first try where the error interval holds no rounding boundary, below a degree where it seldom decides, and in
    // one word first for decimal32_t
    const bool lag {kind == poly_kind::laguerre};
    const poly_arg xa {sig, e, xneg};
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(p <= 7))
    {
        // The degrees to which one word decides: hermite for |x| < 1, for |x| >= 10 and between, legendre for
        // |x| < 0.1 and for other x, but not past n = 16 for |x| >= 0.5, laguerre for x < 0 and for other x
        const unsigned one {lag ? (xneg ? 28U : 11U)
                            : kind == poly_kind::hermite ? (e + p <= 0 ? 64U : e + p >= 2 ? 40U : 22U)
                            : e + p < 0 ? 96U : n > 16U && sig >= pow10(static_cast<u128>(p - 1)) * 5U ? 0U : 22U};
        if (nm <= one)
        {
            const auto t {poly_try<1, Assoc, kind, T>(n, m, xa, false)};
            if (t.ok)
            {
                return t.value;
            }
        }
    }
    T out {};
    if (poly_exact_small<Assoc>(kind, n, m, sig_x, e, xneg, out))
    {
        return out;
    }
    // Past poly_diff_degree, the bounds of diff stay near |R_k| at each degree, below 2^30 in 256 log2 where each step
    // adds at most gk. lt is the error in the words of T, far below 0 where no try gives it.
    const auto mag {static_cast<std::uint64_t>(e + p > 0 ? e + p : 0)};
    const auto lg {static_cast<std::uint64_t>(poly_lg256(nm + 1U))};
    const std::uint64_t gk {851U * mag + lg + 768U};
    const unsigned top {lag ? (nm * gk < (std::uint64_t {1} << 30U) ? (std::numeric_limits<unsigned>::max)() : 0U) : poly_try_degree};
    const bool diff {lag && nm > poly_diff_degree};
    int lt {poly_no_lt};
    if (nm <= (words == 2 && p > 7 ? poly_two_word_degree : top))
    {
        const auto t {poly_try<words, Assoc, kind, T>(n, m, xa, diff)};
        if (t.ok)
        {
            return t.value;
        }
        lt = t.lt;
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words == 2))
    {
        // Three words decide most of the rest, and cost less than poly_eval in two words
        if (nm <= top)
        {
            const auto t {poly_try_more<3, Assoc, kind, T>(n, m, xa, diff)};
            if (t.ok)
            {
                return t.value;
            }
            // One word less has an error 2^64 times as large
            lt = t.lt == poly_no_lt ? lt : t.lt + poly_word_lt;
        }
    }
    // A try in more words where its error, 2^64 times smaller for each word, lets it decide: decimal128_t takes four
    // words where they do
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words == 3))
    {
        if (lt > 0 && lt - poly_word_lt <= -1024)
        {
            const auto t {poly_try_more<4, Assoc, kind, T>(n, m, xa, diff)};
            if (t.ok)
            {
                return t.value;
            }
            lt = t.lt == poly_no_lt ? lt : t.lt + poly_word_lt;
        }
    }
    if (lt > 0 && lt - 2 * poly_word_lt <= -1024)
    {
        const auto t {poly_try_more<words + 2, Assoc, kind, T>(n, m, xa, diff)};
        if (t.ok)
        {
            return t.value;
        }
    }
    // poly_eval in the same words has the error of the try: above a unit, it seldom decides, and two more words come
    // at once
    const auto h {pow10(static_cast<u128>(37 - p)) * 5U};
    int e10 {};
    bool neg {};
    bool amb {true};
    poly_out r {};
    if (lt <= 0)
    {
        r = poly_eval<words, Assoc>(kind, n, m, sig, e, xneg, p, e10, neg, amb);
    }
    if (lt > 0 || (amb && r.units >= h / 2U))
    {
        r = poly_eval<words + 2, Assoc>(kind, n, m, sig, e, xneg, p, e10, neg, amb);
    }
    // |P| is below 10^(e10 + 39), and at least 10^(e10 + 37) where d - units is: past the range of T, the constructor
    // overflows or underflows in the mode
    const auto p37 {pow10(static_cast<u128>(37))};
    if ((e10 + 37 > std::numeric_limits<T>::max_exponent10 && r.d >= p37 + r.units) || e10 + 40 < etiny_v<T>)
    {
        return T {1U, (e10 > 0 ? 2 : -2) * std::numeric_limits<T>::max_exponent10, neg};
    }
    return amb ? poly_resolve<T, Assoc>(kind, n, m, sig, e, xneg, r, e10, neg) : fx_round<T>(r.d, e10, neg);
}

} // namespace poly_detail
} // namespace detail
} // namespace decimal
} // namespace boost

#undef BOOST_DECIMAL_POLY_RESOLVE_CONSTEXPR

#endif // BOOST_DECIMAL_DETAIL_CMATH_IMPL_POLYNOMIAL_IMPL_HPP
