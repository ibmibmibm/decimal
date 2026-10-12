// Copyright 2024 Matt Borland
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_BETA_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_BETA_HPP

#include <boost/decimal/fwd.hpp> // NOLINT(llvm-include-order)
#include <boost/decimal/detail/concepts.hpp>
#include <boost/decimal/detail/check_non_finite.hpp>
#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/type_traits.hpp>
#include <boost/decimal/detail/cmath/fpclassify.hpp>
#include <boost/decimal/detail/cmath/frexp10.hpp>
#include <boost/decimal/detail/cmath/impl/gamma_impl.hpp>
#include <boost/decimal/detail/cmath/impl/rns.hpp>

namespace boost {
namespace decimal {

namespace detail {

namespace beta_detail {

using gamma_detail::gamma_float;
using gamma_detail::gamma_exp;
using gamma_detail::gamma_parts;

// x + y < 1 for x = sx * 10^ex and y = sy * 10^ey with p digits, as v * 2^n2 * 10^q with q = max(ex, ey) + p: the
// halves of x / 10^q and y / 10^q add up below 1, and the smaller loses only its digits below 2^-64N of the sum
template <int N>
constexpr auto beta_small_sum(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, const int p) noexcept -> gamma_float<N>
{
    const int q {(ex > ey ? ex : ey) + p};
    const auto h {fx_add(fx_shr(fx_from_decimal<N>(sx, q - ex), 1U), fx_shr(fx_from_decimal<N>(sy, q - ey), 1U))};
    unsigned s {};
    const auto v {fx_normalize(h, s)};
    return {v, 1 - static_cast<int>(s), q};
}

// acc * f, or false where it does not fit in 256 bits
constexpr auto beta_mul(u256& acc, const boost::int128::uint128_t& f) noexcept -> bool
{
    std::uint64_t r[6] {};
    const std::uint64_t fw[2] {f.low, f.high};
    for (int j {}; j < 2; ++j)
    {
        std::uint64_t carry {};
        for (int i {}; i < 4; ++i)
        {
            const auto t {boost::int128::uint128_t {acc[static_cast<std::size_t>(i)]} * fw[j] + r[i + j] + carry};
            r[i + j] = t.low;
            carry = t.high;
        }
        r[4 + j] = carry;
    }
    acc = u256 {r[3], r[2], r[1], r[0]};
    return (r[4] | r[5]) == 0U;
}

// acc * 10^d, or false where it does not fit in 256 bits
constexpr auto beta_mul_pow10(u256& acc, int d) noexcept -> bool
{
    for (; d > 0; d -= 38)
    {
        if (!beta_mul(acc, pow10(static_cast<boost::int128::uint128_t>(d < 38 ? d : 38))))
        {
            return false;
        }
    }
    return true;
}

// The other argument z = a * 10^-k of beta(n, z) for an integer n in [2, 35], or n = 0 for none
struct beta_integer
{
    boost::int128::uint128_t a;
    int k;
    unsigned n;
};

// The most bits of the integers of an exact step: 10^6200 in the range of decimal128_t, with 900 bits more
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int beta_max_bits {21504};

constexpr auto beta_bits(const boost::int128::uint128_t& v) noexcept -> int
{
    return 128 - countl_zero(v);
}

// 10^j is below 2^beta_ten_bits(j) for j >= 0, and v * 10^j is below 2^(beta_bits(v) + beta_ten_bits(j))
constexpr auto beta_ten_bits(const int j) noexcept -> int
{
    return ((j * 1701) >> 9) + 1;
}

constexpr auto beta_max(const int a, const int b) noexcept -> int
{
    return a > b ? a : b;
}

// a - b modulo 2^63 - c
constexpr auto beta_rns_sub(const std::uint64_t a, const std::uint64_t b, const std::uint64_t c) noexcept -> std::uint64_t
{
    return a >= b ? a - b : a + ((UINT64_C(1) << 63U) - c - b);
}

constexpr auto beta_rns_ten(const int j, const std::uint64_t c) noexcept -> std::uint64_t
{
    return rns_pow(10U, static_cast<std::uint64_t>(beta_max(j, 0)), c);
}

// (m - 1)! 10^(s m) - B 10^q prod (sig 10^up + i 10^s) for i < m, over 10^min(s m, q), by residues: d = q - s m
struct beta_product_gap
{
    boost::int128::uint128_t sig;
    boost::int128::uint128_t b;
    unsigned m;
    int up;
    int s;
    int d;

    constexpr auto operator()(const unsigned i, std::uint64_t* const r) const noexcept -> void
    {
        for (unsigned l {}; l < 2U; ++l)
        {
            const auto c {rns_offset(i + l)};
            const auto p {(UINT64_C(1) << 63U) - c};
            auto f {rns_mul(rns_red(sig, c), beta_rns_ten(up, c), c)};
            const auto step {beta_rns_ten(s, c)};
            auto rhs {rns_mul(rns_red(b, c), beta_rns_ten(d, c), c)};
            for (unsigned k {}; k < m; ++k)
            {
                rhs = rns_mul(rhs, f, c);
                f += step;
                f -= f >= p ? p : 0U;
            }
            r[l] = beta_rns_sub(rns_mul(rns_red(gamma_detail::gamma_at(m), c), beta_rns_ten(-d, c), c), rhs, c);
        }
    }

    constexpr auto bits() const noexcept -> int
    {
        const int f {beta_max(beta_bits(sig) + beta_ten_bits(up), 6 + beta_ten_bits(s)) + 1};
        return beta_max(128 + beta_ten_bits(beta_max(-d, 0)), beta_bits(b) + f * static_cast<int>(m) + beta_ten_bits(beta_max(d, 0))) + 3;
    }
};

// (m - 1)! 10^t - B sig^m 10^d (10^t + u), over 10^min(d, 0), as in beta_product_gap for the leading term of its product
struct beta_power_gap
{
    boost::int128::uint128_t sig;
    boost::int128::uint128_t b;
    unsigned m;
    int d;
    int t;
    unsigned u;

    constexpr auto operator()(const unsigned i, std::uint64_t* const r) const noexcept -> void
    {
        for (unsigned l {}; l < 2U; ++l)
        {
            const auto c {rns_offset(i + l)};
            const auto ten {beta_rns_ten(t, c)};
            const auto lhs {rns_mul(rns_mul(rns_red(gamma_detail::gamma_at(m), c), beta_rns_ten(-d, c), c), ten, c)};
            const auto lead {rns_mul(rns_mul(rns_red(b, c), rns_pow(rns_red(sig, c), m, c), c), beta_rns_ten(d, c), c)};
            r[l] = beta_rns_sub(lhs, rns_mul(lead, ten + u, c), c);
        }
    }

    constexpr auto bits() const noexcept -> int
    {
        return beta_max(128 + beta_ten_bits(beta_max(-d, 0)), beta_bits(b) + beta_bits(sig) * static_cast<int>(m) + beta_ten_bits(beta_max(d, 0))) + beta_ten_bits(t) + 4;
    }
};

// (n 10^-min(j, 0) - b sx sy 10^max(j, 0)) 10^max(w, 0) - c n sx sy 10^-min(w, 0) for n = sx 10^kx + sy 10^ky
struct beta_sum_gap
{
    boost::int128::uint128_t sx;
    boost::int128::uint128_t sy;
    boost::int128::uint128_t b;
    int kx;
    int ky;
    int j;
    int w;
    std::uint64_t c;

    constexpr auto operator()(const unsigned i, std::uint64_t* const r) const noexcept -> void
    {
        for (unsigned l {}; l < 2U; ++l)
        {
            const auto o {rns_offset(i + l)};
            const auto x {rns_red(sx, o)};
            const auto y {rns_red(sy, o)};
            const auto d {rns_mul(x, y, o)};
            const auto n {rns_dot(x, beta_rns_ten(kx, o), y, beta_rns_ten(ky, o), o)};
            const auto gap {beta_rns_sub(rns_mul(n, beta_rns_ten(-j, o), o), rns_mul(rns_mul(rns_red(b, o), d, o), beta_rns_ten(j, o), o), o)};
            r[l] = beta_rns_sub(rns_mul(gap, beta_rns_ten(w, o), o), rns_mul(rns_mul(rns_mul(n, d, o), c, o), beta_rns_ten(-w, o), o), o);
        }
    }

    // The bits of n sx sy
    constexpr auto product_bits() const noexcept -> int
    {
        return n_bits() + beta_bits(sx) + beta_bits(sy);
    }

    constexpr auto n_bits() const noexcept -> int
    {
        return beta_max(beta_bits(sx) + beta_ten_bits(kx), beta_bits(sy) + beta_ten_bits(ky)) + 1;
    }

    constexpr auto bits() const noexcept -> int
    {
        const int gap {beta_max(n_bits() + beta_ten_bits(beta_max(-j, 0)), beta_bits(b) + beta_bits(sx) + beta_bits(sy) + beta_ten_bits(beta_max(j, 0)))};
        return beta_max(gap + beta_ten_bits(beta_max(w, 0)), 15 + product_bits() + beta_ten_bits(beta_max(-w, 0))) + 3;
    }
};

// The sign of the integer of f, or rns_unknown where it does not fit
template <typename F>
BOOST_DECIMAL_NO_INLINE constexpr auto beta_sign(const F& f) noexcept -> int
{
    rns_sum a {};
    return f.bits() > beta_max_bits ? rns_unknown : rns_sum_of(f, f.bits(), 0, a);
}

// The sign of (m - 1)! - b 10^q z (z + 1) ... (z + m - 1) for z = sig * 10^e, or rns_unknown
constexpr auto beta_product_sign(const boost::int128::uint128_t& sig, const int e, const boost::int128::uint128_t& b, const int q, const unsigned m) noexcept -> int
{
    if (e >= 5)
    {
        // The product is above z^m, and below z^m (1 + m^2 / z) < z^m (1 + 10^-t): far fewer primes decide by z^m
        beta_power_gap f {sig, b, m, q + e * static_cast<int>(m), 0, 0U};
        const int above {beta_sign(f)};
        if (above == 0 || above == -1)
        {
            return -1;
        }
        f.t = e < 64 ? e - 4 : 60;
        f.u = 1U;
        if (above == 1 && beta_sign(f) == 1)
        {
            return 1;
        }
    }
    const int s {e < 0 ? -e : 0};
    return beta_sign(beta_product_gap {sig, b, m, e > 0 ? e : 0, s, q - s * static_cast<int>(m)});
}

// The boundary digits * 10^exp10 with one digit more than T, rounded once in the current mode
template <typename T>
constexpr auto beta_round_boundary(const boost::int128::uint128_t& digits, const int exp10) noexcept -> T
{
    const int t {num_digits(digits) - std::numeric_limits<T>::digits10 - 1};
    return T {digits / pow10(static_cast<boost::int128::uint128_t>(t)), exp10 + t};
}

// What beta_exact_side finds: the digits are not next to a boundary, they moved to the side of the value, the value is
// the boundary, or nothing, as the integers do not fit or are not tried
enum class beta_side { away, decided, tie, unknown };

// Digits of beta(m, z) with an error below a unit, next to a boundary b, move to b - 1 below b or to b above it.
// beta(m, z) is (m - 1)! / (z (z + 1) ... (z + m - 1)) for z = sig * 10^e and an integer m in [2, 35].
constexpr auto beta_exact_side(boost::int128::uint128_t& digits, const int exp10, const int p, const unsigned m, const boost::int128::uint128_t& sig, const int e) noexcept -> beta_side
{
    const auto unit {pow10(static_cast<boost::int128::uint128_t>(num_digits(digits) - p - 1)) * 5U};
    const auto r {digits % unit};
    if (r > 2U && r < unit - 2U)
    {
        return beta_side::away;
    }
    const auto b {r <= 2U ? digits - r : digits + (unit - r)};
    const int side {beta_product_sign(sig, e, b, exp10, m)};
    if (side == rns_unknown)
    {
        return beta_side::unknown;
    }
    digits = side < 0 ? b - 1U : b;
    return side == 0 ? beta_side::tie : beta_side::decided;
}

// The digits of beta(x, y) next to a boundary b for x + y < 10^-4, as in beta_exact_side: beta(x, y) is below S = 1 / x
// + 1 / y by 1.6448 to 1.645 times x + y, and the digits stay where S - b is between these or the integers do not fit
constexpr auto beta_sum_side(boost::int128::uint128_t& digits, const int exp10, const int p, const boost::int128::uint128_t& sx, const int ex,
                             const boost::int128::uint128_t& sy, const int ey) noexcept -> void
{
    const auto unit {pow10(static_cast<boost::int128::uint128_t>(num_digits(digits) - p - 1)) * 5U};
    const auto r {digits % unit};
    if (r > 2U && r < unit - 2U)
    {
        return;
    }
    const auto b {r <= 2U ? digits - r : digits + (unit - r)};
    const int lo {ex < ey ? ex : ey};
    const int hi {ex < ey ? ey : ex};

    // x + y = n 10^lo and x y = d 10^(lo + hi), thus S - b = v 10^u / d with u = min(-hi, exp10) for the integer
    // v = n 10^(-hi - u) - b d 10^(exp10 - u)
    const int shift {exp10 + hi};
    beta_sum_gap f {sx, sy, b, ex - lo, ey - lo, shift, 0, 0U};
    const int side {beta_sign(f)};
    if (side == rns_unknown)
    {
        return;
    }
    if (side <= 0)
    {
        digits = b - 1U;
        return;
    }

    // The gap S - b against c (x + y): v 10^w against 10^4 c n d with w = u - lo + 4, and 10^w alone can be above
    // 16450 n d
    f.w = (shift >= 0 ? -hi : exp10) - lo + 4;
    if (f.w > 0 && (std::int64_t {f.w} * 1700) / 512 > f.product_bits() + 15)
    {
        digits = b;
        return;
    }
    f.c = 16448U;
    const int low {beta_sign(f)};
    f.c = 16450U;
    if (low == -1 || low == 0)
    {
        digits = b - 1U;
    }
    else if (low == 1 && beta_sign(f) != -1)
    {
        digits = b;
    }
}

// Whether beta(n, z) = (n - 1)! / (z (z + 1) ... (z + n - 1)) is r * 10^q exactly: r * prod (a + i 10^k) * 10^q =
// (n - 1)! * 10^(kn), in 256 bits. Where it does not fit, the result is not exact. From k = 36 on, the parts of the
// factors prime to 10 multiply past (n - 1)!, and below, the factors fit in 128 bits.
constexpr auto beta_is_exact(const beta_integer& b, const boost::int128::uint128_t& r, const int q) noexcept -> bool
{
    if (b.k >= 36)
    {
        return false;
    }
    u256 lhs {r};
    u256 rhs {gamma_detail::gamma_at(b.n)};
    const auto step {pow10(static_cast<boost::int128::uint128_t>(b.k))};
    for (unsigned i {}; i < b.n; ++i)
    {
        if (!beta_mul(lhs, b.a + step * i))
        {
            return false;
        }
    }
    const int d {q - b.k * static_cast<int>(b.n)};
    return (d >= 0 ? beta_mul_pow10(lhs, d) : beta_mul_pow10(rhs, -d)) && lhs == rhs;
}

// Whether digits with a relative error below 2^-bits can round another way than the exact value: the boundaries
// are the multiples of half a unit in the last of p digits
template <typename digits_type>
constexpr auto beta_near_boundary(const digits_type& digits, const int p, const int bits) noexcept -> bool
{
    const auto m {pow10(static_cast<digits_type>(num_digits(digits) - p - 1)) * 5U};
    const auto r {digits % m};
    const auto w {(digits >> bits) + 1U};
    return r < w || r > m - w;
}

// beta(m, M) = 1 / m + d in out for a tiny m = sm * 10^em: d > 0 for M < 1, d < 0 for M > 1, 10^low < |d| < 10^bound.
// An exact 1 / m moves to the side of d, else out is 1 / m, or the value past one integer of the quotient, or false.
template <typename T>
constexpr auto beta_tiny(const boost::int128::uint128_t& sm, const int em, const bool above, const int low, const int bound, T& out) noexcept -> bool
{
    constexpr int p {std::numeric_limits<T>::digits10};

    const auto r {impl::div_mod(umul256(pow10(static_cast<boost::int128::uint128_t>(p)), pow10(static_cast<boost::int128::uint128_t>(p))), sm)};
    const auto q {static_cast<boost::int128::uint128_t>(r.quotient)};
    const auto rem {static_cast<boost::int128::uint128_t>(r.remainder)};
    const int e {-em - 2 * p};
    if (rem == 0U)
    {
        out = T {above ? q * 10U + 1U : q * 10U - 1U, e - 1};
        return bound < e;
    }
    // |d| < 10^bound <= 10^e * gap / sm, with gap = min(rem, sm - rem) >= 10^(digits of gap - 1)
    const auto gap {rem < sm - rem ? rem : sm - rem};
    out = T {q * 10U + 5U, e - 1};
    if (bound + num_digits(sm) <= e + num_digits(gap) - 1)
    {
        return true;
    }
    // 10^e * near / sm < 10^low < |d| < 10^bound <= 10^e, for the distance near to the integer on the side of d
    out = T {(above ? q + 1U : q - 1U) * 10U + 5U, e - 1};
    return bound <= e && low + num_digits(sm) - 1 >= e + num_digits(above ? sm - rem : rem);
}

// c = u (1/2 - u (1/3 - u / 4)), so that ln(1 + u) / u = 1 - c for u < 10^-15
constexpr auto beta_log_rest(const fx<3>& u) noexcept -> fx<3>
{
    const auto one {fx_one<3>()};
    return fx_mul(u, fx_sub(fx_shr(one, 1U), fx_mul(u, fx_sub(fx_div_small(one, 3U), fx_shr(u, 2U)))));
}

// sum over k of (-1)^(k + 1) f(k) c_k w^k for the terms c_k of digamma_x64, with f = 1, 2k, 2k (2k + 1) for d = 0, 1, 2
constexpr auto beta_digamma_sum(const fx<3>& w, const unsigned d) noexcept -> fx<3>
{
    fx<3> s {};
    for (std::uint64_t k {19U}; k > 0U; --k)
    {
        const auto c {fx_mul_small(fx_table::digamma_x64[k - 1U], d == 0U ? 1U : d == 1U ? 2U * k : 2U * k * (2U * k + 1U))};
        s = fx_mul(w, fx_sub(c, s));
    }
    return s;
}

// beta(m, M) = 1 / m + g in out for m = sm 10^em < 10^-17 and M = sM 10^eM >= 10^-5, with g = expm1(S) / m and S / m =
// (lgamma(1 + m) - lgamma(M + m) + lgamma(M)) / m from series in m with no cancellation in m. False if g is not sure.
template <typename T>
constexpr auto beta_lead(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& sM, const int eM, T& out) noexcept -> bool
{
    constexpr int p {std::numeric_limits<T>::digits10};
    const int mag_M {eM + p};
    const auto one {fx_one<3>()};
    const auto x {fx_from_decimal<3>(sm, -em)};
    const auto& zeta {fx_table::lgamma_zeta};

    // S / m = pos - neg. lgamma(1 + m) / m = -euler + m (zeta(2) / 2 - m (zeta(3) / 3 - m zeta(4) / 4))
    const auto z4 {fx_add(zeta[2], fx_shr(one, 2U))};
    const auto z3 {fx_sub(fx_add(zeta[1], fx_div_small(one, 3U)), fx_mul(x, z4))};
    auto pos {fx_widen(fx_mul(x, fx_sub(fx_add(zeta[0], fx_shr(one, 1U)), fx_mul(x, z3))))};
    auto neg {fx_widen(fx_sub(one, fx_table::one_minus_euler))};

    // lgamma(M) = lgamma(z) - sum ln(M + i), z = M + n in [64, 65). ln(1 + m r) / m = r (1 - c) for r = 1 / (M + i)
    auto z {mag_M <= 16 ? gamma_detail::gamma_wide<3>(sM, eM) : fx_wide<3> {}};
    const bool shift {mag_M <= 2 && fx_wide_whole(z) < 64U};
    if (mag_M <= 0)
    {
        // 1 / M = 10^-mag_M / t for t = sM 10^-p in [0.1, 1)
        unsigned s2 {};
        const auto v {fx_normalize(fx_from_decimal<3>(sM, p), s2)};
        const auto rt {fx_wide_shl(fx_widen(fx_recip(v)), s2)};
        fx_wide<3> r {};
        fx_mul_add(fx_make_span(r.w), fx_make_span(rt.w), pow10(static_cast<std::uint64_t>(-mag_M)));
        pos = fx_wide_add(pos, r);
        neg = fx_wide_add(neg, fx_wide_mul(r, beta_log_rest(fx_low<3>(fx_wide_mul(r, x).w))));
        z = fx_wide_add(z, fx_wide_int<3>(1U));
    }
    while (shift && fx_wide_whole(z) < 64U)
    {
        const auto f {gamma_detail::gamma_normalize(z)};
        const auto r {fx_shr(fx_recip(f.v), static_cast<unsigned>(f.n2))};
        pos = fx_wide_add(pos, fx_widen(r));
        neg = fx_wide_add(neg, fx_widen(fx_mul(r, beta_log_rest(fx_mul(x, r)))));
        z = fx_wide_add(z, fx_wide_int<3>(1U));
    }

    // (lgamma(z + m) - lgamma(z)) / m = (1 - rz / 2) (1 - c) + ln(z) + u (1 - c) - 1 - P0 + u / 2 P1 - u^2 / 6 P2 for
    // rz = 1 / z, u = m rz and the sums P of beta_digamma_sum in w = (64 rz)^2
    fx<3> rz {};
    if (shift)
    {
        const auto f {gamma_detail::gamma_normalize(z)};
        rz = fx_shr(fx_recip(f.v), static_cast<unsigned>(f.n2));
        neg = fx_wide_add(neg, log_detail::log_wide_of(f.v, f.n2, 0, log_detail::log_base::e));
    }
    else
    {
        rz = gamma_detail::gamma_recip<3>(sM, p, eM);
        neg = fx_wide_add(neg, log_detail::log_wide_of<3>(sM, eM, log_detail::log_base::e));
    }
    const auto u {fx_mul(x, rz)};
    const auto c {beta_log_rest(u)};
    const auto w64 {fx_mul_small(rz, 64U)};
    const auto w {fx_mul(w64, w64)};
    neg = fx_wide_add(neg, fx_widen(fx_add(fx_shr(fx_mul(rz, c), 1U), fx_mul(u, fx_sub(one, c)))));
    neg = fx_wide_add(neg, fx_widen(fx_shr(fx_mul(u, beta_digamma_sum(w, 1U)), 1U)));
    pos = fx_wide_add(pos, fx_widen(fx_add(fx_add(fx_shr(rz, 1U), c), beta_digamma_sum(w, 0U))));
    pos = fx_wide_add(pos, fx_widen(fx_div_small(fx_mul(fx_mul(u, u), beta_digamma_sum(w, 2U)), 6U)));

    // g = h expm1(S) / S for h = S / m. Its error is below 2^-182 (1 + h^2): gamma_lead_round takes m h^2 < 10^-17.
    bool neg_h {};
    const auto h {fx_wide_abs(fx_wide_add(pos, neg, true), neg_h)};
    const auto g {fx_wide_mul(h, gamma_detail::gamma_expm1_ratio(fx_low<3>(fx_wide_mul(h, x).w), neg_h))};
    const auto whole {fx_wide_whole(g)};
    const int j {whole == 0U ? 0 : num_digits(whole)};
    if (g.w[3] >= (UINT64_C(1) << 60U) || em + p + 2 * j > -17)
    {
        return false;
    }
    const auto gj {fx_low<3>((j == 0 ? g : fx_wide_mul(g, fx_from_decimal<3>(1U, j))).w)};
    return gamma_detail::gamma_lead_round(sm, em, gj, j, neg_h, false, out);
}

// The same for m < 10^-2 and M = 1 + eps or 1 - eps (below), with eps = se 10^ee < 10^-2 and m eps < 10^-17:
// S = -m eps W for W = sum of (-1)^n zeta(n) / n q_n, q_2 = 2 and q_(n + 1) = (m + eps) q_n + m^(n - 1) + eps^(n - 1)
template <typename T>
constexpr auto beta_near_one(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& se, const int ee, const bool below, T& out) noexcept -> bool
{
    constexpr int p {std::numeric_limits<T>::digits10};
    const int nd {num_digits(se)};
    const int mag_m {em + p};
    const int mag_e {ee + nd};
    const int mag {mag_m > mag_e ? mag_m : mag_e};
    if (mag > -2 || mag_m + mag_e > -17)
    {
        return false;
    }
    const auto one {fx_one<3>()};
    const auto x {fx_from_decimal<3>(sm, -em)};
    const auto eps {fx_from_decimal<3>(se, -ee)};
    const auto sum {fx_signed_add<3>({x, false}, {eps, below})};

    // The terms from m^56 or eps^56 on are below 2^-186
    const int last {2 + (55 - mag) / -mag};
    fx_signed<3> q {fx_int<3>(2U), false};
    fx_signed<3> w {};
    auto xn {x};
    fx_signed<3> en {eps, below};
    for (int n {2}; n <= last; ++n)
    {
        const auto zn {fx_add(fx_table::lgamma_zeta[n - 2], fx_div_small(one, static_cast<std::uint64_t>(n)))};
        w = fx_signed_add<3>(w, {fx_mul(zn, q.m), q.neg != ((n & 1) != 0)});
        q = fx_signed_add<3>(fx_signed_add<3>({fx_mul(sum.m, q.m), sum.neg != q.neg}, {xn, false}), en);
        xn = fx_mul(xn, x);
        en = {fx_mul(en.m, eps), en.neg != below};
    }
    if (w.neg)
    {
        return false;
    }
    // g = -eps W expm1(S) / S, as (t W / 10) 10^(mag_e + 1) with eps = t 10^mag_e
    const auto ratio {gamma_detail::gamma_expm1_ratio(fx_mul(fx_mul(x, eps), w.m), !below)};
    const auto g {fx_div_small(fx_mul(fx_mul(fx_from_decimal<3>(se, nd), w.m), ratio), 10U)};
    return gamma_detail::gamma_lead_round(sm, em, g, mag_e + 1, !below, false, out);
}

// beta(x, y) in out from beta_lead or beta_near_one with the smaller argument as m, or false if none applies or is sure
template <typename T>
constexpr auto beta_lead_of(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, T& out) noexcept -> bool
{
    constexpr int p {std::numeric_limits<T>::digits10};
    const bool x_min {ex < ey || (ex == ey && sx < sy)};
    const auto& sm {x_min ? sx : sy};
    const int em {x_min ? ex : ey};
    const auto& sM {x_min ? sy : sx};
    const int eM {x_min ? ey : ex};
    if (em + p <= -17 && eM + p >= -4 && beta_lead<T>(sm, em, sM, eM, out))
    {
        return true;
    }
    if (em + p > -2 || (eM + p != 0 && eM + p != 1))
    {
        return false;
    }
    const auto one {pow10(static_cast<boost::int128::uint128_t>(-eM))};
    return beta_near_one<T>(sm, em, eM + p == 0 ? one - sM : sM - one, eM, eM + p == 0, out);
}

// Divides v by its factors 2 and 5, and adds count to twos and fives for each
template <typename U>
constexpr auto beta_strip(U& v, const std::int64_t count, std::int64_t& twos, std::int64_t& fives) noexcept -> void
{
    for (; v % 2U == 0U; v /= 2U)
    {
        twos += count;
    }
    for (; v % 5U == 0U; v /= 5U)
    {
        fives += count;
    }
}

// For an integer m = sm * 10^em, the digits of (m - 1)! / sM^m if it is a decimal of at most 38 digits, else 0.
// A prime other than 2 and 5 in sM has a higher power in sM^m than in (m - 1)!, and sM has no trailing zeros here.
constexpr auto beta_large_short(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& sM) noexcept -> boost::int128::uint128_t
{
    if (!gamma_detail::gamma_is_integer(sm, em))
    {
        return 0U;
    }
    const auto limit {pow10(static_cast<boost::int128::uint128_t>(38))};
    const auto m {static_cast<std::uint64_t>(gamma_detail::gamma_integer_of(sm, em))};
    auto rest {remove_trailing_zeros(sM).trimmed_number};
    std::int64_t twos {0};
    std::int64_t fives {0};
    beta_strip(rest, -static_cast<std::int64_t>(m), twos, fives);
    if (rest != 1U)
    {
        return 0U;
    }
    // A product of 39 digits or more is not a short decimal: the tests before each product keep it from wrapping
    boost::int128::uint128_t q {1U};
    for (std::uint64_t j {2}; j < m; ++j)
    {
        auto t {j};
        beta_strip(t, 1, twos, fives);
        if (q > (limit - 1U) / t)
        {
            return 0U;
        }
        q *= t;
    }
    // q 2^twos 5^fives has the digits of q 2^(twos - fives) or q 5^(fives - twos)
    const std::uint64_t factor {twos < fives ? UINT64_C(5) : UINT64_C(2)};
    for (auto left {twos < fives ? fives - twos : twos - fives}; left > 0; --left)
    {
        if (q > (limit - 1U) / factor)
        {
            return 0U;
        }
        q *= factor;
    }
    return q;
}

// ln beta(m, M) - ln gamma(m) in five words as in beta_large, with d from the terms of the Stirling series to 1 / M^5:
// -d = r / (12 M (1 + r)) - (1 - (1 + r)^-3) / (360 M^3) + 5 r / (1260 M^5), past which the terms are below 2^-330
BOOST_DECIMAL_NO_INLINE constexpr auto beta_large_rest_wide(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& sM, const int eM, const fx_wide<5>& ln_m) noexcept -> fx_wide<5>
{
    const auto mw {exp_detail::exp_wide_value(sm, em)};
    const auto m14 {fx_wide_shr(mw, 14U)};
    const auto m_ln {fx_wide_shl(fx_wide_mul(mw, fx_wide_shr(ln_m, 14U)), 14U)};
    // 1 / M as in gamma_recip, with sig * 10^-k from log_from_decimal
    const int nd {num_digits(sM)};
    unsigned s {};
    const auto v {fx_normalize(log_detail::log_from_decimal<5>(sM, nd), s)};
    const auto inv {fx_div(fx_shl(log_detail::log_from_decimal<5>(1U, eM + nd), s), v)};
    const auto r {fx_shl(fx_mul(inv, m14), 14U)};
    const auto a {fx_shl(fx_mul(r, m14), 14U)};

    // A, ln(1 + r) / 2, 1 / (1 + r) and 1 - (1 + r)^-3 as alternating sums
    fx<5> sum_a {};
    fx<5> half_ln {};
    fx<5> recip {};
    fx<5> cube {};
    auto pw {fx_one<5>()};
    for (std::uint64_t j {1}; fx_countl_zero(pw) < 64 * 5; ++j)
    {
        const bool odd {(j & 1U) != 0U};
        const auto ta {fx_div_small(pw, j * (j + 1U))};
        recip = odd ? fx_add(recip, pw) : fx_sub(recip, pw);
        pw = fx_mul(pw, r);
        const auto tb {fx_div_small(pw, 2U * j)};
        const auto tc {fx_mul_small(pw, (j + 1U) * (j + 2U) / 2U)};
        sum_a = odd ? fx_add(sum_a, ta) : fx_sub(sum_a, ta);
        half_ln = odd ? fx_add(half_ln, tb) : fx_sub(half_ln, tb);
        cube = odd ? fx_add(cube, tc) : fx_sub(cube, tc);
    }
    const auto inv2 {fx_mul(inv, inv)};
    const auto inv3 {fx_mul(inv2, inv)};
    auto d {fx_div_small(fx_mul(fx_mul(r, inv), recip), 12U)};
    d = fx_sub(d, fx_div_small(fx_mul(cube, inv3), 360U));
    d = fx_add(d, fx_div_small(fx_mul(r, fx_mul(inv3, inv2)), 252U));
    return fx_wide_add(fx_widen(fx_add(half_ln, d)), fx_wide_add(m_ln, fx_widen(fx_mul(a, sum_a))), true);
}

// The logarithms and the series run in turns, so that the stack holds one of them only
BOOST_DECIMAL_NO_INLINE constexpr auto beta_large_ln_wide(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& sM, const int eM) noexcept -> fx_wide<5>
{
    const auto ln_m {log_detail::log_wide_of<5>(sM, eM, log_detail::log_base::e)};
    return fx_wide_add(gamma_detail::lgamma_wide(sm, em, false), beta_large_rest_wide(sm, em, sM, eM, ln_m));
}

// beta(m, M) = gamma(m) M^-m e^-(F + d) for M = sM * 10^eM >= 10^15 and 0 < m = sm * 10^em < 10^4, with r = m / M:
// F = (M + m - 1/2) ln(1 + r) - m = r m A - ln(1 + r) / 2 for A = sum (-r)^(j - 1) / (j^2 + j), d = r (r - 1) / (12 M)
template <typename T, int N>
constexpr auto beta_large(const boost::int128::uint128_t& sm, const int em, const boost::int128::uint128_t& sM, const int eM) noexcept -> T
{
    constexpr int p {std::numeric_limits<T>::digits10};

    const auto gm {gamma_detail::gamma_positive<N>(sm, em, p)};
    const auto mw {gamma_detail::gamma_wide<N>(sm, em)};
    // m < 10^4 < 2^14 and ln(M) < 2^14, so m / 2^14 and ln(M) / 2^14 fit below 1
    const auto m14 {fx_wide_shr(mw, 14U)};
    const int nd {num_digits(sM)};
    const auto ln_m {log_detail::log_wide_of<N>(sM, eM, log_detail::log_base::e)};

    // m ln(M) = m * (ln(M) / 2^14) * 2^14
    const auto m_ln {fx_wide_shl(fx_wide_mul(mw, fx_wide_shr(ln_m, 14U)), 14U)};

    // 1 / M, r = m / M and a = r m
    const auto inv {gamma_detail::gamma_recip<N>(sM, nd, eM)};
    const auto r {fx_shl(fx_mul(inv, m14), 14U)};
    const auto a {fx_shl(fx_mul(r, m14), 14U)};

    // A and ln(1 + r) / 2 as alternating sums, which stay between 0 and their first terms
    fx<N> sum_a {};
    fx<N> half_ln {};
    auto pw {fx_one<N>()};
    for (std::uint64_t j {1}; fx_countl_zero(pw) < 64 * N; ++j)
    {
        const auto ta {fx_div_small(pw, j * (j + 1U))};
        pw = fx_mul(pw, r);
        const auto tb {fx_div_small(pw, 2U * j)};
        sum_a = (j & 1U) != 0U ? fx_add(sum_a, ta) : fx_sub(sum_a, ta);
        half_ln = (j & 1U) != 0U ? fx_add(half_ln, tb) : fx_sub(half_ln, tb);
    }

    // st = st(m) - m ln(M) - F - d = st(m) - m ln(M) - a A - q r + ln(1 + r) / 2 + q, with q = r / (12 M)
    const auto q {fx_div_small(fx_mul(r, inv), 12U)};
    auto st {fx_wide_add(gm.st, m_ln, true)};
    st = fx_wide_add(st, fx_widen(fx_add(fx_mul(a, sum_a), fx_mul(q, r))), true);
    st = fx_wide_add(st, fx_widen(fx_add(half_ln, q)));
    std::uint64_t rest {};
    const auto res {gamma_detail::gamma_exp_digits<T>(st, gamma_detail::gamma_frecip(gm.c), fx_is(N == 3 && p > 16) ? &rest : nullptr)};
    if (res.kind != exp_detail::exp_kind::digits)
    {
        return exp_detail::exp10_beyond<T, N>(res.kind, false);
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N < 3))
    {
        if (beta_near_boundary(res.digits, p, 72))
        {
            return beta_large<T, (N < 3 ? N + 1 : 3)>(sm, em, sM, eM);
        }
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 3))
    {
        // Next to a rounding boundary, 1 / m + d with d by itself decides for a tiny m
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(p > 16))
        {
            T lead {};
            if (fx_near_boundary(res.digits, 3U) && em + p <= -17 && beta_lead<T>(sm, em, sM, eM, lead))
            {
                return lead;
            }
        }
        // For an integer m, the exact rational value decides next to a boundary
        boost::int128::uint128_t digits {res.digits};
        const bool is_small {gamma_detail::gamma_is_integer(sm, em) && gamma_detail::gamma_integer_of(sm, em) <= 35U};
        const auto status {is_small ? beta_exact_side(digits, res.exp10, p, static_cast<unsigned>(gamma_detail::gamma_integer_of(sm, em)), sM, eM) : beta_side::unknown};
        if (status == beta_side::tie)
        {
            return beta_round_boundary<T>(digits, res.exp10);
        }
        // Else digits on a boundary mean a value above it, but for an integer m the result is below (m - 1)! / M^m,
        // by a gap the digits can not show if that value is the boundary
        const auto unit {pow10(static_cast<boost::int128::uint128_t>(num_digits(digits) - p - 1)) * 5U};
        if (status == beta_side::unknown && digits % unit == 0U && remove_trailing_zeros(digits).trimmed_number == beta_large_short(sm, em, sM))
        {
            --digits;
        }
        else if (fx_is(p > 16) && status != beta_side::decided)
        {
            // For decimal128_t next to a rounding boundary b, the digits are b where ln beta(m, M) >= ln(b) in five
            // words, else b - 1
            int q10 {res.exp10};
            boost::int128::uint128_t bound {};
            if (exp_detail::exp_next_to_boundary(res.digits, rest, q10, bound, fx_wide_window))
            {
                return fx_round<T>(static_cast<decltype(res.digits)>(gamma_detail::gamma_boundary_digits(beta_large_ln_wide(sm, em, sM, eM), bound, q10)), q10, false);
            }
        }
        return fx_round<T>(static_cast<decltype(res.digits)>(digits), res.exp10, false);
    }
    else
    {
        return fx_round<T>(res.digits, res.exp10, false);
    }
}

// beta(x, y) = c * e^st for x + y < 20, with gamma(z) = c(z) * e^st(z) from gamma_poly_up
template <int N>
constexpr auto beta_poly(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, const int p) noexcept
    -> std::enable_if_t<(N < 3), gamma_exp<N>>
{
    const auto wx {gamma_detail::gamma_wide<N>(sx, ex)};
    const auto wy {gamma_detail::gamma_wide<N>(sy, ey)};
    const auto w {fx_wide_add(wx, wy)};
    const auto gx {gamma_detail::gamma_poly_up(wx, fx_wide_whole(wx) == 0U ? gamma_detail::gamma_fdec<N>(sx, p, ex) : gamma_float<N> {})};
    const auto gy {gamma_detail::gamma_poly_up(wy, fx_wide_whole(wy) == 0U ? gamma_detail::gamma_fdec<N>(sy, p, ey) : gamma_float<N> {})};
    const auto gs {gamma_detail::gamma_poly_up(w, fx_wide_whole(w) == 0U ? beta_small_sum<N>(sx, ex, sy, ey, p) : gamma_float<N> {})};
    const auto c {gamma_detail::gamma_fmul(gamma_detail::gamma_fmul(gx.c, gy.c), gamma_detail::gamma_frecip(gs.c))};
    return {fx_wide_add(fx_widen(fx_add(gx.st, gy.st)), fx_widen(gs.st), true), c};
}

// Three words do not use beta_poly: this overload only lets the call that fx_is(N < 3) rules out compile in C++14
template <int N>
constexpr auto beta_poly(const boost::int128::uint128_t&, int, const boost::int128::uint128_t&, int, int) noexcept
    -> std::enable_if_t<(N == 3), gamma_exp<N>>
{
    return {};
}

// ln gamma(z) added to st for z = sig * 10^e >= 10, else gamma(z) multiplied into c, and the error of the step in err
constexpr auto beta_add_gamma(const fx_wide<2>& z, const boost::int128::uint128_t& sig, const int e, const int p, fx_wide<2>& st, gamma_float<1>& c, std::uint64_t& err) noexcept -> void
{
    const auto n {fx_wide_whole(z)};
    if (n >= 10U)
    {
        st = fx_wide_add(st, gamma_detail::gamma_stirling_one(z));
        err += 2U;
    }
    else
    {
        c = gamma_detail::gamma_fmul(c, gamma_detail::gamma_poly_one(fx_wide<1> {{z.w[1], z.w[2]}}, sig, e, p));
        err += gamma_detail::gamma_poly_error(n) + 2U;
    }
}

// beta(x, y) for x + y >= 20 for decimal64_t in one word as in tgamma, rounded once in out where it cannot be next to a
// rounding boundary: its error is below 48 units of 2^-62, 2 more per other Stirling tail and those of gamma_poly_one
template <typename T>
constexpr auto beta_try_large(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, T& out) noexcept -> bool
{
    const auto wx {gamma_detail::gamma_wide<2>(sx, ex)};
    const auto wy {gamma_detail::gamma_wide<2>(sy, ey)};
    auto st {fx_wide_negate(gamma_detail::gamma_stirling_one(fx_wide_add(wx, wy)))};
    gamma_float<1> c {fx_one<1>(), 0, 0};
    std::uint64_t err {48U};
    constexpr int p {std::numeric_limits<T>::digits10};
    beta_add_gamma(wx, sx, ex, p, st, c, err);
    beta_add_gamma(wy, sy, ey, p, st, c, err);
    const auto r {gamma_detail::gamma_exp_digits<T, 2, false, 1>(st, gamma_float<2> {fx_extend<2>(c.v), c.n2, c.n10})};
    if (r.kind != exp_detail::exp_kind::digits)
    {
        // t in two words is far past the bound where the result underflows or overflows, as in beta_words
        out = exp_detail::exp10_beyond<T, 2>(r.kind, false);
        return true;
    }
    return fx_try_round_mode(r.digits, r.exp10, false, (r.digits >> 57U) * err / 32U + 2U, out);
}

// beta(x, y) for decimal32_t and decimal64_t in one word, by beta_try_large for x + y >= 20, rounded once in out away
// from a rounding boundary: products, the reciprocal and gamma_float_digits truncate by 8 units of 2^-62, x + y by 2
template <typename T>
constexpr auto beta_try(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, T& out) noexcept -> bool
{
    constexpr int p {std::numeric_limits<T>::digits10};

    const auto wx {gamma_detail::gamma_wide<1>(sx, ex)};
    const auto wy {gamma_detail::gamma_wide<1>(sy, ey)};
    const auto w {fx_wide_add(wx, wy)};
    const auto nx {fx_wide_whole(wx)};
    const auto ny {fx_wide_whole(wy)};
    const auto n {fx_wide_whole(w)};
    if (n >= 20U)
    {
        return beta_try_large(sx, ex, sy, ey, out);
    }
    const auto gx {gamma_detail::gamma_poly_one(wx, sx, ex, p)};
    const auto gy {gamma_detail::gamma_poly_one(wy, sy, ey, p)};
    const auto gs {gamma_detail::gamma_poly_up<1, 16>(w, n == 0U ? gamma_detail::gamma_ftop(beta_small_sum<2>(sx, ex, sy, ey, p)) : gamma_float<1> {})};
    const auto r {gamma_detail::gamma_float_digits(gamma_detail::gamma_fmul(gamma_detail::gamma_fmul(gx, gy), gamma_detail::gamma_frecip(gs.c)))};
    const auto lo {gamma_detail::gamma_poly_low(nx) + gamma_detail::gamma_poly_low(ny) + gamma_detail::gamma_poly_high(n) + 11U};
    const auto hi {gamma_detail::gamma_poly_high(nx) + gamma_detail::gamma_poly_high(ny) + gamma_detail::gamma_poly_low(n) + 3U};
    return gamma_detail::gamma_try_round(r, false, lo, hi, out);
}

// x = a + eps for an integer a >= 1 and |eps| < 10^-25, with |eps| * 10^25 in fixed point, for decimal128_t
struct beta_near
{
    fx<3> eps;
    unsigned a;
    bool neg;
    bool ok;
};

constexpr auto beta_near_of(const boost::int128::uint128_t& sig, const int e) noexcept -> beta_near
{
    const int d {-e};
    if (d < 26 || d > 34)
    {
        return {{}, 0U, false, false};
    }
    const auto ten {pow10(static_cast<boost::int128::uint128_t>(d))};
    const auto a {(sig + ten / 2U) / ten};
    const auto whole {a * ten};
    const bool neg {sig < whole};
    const auto s {neg ? whole - sig : sig - whole};
    const bool ok {a != 0U && a < 30U && s < pow10(static_cast<boost::int128::uint128_t>(d - 25))};
    return {ok ? fx_from_decimal<3>(s, d - 25) : fx<3> {}, static_cast<unsigned>(a), neg, ok};
}

// m * 10^n for n <= 76
constexpr auto beta_scale10(const boost::int128::uint128_t& m, const int n) noexcept -> u256
{
    using u128 = boost::int128::uint128_t;
    return umul256(m * pow10(static_cast<u128>(n - 38 > 0 ? n - 38 : 0)), pow10(static_cast<u128>(n < 38 ? n : 38)));
}

// floor(m * g * 2^40)
constexpr auto beta_scale40(const boost::int128::uint128_t& m, const fx<3>& g) noexcept -> u256
{
    std::uint64_t r[5] {};
    const std::uint64_t mw[2] {m.low, m.high};
    for (int i {}; i < 2; ++i)
    {
        std::uint64_t carry {};
        for (int j {}; j < 3; ++j)
        {
            const auto t {static_cast<boost::int128::uint128_t>(mw[i]) * g.w[j] + r[i + j] + carry};
            r[i + j] = t.low;
            carry = t.high;
        }
        r[i + 3] = carry;
    }
    return u256 {0U, r[4] >> 22U, (r[4] << 42U) | (r[3] >> 22U), (r[3] << 42U) | (r[2] >> 22U)};
}

// beta(a + eps, b + db) = P / Q e^S with S = -(A eps + B db) + (A2 eps^2 + B2 db^2) / 2 - eps db psi'(a + b), for
// A = sum 1 / i, A2 = sum 1 / i^2 from i = a, B and B2 from b, to a + b - 1. The rest is far below one unit.
template <typename T>
constexpr auto beta_near_integers(const beta_near& x, const beta_near& y) noexcept -> T
{
    using u128 = boost::int128::uint128_t;

    const auto one {fx_one<3>()};
    u128 num {1U};
    u128 den {1U};
    for (unsigned i {2U}; i < x.a; ++i)
    {
        num *= i;
    }
    for (unsigned i {2U}; i < y.a; ++i)
    {
        num *= i;
    }
    for (unsigned i {2U}; i < x.a + y.a; ++i)
    {
        den *= i;
    }

    // The sums from a and from b, A and B in quarters
    fx<3> sa {};
    fx<3> sb {};
    fx<3> sa2 {};
    fx<3> sb2 {};
    fx<3> h2 {};
    for (unsigned i {1U}; i < x.a + y.a; ++i)
    {
        const auto r1 {fx_div_small(one, 4U * i)};
        const auto r2 {fx_div_small(one, static_cast<std::uint64_t>(i) * i)};
        if (i >= x.a)
        {
            sa = fx_add(sa, r1);
            sa2 = fx_add(sa2, r2);
        }
        if (i >= y.a)
        {
            sb = fx_add(sb, r1);
            sb2 = fx_add(sb2, r2);
        }
        h2 = fx_add(h2, r2);
    }
    // zeta(2) = 1 + 2 (zeta(2) - 1) / 2
    const auto psi1 {fx_sub(fx_add(one, fx_shl(fx_top<3>(fx_table::lgamma_zeta[0]), 1U)), h2)};

    // For eps = e 10^-25 and db = d 10^-25, the terms P1 10^-25 and P2 10^-50 of S give g = expm1(S) 10^25 / 4 =
    // P1 / 4 + 10^-25 (P2 / 4 + 2 (P1 / 4)^2)
    const auto& e {x.eps};
    const auto& d {y.eps};
    const auto p1 {fx_signed_add<3>({fx_mul(sa, e), !x.neg}, {fx_mul(sb, d), !y.neg})};
    const auto sq {fx_shr(fx_add(fx_mul(sa2, fx_mul(e, e)), fx_mul(sb2, fx_mul(d, d))), 3U)};
    const auto p2 {fx_signed_add<3>({sq, false}, {fx_shr(fx_mul(fx_mul(e, d), psi1), 2U), x.neg == y.neg})};
    const auto inner {fx_signed_add<3>(p2, {fx_shl(fx_mul(p1.m, p1.m), 1U), false})};
    const auto g {fx_signed_add<3>(p1, {fx_mul(inner.m, fx_from_decimal<3>(1U, 25)), inner.neg})};

    // q0 + r0 / Q = P 10^K / Q with 38 digits in q0
    int k {37 - (num_digits(num) - num_digits(den))};
    auto qr {impl::div_mod(beta_scale10(num, k), den)};
    if (static_cast<u128>(qr.quotient) < pow10(static_cast<u128>(37)))
    {
        ++k;
        qr = impl::div_mod(beta_scale10(num, k), den);
    }
    const auto q0 {static_cast<u128>(qr.quotient)};
    const auto r0 {static_cast<u128>(qr.remainder)};

    // floor(q0 + r0 / Q + (q0 + r0 / Q) E) for E = expm1(S) = 4 g 10^-25: q0 E = Z / D2 for Z = q0 g 2^40 and
    // D2 = 10^25 / 4 * 2^40, and r0 E D2 = r0 g 2^40
    const auto d2 {(pow10(static_cast<u128>(25)) / 4U) << 40U};
    const auto yq {impl::div_mod(beta_scale40(q0, g.m), d2)};
    const auto yi {static_cast<u128>(yq.quotient)};
    const auto lhs {umul256(static_cast<u128>(yq.remainder), den) + beta_scale40(r0, g.m)};
    const auto base {umul256(r0, d2)};
    u128 digits {};
    if (g.neg)
    {
        digits = q0 - yi - (base < lhs ? 1U : 0U);
    }
    else
    {
        const auto dq {umul256(d2, den)};
        const auto n {lhs + base};
        digits = q0 + yi + (n >= dq ? 1U : 0U) + (n >= dq + dq ? 1U : 0U);
    }
    return fx_round<T>(digits, -k, false);
}

// ln beta(x, y) = ln gamma(x) + ln gamma(y) - ln gamma(x + y) in five words for x and y below 10^15 and one of them
// from 10^-5 on, so that x + y in five words keeps its precision for ln gamma(x + y) = ln gamma(x + y + 1) - ln(x + y)
BOOST_DECIMAL_NO_INLINE constexpr auto beta_ln_wide(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey) noexcept -> fx_wide<5>
{
    const auto w {fx_wide_add(exp_detail::exp_wide_value(sx, ex), exp_detail::exp_wide_value(sy, ey))};
    const bool up {fx_wide_whole(w) == 0U};
    auto ln_w {gamma_detail::gamma_ln_wide(up ? fx_wide_add(w, fx_wide_int<5>(1U)) : w)};
    if (up)
    {
        const auto f {fx_low<5>(w.w)};
        const int s {fx_countl_zero(f) - 1};
        ln_w = fx_wide_add(ln_w, log_detail::log_wide_of(fx_shift(f, s), -s, 0, log_detail::log_base::e), true);
    }
    const auto sum {fx_wide_add(gamma_detail::lgamma_wide(sx, ex, false), gamma_detail::lgamma_wide(sy, ey, false))};
    return fx_wide_add(sum, ln_w, true);
}

// beta(x, y) = e^st * c with gamma(z) = e^st(z) / c(z) from gamma_recur, and gamma(w + 1) / w for w = x + y < 1
template <int N>
BOOST_DECIMAL_FORCE_INLINE constexpr auto beta_recur(const fx_wide<N>& w, const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, const int p) noexcept -> gamma_exp<N>
{
    const auto gx {gamma_detail::gamma_positive<N>(sx, ex, p)};
    const auto gy {gamma_detail::gamma_positive<N>(sy, ey, p)};
    gamma_parts<N> gs {};
    if (fx_wide_whole(w) >= 1U)
    {
        gs = gamma_detail::gamma_recur(w);
    }
    else
    {
        gs = gamma_detail::gamma_recur(fx_wide_add(w, fx_wide_int<N>(1U)));
        gs.c = gamma_detail::gamma_fmul(gs.c, beta_small_sum<N>(sx, ex, sy, ey, p));
    }
    return {fx_wide_add(fx_wide_add(gx.st, gy.st), gs.st, true), gamma_detail::gamma_fmul(gs.c, gamma_detail::gamma_frecip(gamma_detail::gamma_fmul(gx.c, gy.c)))};
}

// beta_recur out of line for decimal128_t, whose last step ln beta(x, y) in five words then has less below it
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto beta_recur_apart(const fx_wide<N>& w, const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, const int p) noexcept -> gamma_exp<N>
{
    return beta_recur(w, sx, ex, sy, ey, p);
}

// beta(x, y) = e^st * c in N words: from beta_poly for x + y < 20, else from beta_recur. One or two words compute it
// again in one more near a rounding boundary.
template <typename T, int N>
constexpr auto beta_words(const boost::int128::uint128_t& sx, const int ex, const boost::int128::uint128_t& sy, const int ey, const beta_integer& b) noexcept -> T
{
    constexpr int p {std::numeric_limits<T>::digits10};

    BOOST_DECIMAL_IF_CONSTEXPR (fx_is((p == 16 && N == 2) || (p == 7 && N == 1)))
    {
        // decimal32_t takes the try for x, y < 10 only, as its own path is faster than beta_try_large
        T r {};
        if ((p == 16 || (ex + p <= 1 && ey + p <= 1)) && beta_try(sx, ex, sy, ey, r))
        {
            return r;
        }
    }
    const auto w {fx_wide_add(gamma_detail::gamma_wide<N>(sx, ex), gamma_detail::gamma_wide<N>(sy, ey))};
    gamma_exp<N> g {};
    // In one word the fit of gamma_d32 holds at any y, inside the 48 bits that the check below allows
    if (fx_is(N < 3) && fx_wide_whole(w) < 20U)
    {
        g = beta_poly<N>(sx, ex, sy, ey, p);
    }
    else
    {
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 3))
        {
            // For x + y < 20, a first try in two words with the precise series of exp: the digits are below the exact
            // ones by 259 units to above by 195
            if (fx_wide_whole(w) < 20U)
            {
                const auto g2 {beta_poly<2>(sx, ex, sy, ey, p)};
                const auto r2 {gamma_detail::gamma_exp_digits<T, 2, true>(g2.st, g2.c)};
                if (r2.kind == exp_detail::exp_kind::digits && !fx_near_boundary_mode<T>(r2.digits + 32U, 227U))
                {
                    return fx_round<T>(r2.digits, r2.exp10, false);
                }
            }
        }
        g = fx_is(p > 16) ? beta_recur_apart(w, sx, ex, sy, ey, p) : beta_recur(w, sx, ex, sy, ey, p);
    }
    std::uint64_t rest {};
    const auto r {gamma_detail::gamma_exp_digits<T>(g.st, g.c, fx_is(N == 3 && p > 16) ? &rest : nullptr)};
    if (r.kind != exp_detail::exp_kind::digits)
    {
        return exp_detail::exp10_beyond<T, N>(r.kind, false);
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N < 3))
    {
        if (beta_near_boundary(r.digits, p, N == 1 ? 48 : 72))
        {
            return beta_words<T, (N < 3 ? N + 1 : 3)>(sx, ex, sy, ey, b);
        }
    }
    if (b.n != 0U)
    {
        // The value next to the digits, without its trailing zeros
        const int drop {num_digits(r.digits) - p};
        const auto unit {pow10(static_cast<boost::int128::uint128_t>(drop))};
        auto sig {(r.digits + unit / 2U) / unit};
        const auto t {remove_trailing_zeros(sig)};
        if (beta_is_exact(b, t.trimmed_number, r.exp10 + drop + static_cast<int>(t.number_of_removed_zeros)))
        {
            return T {sig, r.exp10 + drop};
        }
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 3))
    {
        // Next to a rounding boundary, three words cannot tell 1 / m + d from 1 / m for a tiny m: d by itself decides
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(p > 16))
        {
            T lead {};
            if (fx_near_boundary(r.digits, 3U) && beta_lead_of(sx, ex, sy, ey, lead))
            {
                return lead;
            }
        }
        boost::int128::uint128_t digits {r.digits};
        const auto status {b.n != 0U ? beta_exact_side(digits, r.exp10, p, b.n, b.a, -b.k) : beta_side::away};
        if (status == beta_side::tie)
        {
            return beta_round_boundary<T>(digits, r.exp10);
        }
        // For x and y below 10^-5, the gap to 1 / x + 1 / y is less than the digits can show
        const int mag {(ex > ey ? ex : ey) + p};
        if (mag <= -5)
        {
            beta_sum_side(digits, r.exp10, p, sx, ex, sy, ey);
        }
        else if (fx_is(p > 16) && status != beta_side::decided)
        {
            // For decimal128_t, the three words are below 2^32 units of the fraction below the digits off, and below
            // 2^(m + 8) for x, y < 10^k < 2^m. Next to a rounding boundary b, the digits are b where ln beta(x, y) >=
            // ln(b) in five words, else b - 1.
            const int m {(10 * mag + 2) / 3};
            int q {r.exp10};
            boost::int128::uint128_t bound {};
            if (exp_detail::exp_next_to_boundary(r.digits, rest, q, bound, m > 24 ? UINT64_C(1) << static_cast<unsigned>(m + 10) : exp_detail::exp_window))
            {
                return fx_round<T>(static_cast<decltype(r.digits)>(gamma_detail::gamma_boundary_digits(beta_ln_wide(sx, ex, sy, ey), bound, q)), q, false);
            }
        }
        return fx_round<T>(static_cast<decltype(r.digits)>(digits), r.exp10, false);
    }
    else
    {
        return fx_round<T>(r.digits, r.exp10, false);
    }
}

} // namespace beta_detail

template <typename T>
constexpr auto beta_impl(const T x, const T y) noexcept
    BOOST_DECIMAL_REQUIRES(detail::is_decimal_floating_point_v, T)
{
    constexpr int p {std::numeric_limits<T>::digits10};
    int ex {};
    int ey {};
    const auto sx {static_cast<boost::int128::uint128_t>(frexp10(x, &ex))};
    const auto sy {static_cast<boost::int128::uint128_t>(frexp10(y, &ey))};
    // x <= 0 or y <= 0, from the signs and the digits of a finite x and y
    const bool domain {signbit(x) || signbit(y) || (sx == 0U && !isinf(x)) || (sy == 0U && !isinf(y))};

    #ifndef BOOST_DECIMAL_FAST_MATH
    // beta is defined for x > 0 and y > 0, and other arguments are a domain error
    if (isnan(x) || isnan(y))
    {
        return detail::check_non_finite(x, y);
    }
    if (domain)
    {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (isinf(x) || isinf(y))
    {
        return T {0};
    }
    #else
    if (domain)
    {
        return T {0};
    }
    #endif

    // beta(x, 1) = 1 / x
    const auto one {pow10(static_cast<boost::int128::uint128_t>(p - 1))};
    const bool x_one {sx == one && ex == 1 - p};
    if (x_one || (sy == one && ey == 1 - p))
    {
        return T {1} / (x_one ? y : x);
    }

    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(p > 16))
    {
        // Next to integers a and b, beta(a, b) is rational and the first order terms are exact decimals
        const auto nx {beta_detail::beta_near_of(sx, ex)};
        const auto ny {beta_detail::beta_near_of(sy, ey)};
        if (nx.ok && ny.ok && nx.a + ny.a <= 30U && (fx_less(fx<3> {}, nx.eps) || fx_less(fx<3> {}, ny.eps)))
        {
            return beta_detail::beta_near_integers<T>(nx, ny);
        }
    }

    // A tiny m = min(x, y) next to M = max(x, y), with m < 10^mag_m and M < 10^mag_M
    const bool x_min {ex < ey || (ex == ey && sx < sy)};
    const auto s_m {x_min ? sx : sy};
    const int e_m {x_min ? ex : ey};
    const auto s_M {x_min ? sy : sx};
    const int e_M {x_min ? ey : ex};
    const int mag_m {e_m + p};
    const int mag_M {e_M + p};
    if (mag_m <= -20 && mag_m - mag_M <= -20)
    {
        // |d| is |digamma(M) + gamma| to a relative 10^-19: between |M - 1| and 11 |M - 1| for 0.1 <= M < 10, with
        // 10^gap_M <= |M - 1| < 10^(gap_M + 1), and above 0.9 for the other M
        const bool unit_M {mag_M == 0 || mag_M == 1};
        const auto one_M {pow10(static_cast<boost::int128::uint128_t>(mag_M == 0 ? p : p - 1))};
        const int gap_M {unit_M ? num_digits(mag_M == 0 ? one_M - s_M : s_M - one_M) - p - 1 + mag_M : 0};
        const int wide {mag_M <= 0 ? 2 - mag_M : num_digits(static_cast<unsigned>(3 + 3 * mag_M)) + 1};
        const int bound {unit_M && gap_M + 3 < wide ? gap_M + 3 : wide};
        T r {};
        if (beta_detail::beta_tiny<T>(s_m, e_m, mag_M <= 0, unit_M ? gap_M - 1 : -1, bound, r))
        {
            return r;
        }
    }

    constexpr int words {p <= 16 ? 2 : 3};
    if (ex + p <= 15 && ey + p <= 15)
    {
        // beta(n, z) can be exact for an integer n
        const bool ix {gamma_detail::gamma_is_integer(sx, ex)};
        const bool iy {gamma_detail::gamma_is_integer(sy, ey)};
        const bool use_x {ix && (!iy || x_min)};
        beta_detail::beta_integer b {0U, 0, 0U};
        const auto n {ix || iy ? gamma_detail::gamma_integer_of(use_x ? sx : sy, use_x ? ex : ey) : boost::int128::uint128_t {0U}};
        if ((ix || iy) && n <= 35U)
        {
            const auto tz {remove_trailing_zeros(use_x ? sy : sx)};
            const int ez {(use_x ? ey : ex) + static_cast<int>(tz.number_of_removed_zeros)};
            b.n = static_cast<unsigned>(n);
            b.a = ez >= 0 ? tz.trimmed_number * pow10(static_cast<boost::int128::uint128_t>(ez)) : tz.trimmed_number;
            b.k = ez >= 0 ? 0 : -ez;
        }
        // One word for decimal32_t below 1000, else two words, or three for decimal128_t
        if (fx_is(p <= 7) && ex + p <= 3 && ey + p <= 3)
        {
            return beta_detail::beta_words<T, (p <= 7 ? 1 : words)>(sx, ex, sy, ey, b);
        }
        return beta_detail::beta_words<T, words>(sx, ex, sy, ey, b);
    }

    // M >= 10^15, where m >= 10^4 gives beta(m, M) <= beta(10^4, 10^15) < e^-250000
    if (mag_m <= 4)
    {
        return beta_detail::beta_large<T, words>(s_m, e_m, s_M, e_M);
    }
    return T {1U, -2 * std::numeric_limits<T>::max_exponent10};
}

} // namespace detail

BOOST_DECIMAL_EXPORT template <typename T>
constexpr auto beta(const T y, const T x) noexcept
    BOOST_DECIMAL_REQUIRES(detail::is_decimal_floating_point_v, T)
{
    using evaluation_type = detail::evaluation_type_t<T>;

    return static_cast<T>(detail::beta_impl(static_cast<evaluation_type>(y), static_cast<evaluation_type>(x)));
}

} // namespace decimal
} // namespace boost

#endif //BOOST_DECIMAL_DETAIL_CMATH_BETA_HPP
