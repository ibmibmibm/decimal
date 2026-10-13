// Copyright 2024 Matt Borland
// Copyright 2002 - 2011, 2024 Christopher Kormanyos
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_IMPL_ELLINT_IMPL_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_IMPL_ELLINT_IMPL_HPP

#include <boost/decimal/fwd.hpp> // NOLINT(llvm-include-order)
#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/concepts.hpp>
#include <boost/decimal/detail/check_non_finite.hpp>
#include <boost/decimal/detail/int128.hpp>
#include <boost/decimal/detail/power_tables.hpp>
#include <boost/decimal/detail/cmath/impl/exp_impl.hpp>
#include <boost/decimal/detail/cmath/impl/fixed_point.hpp>
#include <boost/decimal/detail/cmath/impl/raw_coefficient.hpp>
#include <boost/decimal/detail/cmath/impl/trig_reduce.hpp>
#include <boost/decimal/detail/cmath/impl/cos_impl.hpp>
#include <boost/decimal/detail/cmath/log.hpp>
#include <boost/decimal/detail/cmath/atan.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <cstdint>
#include <limits>
#endif

namespace boost {
namespace decimal {
namespace detail {

namespace ellint_detail {

// The first kind gives F and K, and the second kind gives E
enum class ellint_kind : bool { first, second };

// fx_shift, which moves no words for a shift below one word: most shifts here are that small, and in three words the
// moves of fx_shift cost the most
template <int N>
constexpr auto ellint_shift(const fx<N>& a, const int s) noexcept -> fx<N>
{
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N >= 3))
    {
        if (s > -64 && s < 64)
        {
            return s == 0 ? a : s < 0 ? fx_shr(a, static_cast<unsigned>(-s)) : fx_shl(a, static_cast<unsigned>(s));
        }
    }
    return fx_shift(a, s);
}

// 1 / a = r * 2^s with r in (1/2, 1], for a > 0, with one more Newton step for Precise in two words: one word takes
// one division
template <int N, bool Precise = false>
constexpr auto ellint_recip(const fx<N>& a, int& s) noexcept -> fx<N>
{
    s = fx_countl_zero(a) - 1;
    const auto v {ellint_shift(a, s)};
    const auto r {fx_recip(v)};
    return Precise && N > 1 ? fx_mul(r, fx_sub(fx_int<N>(2U), fx_mul(v, r))) : r;
}

// sqrt(d) as fx_sqrt, with one more Newton step of 1 / sqrt for Precise in two words, where in one word its
// truncation is larger than the error of fx_sqrt
template <int N, bool Precise = false>
constexpr auto ellint_sqrt(const fx<N>& d) noexcept -> fx<N>
{
    if (fx_is(!Precise || N == 1))
    {
        return fx_sqrt(d);
    }
    const auto k {static_cast<unsigned>(countl_zero(d.w[N - 1]) / 2)};
    const auto m {k == 0U ? d : fx_shl(d, 2U * k)};
    return fx_shr(fx_mul(m, fx_rsqrt_step(m, fx_rsqrt(m))), k);
}

// k < 1 in fixed point, and where k > 0.99 the exact 1 - k = d * 10^-2j in fixed point with d in [0.01, 1), else 0
template <int N>
struct ellint_modulus
{
    fx<N> k;
    fx<N> d;
    int j;
};

// The class of k = sig * 10^e with p digits, or k = 0: up to 0.7, 0.9, 0.97 or 0.99, then below 1, then 1
constexpr auto ellint_band(const boost::int128::uint128_t& sig, const int e, const int p) noexcept -> unsigned
{
    const auto u {pow10(static_cast<boost::int128::uint128_t>(p - 2))};
    if (e + p != 0)
    {
        return e + p > 0 && sig != 0U ? 5U : 0U;
    }
    return sig <= u * 70U ? 0U : sig <= u * 90U ? 1U : sig <= u * 97U ? 2U : sig <= u * 99U ? 3U : 4U;
}

// For k in the band 5 of ellint_band: true for k > 1, false for k = 1
constexpr auto ellint_above_one(const boost::int128::uint128_t& sig, const int e, const int p) noexcept -> bool
{
    return e + p != 1 || sig != pow10(static_cast<boost::int128::uint128_t>(p - 1));
}

template <int N>
constexpr auto ellint_modulus_of(const boost::int128::uint128_t& sig, const int e, const unsigned band) noexcept -> ellint_modulus<N>
{
    ellint_modulus<N> m {fx_from_decimal<N>(sig, -e), {}, 0};
    if (band == 4U)
    {
        const auto u {pow10(static_cast<boost::int128::uint128_t>(-e)) - sig};
        m.j = (-e - num_digits(u)) / 2;
        m.d = fx_from_decimal<N>(u, -e - 2 * m.j);
    }
    return m;
}

// k' = sqrt((1 - k) (1 + k)) to a few units: for k' below 1/16 (d2 below 2^-8), from the exact 1 - k = d * 10^-2j
template <int N, bool Precise = false>
constexpr auto ellint_kp(const ellint_modulus<N>& m) noexcept -> fx<N>
{
    const auto one {fx_one<N>()};
    const auto d2 {fx_mul(fx_sub(one, m.k), fx_add(one, m.k))};
    if (d2.w[N - 1] >= (UINT64_C(1) << 54U))
    {
        return ellint_sqrt<N, Precise>(d2);
    }
    const auto p {pow10(static_cast<std::uint64_t>(m.j))};
    return fx_div_small(fx_sqrt(fx_mul(m.d, fx_add(one, m.k))), p);
}

// atan(a / b) for a, b >= 0 and max(a, b) in [1/2, 1)
template <int N>
constexpr auto ellint_atan(const fx<N>& a, const fx<N>& b) noexcept -> fx<N>
{
    return fx_less(b, a) ? fx_sub(fx_top<N>(fx_table::half_pi), atan_detail::atan_quotient(b, a)) : atan_detail::atan_quotient(a, b);
}

// The quadrant 0 to 3 of x + iy != 0, from x > 0 and y >= 0 counterclockwise
template <int N>
constexpr auto ellint_quadrant(const fx<N>& x, const bool x_neg, const fx<N>& y, const bool y_neg) noexcept -> unsigned
{
    const bool xz {fx_countl_zero(x) == 64 * N};
    const bool yz {fx_countl_zero(y) == 64 * N};
    const bool xp {!x_neg && !xz};
    const bool yp {!y_neg && !yz};
    if (xp && (yp || yz))
    {
        return 0U;
    }
    if (!xp && yp)
    {
        return 1U;
    }
    return (!xp && !xz && !yp) ? 2U : 3U;
}

// The AGM from a = 1 and b = k' with the phase of A&S 17.6.8 from psi, as z = x + iy turned by a x + i b y: F(psi) =
// phi_t / (2^t a), K = pi / (2a), E/K = 1 - sum 2^(n-1) c_n^2 and E(psi) = E/K F(psi) + sum c_n sin phi_n (A&S 17.4.38)
template <int N>
struct ellint_parts
{
    fx<N> u;                // phi_t / 2^t
    fx<N> r;                // 1 / a = r * 2^s
    fx<N> ratio;            // E/K
    fx_signed<N> zeta;      // sum c_n sin phi_n
    int s;
};

// The values of the AGM between its steps, with z as two magnitudes and two signs
template <int N>
struct ellint_agm
{
    fx<N> a;
    fx<N> b;
    fx<N> x;
    fx<N> y;
    fx<N> sum;
    fx<N> cl;               // the last c_n
    fx_signed<N> zeta;
    std::uint64_t q;
    int t;
    bool x_neg;
    bool y_neg;
};

// The steps of the AGM up to the last one, which ellint_agm_end takes. The two run one after the other from a caller with
// few words of its own, so that the stack holds the words of one of them only.
template <int N, bool Precise>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_steps(ellint_agm<N>& g, const bool phase, const bool second, const int stop) noexcept -> void
{
    for (;;)
    {
        if (phase)
        {
            // (a x^2 - b y^2) + i (a + b) x y, scaled so that the larger part is in [1/2, 1)
            const auto ax {fx_mul(g.a, fx_mul(g.x, g.x))};
            const auto by {fx_mul(g.b, fx_mul(g.y, g.y))};
            const bool below {fx_less(ax, by)};
            const auto nx {below ? fx_sub(by, ax) : fx_sub(ax, by)};
            const auto ny {fx_mul(fx_add(g.a, g.b), fx_mul(g.x, g.y))};
            const auto lx {fx_countl_zero(nx)};
            const auto ly {fx_countl_zero(ny)};
            const int l {(lx < ly ? lx : ly) - 2};
            g.x = ellint_shift(nx, l);
            g.y = ellint_shift(ny, l);
            g.y_neg = g.x_neg != g.y_neg;
            g.x_neg = below;
            // phi_(n+1) = 2 phi_n + d with |d| < pi/2: the quadrant count is 2q - 1, 2q, 2q + 1 or 2q + 2
            const auto d {(ellint_quadrant(g.x, g.x_neg, g.y, g.y_neg) - 2U * static_cast<unsigned>(g.q)) & 3U};
            g.q = 2U * g.q + d - (d == 3U ? 4U : 0U);
        }

        // The truncation can leave b above a by a unit near the end
        const bool over {fx_less(g.a, g.b)};
        const auto cn {fx_shr(over ? fx_sub(g.b, g.a) : fx_sub(g.a, g.b), 1U)};
        // For Precise, the shifts come before the products, which keeps the truncation at one unit
        if (second)
        {
            g.sum = fx_add(g.sum, Precise ? fx_mul(ellint_shift(cn, g.t), cn) : ellint_shift(fx_mul(cn, cn), g.t));
        }
        if (phase && second)
        {
            // c sin(phi) with sin(phi) = y / |z|
            const auto h {fx_add(fx_mul(g.x, g.x), fx_mul(g.y, g.y))};
            const int e {fx_countl_zero(h) / 2};
            const auto rs {fx_rsqrt(ellint_shift(h, 2 * e))};
            const auto term {Precise ? fx_mul(cn, fx_mul(g.y, ellint_shift(rs, e))) : ellint_shift(fx_mul(cn, fx_mul(g.y, rs)), e)};
            g.zeta = fx_signed_add(g.zeta, fx_signed<N> {term, g.y_neg});
        }
        const auto next {over ? fx_add(g.a, cn) : fx_sub(g.a, cn)};
        ++g.t;
        // c falls as its square: below a * 2^(1 - stop), the last step takes c' = c^2 / 4a without a square root
        if (fx_countl_zero(cn) - fx_countl_zero(next) >= stop)
        {
            g.a = next;
            g.cl = cn;
            return;
        }
        g.b = ellint_sqrt<N, Precise>(fx_mul(g.a, g.b));
        g.a = next;
    }
}

// The last step: b = a - 2c' gives M = a - c', 2^t c'^2 in the sum, and phi gains 2 phi - c' / a sin(2 phi) with
// z turned by a z - 2i c' y. The terms left out are below 2^(3 - 4 stop) of the result, and cr = c' 2^2g < a / 4.
template <int N, bool Precise>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_end(const ellint_agm<N>& in, const bool phase, const bool second, const int stop) noexcept -> ellint_parts<N>
{
    ellint_parts<N> out {};
    const int g {stop - 1};
    const auto r {ellint_recip<N, Precise>(in.a, out.s)};
    const auto cg {ellint_shift(in.cl, g)};
    const auto cr {ellint_shift(fx_mul(fx_mul(cg, cg), r), out.s - 2)};
    out.r = fx_add(r, ellint_shift(fx_mul(r, fx_mul(cr, r)), out.s - 2 * g));
    if (second)
    {
        out.ratio = fx_sub(fx_one<N>(), fx_add(in.sum, ellint_shift(fx_mul(cr, cr), in.t - 4 * g)));
    }
    if (phase)
    {
        const bool even {(in.q & 1U) == 0U};
        const auto alpha {ellint_atan(even ? in.y : in.x, even ? in.x : in.y)};
        const auto h {fx_add(fx_mul(in.x, in.x), fx_mul(in.y, in.y))};
        const int e {fx_countl_zero(h) - 1};
        const auto s2 {fx_div(ellint_shift(fx_shl(fx_mul(in.x, in.y), 1U), e), ellint_shift(h, e))};
        const bool s2_neg {in.x_neg != in.y_neg};
        const auto d {ellint_shift(fx_mul(fx_mul(cr, r), s2), out.s - in.t - 1 - 2 * g)};
        const auto u {fx_add(fx_mul_shr(fx_top<N>(fx_table::half_pi), in.q, static_cast<unsigned>(in.t)), ellint_shift(alpha, -in.t))};
        out.u = s2_neg ? fx_add(u, d) : fx_sub(u, d);
        if (second)
        {
            out.zeta = fx_signed_add(in.zeta, fx_signed<N> {ellint_shift(fx_mul(cr, s2), -2 * g), s2_neg});
        }
    }
    return out;
}

// The start of the AGM from cos(psi) and sin(psi)
template <int N, bool Precise>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_from(const boost::int128::uint128_t& sig, const int e, const unsigned band, const fx<N>& c, const fx<N>& sn) noexcept -> ellint_agm<N>
{
    const auto m {ellint_modulus_of<N>(sig, e, band)};
    return {fx_one<N>(), ellint_kp<N, Precise>(m), c, sn, fx_shr(fx_mul(m.k, m.k), 1U), {}, {}, 0U, 0, false, false};
}

// F(psi) / 32 for k = 1 and psi = r or pi/2 - r with s = sin(psi), sinc of r and cr = cos(r)
template <int N, int W>
constexpr auto ellint_f_k_one(const trig::trig_arg<W>& r, const fx<N>& s, const fx<N>& sinc, const fx<N>& cr) noexcept -> fx<N>
{
    using sig_type = boost::int128::uint128_t;
    const bool odd {(r.n & 1U) != 0U};

    // ln(1 + s) - ln(c), with c = |r| sinc and ln(sig + tail / 2^64) = ln(sig) + tail / (2^64 sig) for odd
    auto f {log_detail::log_wide_of(fx_add(fx_one<N>(), s), 0, 0, log_detail::log_base::e)};
    if (odd)
    {
        f = fx_wide_add(f, log_detail::log_wide_of<N>(r.sig, -r.k, log_detail::log_base::e), true);
        f = fx_wide_add(f, log_detail::log_wide_of(fx_shl(sinc, 1U), -1, 0, log_detail::log_base::e), true);
        const auto tail {static_cast<sig_type>(r.tail) << 62U};
        const auto t {N == 1 ? sig_type {0U} : tail / (N == 2 ? r.sig : sig_type {r.sig.high})};
        fx<N> d {};
        for (int i {}; i < (N < 2 ? N : 2); ++i)
        {
            d.w[i] = i == 0 ? t.low : t.high;
        }
        f = fx_wide_add(f, fx_widen(d), true);
    }
    else
    {
        f = fx_wide_add(f, log_detail::log_wide_of(fx_shl(cr, 1U), -1, 0, log_detail::log_base::e), true);
    }
    fx<N> value {};
    fx_shr_words(fx_make_span(value.w), fx_make_span<N>(f.w), f.w[N], 5U);
    return value;
}

// The bits below 1 of a phi where F and E take four terms of their series: the first left out, below phi^8 / 10, is
// below 2^-67, 2^-139 and 2^-179
constexpr auto ellint_series_bits(const int p) noexcept -> int
{
    return p <= 7 ? 8 : p <= 16 ? 17 : 22;
}

// sin(r) / r and cos(r) for z = r^2, with the polynomials of the next wider type in one or two words for top
template <int N>
constexpr auto ellint_sinc(const fx<N>& z, const bool top, const bool taylor) noexcept -> std::enable_if_t<(N < 3), fx<N>>
{
    return top ? trig::sinc_fx(z, trig::sin_poly_top(z)) : trig::sinc_fx_of(z, taylor);
}

template <int N>
constexpr auto ellint_sinc(const fx<N>& z, const bool, const bool taylor) noexcept -> std::enable_if_t<(N >= 3), fx<N>>
{
    return trig::sinc_fx_of(z, taylor);
}

template <int N>
constexpr auto ellint_cos(const fx<N>& z, const bool top, const bool taylor) noexcept -> std::enable_if_t<(N < 3), fx<N>>
{
    return top ? trig::cos_fx(z, trig::cos_poly_top(z)) : trig::cos_fx_of(z, taylor);
}

template <int N>
constexpr auto ellint_cos(const fx<N>& z, const bool, const bool taylor) noexcept -> std::enable_if_t<(N >= 3), fx<N>>
{
    return trig::cos_fx_of(z, taylor);
}

// k and phi > 0 as sig * 10^e with p digits, and the class of k from ellint_band. The words of the sigs are kept apart,
// as smaller members after 128-bit ones would pad the struct.
struct ellint_args
{
    std::uint64_t k_words[2];
    std::uint64_t p_words[2];
    int ke;
    int pe;
    unsigned band;

    constexpr auto ks() const noexcept -> boost::int128::uint128_t { return {k_words[1], k_words[0]}; }
    constexpr auto ps() const noexcept -> boost::int128::uint128_t { return {p_words[1], p_words[0]}; }
};

// |r| of phi = n pi/2 + r in N words, with n and the sign of r in out: a first try takes the reduction in N words where
// it can, which sets only these two fields
template <typename T, int N>
constexpr auto ellint_reduce(const T phi, trig::trig_arg<trig::trig_traits<T>::words>& out) noexcept -> fx<N>
{
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N < fx_words(precision_v<T>)))
    {
        trig::trig_arg<N> r {};
        if (trig::trig_prepare_try(phi, r, 0U))
        {
            out.n = r.n;
            out.neg = r.neg;
            return trig::fixed_r(r);
        }
    }
    out = trig::trig_prepare(phi);
    return trig::decimal_r_with_tail<N>(out, 38 - trig::sig_digits(trig::trig_traits<T>::words));
}

// (F - phi) / (phi k^2), or (phi - E) / (phi k^2) with second, from the series in k^2 with the given number of terms:
// a1 U1 + a2 k^2 U2 + ..., where a_n = (2n - 1)!! / (2n)!!, over 2n - 1 for E, and U_n is the mean of sin^(2n) on
// [0, phi]. U1 = (1 - w) / 2 and U_n = (2n - 1) / (2n) U_(n - 1) - s2^(n - 1) w / (2n), with w = sin(phi) cos(phi) / phi
// of the sign w_neg and s2 = sin(phi)^2. With is_small, phi is below 2^-6, s2 is over z = phi^2 and so is the result:
// V_n = U_n / z^n runs down from V_17 = 0, which is z^16 off in V_1 and has no difference of near values. Fewer
// words take in proportion fewer terms and a shorter run.
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_k2_series(const fx<N>& kk, const fx<N>& w, const bool w_neg, const fx<N>& s2, const bool second,
                                const std::uint64_t terms, const bool is_small, const fx<N>& z) noexcept -> fx<N>
{
    constexpr std::size_t depth {N == 1 ? 7U : N == 2 ? 12U : 17U};
    const std::uint64_t count {N == 3 ? terms : (terms * static_cast<std::uint64_t>(N) + 4U) / 3U};
    const auto m {fx_mul(kk, kk)};
    auto an {fx_shr(fx_one<N>(), 1U)};
    if (is_small)
    {
        fx<N> pw[depth] {w};
        for (std::size_t n {1U}; n < depth; ++n)
        {
            pw[n] = fx_mul(pw[n - 1U], s2);
        }
        // V_(n - 1) = (2n z V_n + s2^(n - 1) w) / (2n - 1) takes the place of the power s2^(n - 1) w that it needs last
        fx<N> v {};
        for (std::uint64_t n {depth}; n > 1U; --n)
        {
            v = fx_div_small(fx_add(fx_mul_small(fx_mul(z, v), 2U * n), pw[n - 1U]), 2U * n - 1U);
            pw[n - 1U] = v;
        }
        const auto mz {fx_mul(m, z)};
        auto mzp {fx_one<N>()};
        fx<N> sum {};
        for (std::uint64_t n {1U}; n <= count; ++n)
        {
            const auto t {fx_mul(fx_mul(mzp, pw[n]), an)};
            sum = fx_add(sum, second ? fx_div_small(t, 2U * n - 1U) : t);
            mzp = fx_mul(mzp, mz);
            an = fx_mul_small(fx_div_small(an, 2U * n + 2U), 2U * n + 1U);
        }
        return sum;
    }
    auto u {fx_shr(w_neg ? fx_add(fx_one<N>(), w) : fx_sub(fx_one<N>(), w), 1U)};
    const auto first {fx_shr(u, 1U)};
    auto term {w};
    auto mp {m};
    fx<N> rest {};
    for (std::uint64_t n {2U}; n <= count; ++n)
    {
        term = fx_mul(term, s2);
        const auto a {fx_mul_small(fx_div_small(u, 2U * n), 2U * n - 1U)};
        const auto b {fx_div_small(term, 2U * n)};
        // A U_n below the error of a and b leaves no more terms
        if (!w_neg && fx_less(a, b))
        {
            break;
        }
        u = w_neg ? fx_add(a, b) : fx_sub(a, b);
        an = fx_mul_small(fx_div_small(an, 2U * n), 2U * n - 1U);
        const auto t {fx_mul(fx_mul(mp, u), an)};
        rest = fx_add(rest, second ? fx_div_small(t, 2U * n - 1U) : t);
        mp = fx_mul(mp, m);
    }
    return fx_add(first, rest);
}

// The digits of E(1, phi) next to an odd multiple of pi/2, from d near them and with up units in 1: E is that multiple
// m plus or minus 1 - cos(r), which is r^2 (1/2 - z q) in its own precision, for the polynomial q of cos(r) and z = r^2
template <int N>
constexpr auto ellint_e_one_digits(const boost::int128::uint128_t& d, const boost::int128::uint128_t& up, const fx<N>& rf, const fx<N>& z, const int lead, const bool below) noexcept -> boost::int128::uint128_t
{
    const auto m {(d + up / 2U) / up * up};
    fx<N> half {};
    half.w[N - 1] = UINT64_C(1) << 61U;
    const int l {lead - 1};
    const auto w {ellint_shift(rf, l)};
    const auto rest {fx_scale(up, fx_mul(fx_mul(w, w), fx_sub(half, fx_mul(z, trig::cos_poly(z)))))};
    const auto q {2 * l < 128 ? rest >> static_cast<unsigned>(2 * l) : boost::int128::uint128_t {}};
    return below ? m - q - 1U : m + q;
}

// Whether v of 37 to 39 digits is within v * 2^-bits of a rounding boundary of p digits: the top 19 digits, 0 to 3
// units below, rule most out, and the exact digits decide the rest
constexpr auto ellint_near_boundary(const boost::int128::uint128_t& v, const int p, const unsigned bits) noexcept -> bool
{
    int d {};
    const auto q {trig::trig_top_digits(v, d)};
    const auto m {5U * pow10(static_cast<std::uint64_t>(18 - p))};
    const auto w {(bits < 64U ? q >> bits : 0U) + 4U};
    if (q % m >= w && q % m <= m - w)
    {
        return false;
    }
    const int drop {18 + d};
    const auto unit {pow10(static_cast<boost::int128::uint128_t>(drop))};
    const auto dm {impl::divmod_pow10_dispatch(v, drop, unit)};
    const auto r {(dm.quotient % m) * unit + dm.remainder};
    const auto wide {v >> bits};
    return r < wide || r > m * unit - wide;
}

// sqrt(v) in five words for 0 < v < 4, also for a v below 2^-62
constexpr auto ellint_sqrt_wide(const fx<5>& v) noexcept -> fx<5>
{
    const int s {(fx_countl_zero(v) - 2) / 2};
    return s <= 0 ? fx_sqrt(v) : ellint_shift(fx_sqrt(ellint_shift(v, 2 * s)), -s);
}

// k' = sqrt((1 - k) (1 + k)) in five words for k = sig * 10^e below 1, also in k. Where 10^-e fits in 128 bits, 1 - k
// = d * 10^e is exact, and k'^2 = t * 10^-j with t from the digits of d and an even j keeps the precision of a k
// next to 1. Else k is below 10^-4.
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_kp_wide(const boost::int128::uint128_t& sig, const int e, const fx<5>& k) noexcept -> fx<5>
{
    const auto one {fx_one<5>()};
    if (e < -38)
    {
        return ellint_sqrt_wide(fx_sub(one, fx_mul(k, k)));
    }
    const auto d {pow10(static_cast<boost::int128::uint128_t>(-e)) - sig};
    const int nd {num_digits(d)};
    int j {-e - nd};
    auto t {fx_mul(log_detail::log_from_decimal<5>(d, nd), fx_add(one, k))};
    if ((j & 1) != 0)
    {
        t = fx_div_small(t, 10U);
        --j;
    }
    const auto b {ellint_sqrt_wide(t)};
    return j > 0 ? fx_mul(b, log_detail::log_from_decimal<5>(1U, j / 2)) : b;
}

// ln K(k), or with second ln E(k), in five words for k = sig * 10^e below 1: the AGM of 1 and k' gives a, with K =
// pi / (2a) and E = K (1 - sum 2^(n-1) c_n^2) for c_0 = k
BOOST_DECIMAL_NO_INLINE constexpr auto comp_ellint_ln_wide(const boost::int128::uint128_t& sig, const int e, const bool second) noexcept -> fx_wide<5>
{
    const auto one {fx_one<5>()};
    const auto k {log_detail::log_from_decimal<5>(sig, -e)};
    auto a {one};
    auto b {ellint_kp_wide(sig, e, k)};
    auto sum {fx_shr(fx_mul(k, k), 1U)};
    // c_n is the square of c_(n-1) over 8a at the end, and a truncated b can pass a by a unit
    for (int n {1}; n < 40 && fx_less(b, a); ++n)
    {
        const auto c {fx_shr(fx_sub(a, b), 1U)};
        b = ellint_sqrt_wide(fx_mul(a, b));
        a = fx_sub(a, c);
        sum = fx_add(sum, ellint_shift(fx_mul(c, c), n - 1));
    }
    const auto r {fx_wide_add(log_detail::log_wide_of(fx_half_pi_wide(), 0, 0, log_detail::log_base::e), exp_detail::exp_wide_ln(a), true)};
    return second ? fx_wide_add(r, exp_detail::exp_wide_ln(fx_sub(one, sum))) : r;
}

// sin(|psi|), and cos(psi) in c, in five words for |psi| = ap <= pi/2
constexpr auto ellint_sin_cos_wide(const fx<5>& ap, fx<5>& c) noexcept -> fx<5>
{
    const auto half_pi {fx_half_pi_wide()};
    const bool flip {fx_less(fx_shr(half_pi, 1U), ap)};
    const auto r {flip ? fx_sub(half_pi, ap) : ap};
    const auto z {fx_mul(r, r)};
    const auto s {fx_mul(r, trig::trig_taylor_wide(z, false))};
    const auto cr {trig::trig_taylor_wide(z, true)};
    c = flip ? s : cr;
    return flip ? cr : s;
}

// ln(v) in five words for a v > 0 with an integer part
constexpr auto ellint_wide_ln(const fx_wide<5>& v) noexcept -> fx_wide<5>
{
    const auto whole {fx_wide_whole(v)};
    if (whole == 0U)
    {
        return exp_detail::exp_wide_ln(fx<5> {{v.w[0], v.w[1], v.w[2], v.w[3], v.w[4]}});
    }
    const auto s {static_cast<unsigned>(63 - countl_zero(whole))};
    const fx<5> low {{v.w[0], v.w[1], v.w[2], v.w[3], v.w[4]}};
    return log_detail::log_wide_of(s == 0U ? low : fx_wide_shr(v, s), static_cast<int>(s), 0, log_detail::log_base::e);
}

// The values of the AGM with the phase: c only for its steps, and zeta is the sum of c_n sin(phi_n)
struct ellint_agm_wide
{
    fx<5> a;
    fx<5> b;
    fx<5> c;
    fx<5> sum;
    fx_signed<5> zeta;
    fx_wide<5> phi;
    fx<5> inv_pi;
    int n;
};

// The start of the AGM with the phase and 1 / pi, with k in the place of b = k'
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_start(const ellint_args& x, ellint_agm_wide& g) noexcept -> void
{
    const auto k {log_detail::log_from_decimal<5>(x.ks(), -x.ke)};
    g.a = fx_one<5>();
    g.b = k;
    g.sum = fx_shr(fx_mul(k, k), 1U);
    g.inv_pi = fx_shr(fx_recip(fx_half_pi_wide()), 1U);
    g.phi = exp_detail::exp_wide_value(x.ps(), x.pe);
}

// sin(|psi|) in sn and cos(psi) in cs for psi = phi - pi q with |psi| <= pi/2, and c_n sin(phi_n) for the step before.
// Before a next step, phi gains pi q. The result is the sign of psi.
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_psi_wide(ellint_agm_wide& g, const bool last, fx<6>& sn, fx<6>& cs) noexcept -> bool
{
    const auto half_pi {fx_half_pi_wide()};
    const auto pi {fx_shl(half_pi, 1U)};
    // psi = phi - pi q, with |psi| <= pi/2 after one step of q where the product with 1 / pi is one off
    fx_wide<5> half {};
    half.w[4] = UINT64_C(1) << 61U;
    auto q {fx_wide_whole(fx_wide_add(fx_wide_mul(g.phi, g.inv_pi), half))};
    auto turn {log_detail::log_mul_small<5>(pi, q)};
    bool neg {};
    const auto wide_psi {fx_wide_abs(fx_wide_add(g.phi, turn, true), neg)};
    fx<5> ap {{wide_psi.w[0], wide_psi.w[1], wide_psi.w[2], wide_psi.w[3], wide_psi.w[4]}};
    if (fx_less(half_pi, ap))
    {
        q = neg ? q - 1U : q + 1U;
        turn = log_detail::log_mul_small<5>(pi, q);
        ap = fx_sub(pi, ap);
        neg = !neg;
    }
    fx<5> c {};
    const auto s {ellint_sin_cos_wide(ap, c)};
    g.zeta = fx_signed_add(g.zeta, fx_signed<5> {fx_mul(g.c, s), neg != ((q & 1U) != 0U)});
    if (!last)
    {
        g.phi = fx_wide_add(g.phi, turn);
        sn = {{0U, s.w[0], s.w[1], s.w[2], s.w[3], s.w[4]}};
        cs = {{0U, c.w[0], c.w[1], c.w[2], c.w[3], c.w[4]}};
    }
    return neg;
}

// b sin(psi) and a cos(psi) in the place of sin(psi) and cos(psi), the smaller one in lo: true where that is the sine
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_sides_wide(const ellint_agm_wide& g, fx<6>& lo, fx<6>& hi) noexcept -> bool
{
    const auto y {fx_mul(g.b, fx<5> {{lo.w[1], lo.w[2], lo.w[3], lo.w[4], lo.w[5]}})};
    const auto v {fx_mul(g.a, fx<5> {{hi.w[1], hi.w[2], hi.w[3], hi.w[4], hi.w[5]}})};
    const bool flat {fx_less(y, v)};
    const auto& l {flat ? y : v};
    const auto& h {flat ? v : y};
    lo = {{0U, l.w[0], l.w[1], l.w[2], l.w[3], l.w[4]}};
    hi = {{0U, h.w[0], h.w[1], h.w[2], h.w[3], h.w[4]}};
    return flat;
}

// The next phi, a, b, c and sum from the atan t6 of the quotient of the two sides
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_step(ellint_agm_wide& g, const fx<6>& t6, const bool flat, const bool neg) noexcept -> void
{
    const fx<5> t5 {{t6.w[1], t6.w[2], t6.w[3], t6.w[4], t6.w[5]}};
    g.phi = fx_wide_add(g.phi, fx_widen(flat ? t5 : fx_sub(fx_half_pi_wide(), t5)), neg);
    g.c = fx_shr(fx_sub(g.a, g.b), 1U);
    g.b = ellint_sqrt_wide(fx_mul(g.a, g.b));
    g.a = fx_sub(g.a, g.c);
    g.sum = fx_add(g.sum, ellint_shift(fx_mul(g.c, g.c), g.n));
}

// exp_wide_ln out of line, with few words above the logarithm
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_ln(const fx<5>& v) noexcept -> fx_wide<5>
{
    return exp_detail::exp_wide_ln(v);
}

// ln F from the values of the AGM after n steps
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_ln_f_wide(const ellint_agm_wide& g) noexcept -> fx_wide<5>
{
    const auto ln_phi {fx_wide_add(ellint_wide_ln(g.phi), log_detail::log_mul_small<5>(fx_table::ln2_wide, static_cast<std::uint64_t>(g.n)), true)};
    return fx_wide_add(ln_phi, exp_detail::exp_wide_ln(g.a), true);
}

// E / F = (1 - sum) + zeta a 2^n / phi, with phi = w 2^s for w in [1, 2) or below 1
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_ratio_wide(const ellint_agm_wide& g) noexcept -> fx<5>
{
    const auto& phi {g.phi};
    const auto whole {fx_wide_whole(phi)};
    const int s {whole == 0U ? 0 : 63 - countl_zero(whole)};
    const fx<5> w {s == 0 ? fx<5> {{phi.w[0], phi.w[1], phi.w[2], phi.w[3], phi.w[4]}} : fx_wide_shr(phi, static_cast<unsigned>(s))};
    const int sr {fx_countl_zero(w) - 1};
    const auto u {ellint_shift(fx_mul(fx_mul(g.zeta.m, g.a), fx_recip(ellint_shift(w, sr))), g.n - s + sr)};
    const auto rest {fx_sub(fx_one<5>(), g.sum)};
    return g.zeta.neg ? fx_sub(rest, u) : fx_add(rest, u);
}

// ln F(phi, k), or with second ln E(phi, k), in five words for 0 < k < 1 and 0 < phi below 10^9: the AGM of 1 and k'
// with the phase, phi' = phi + atan((b / a) tan(phi)) + pi q for q = round(phi / pi). After n steps F = phi / (2^n a),
// and E = F (1 - sum 2^(m-1) c_m^2) + sum c_m sin(phi_m). With psi = phi - pi q, the atan is that of b sin(psi) over
// a cos(psi) in six words, and sin(phi) is sin(psi) with the sign of q. Each part runs out of line and returns before
// the next one starts, so that the stack holds the words of one part only.
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_ln_wide(const ellint_args& x, const bool second) noexcept -> fx_wide<5>
{
    ellint_agm_wide g {};
    ellint_agm_start(x, g);
    g.b = ellint_kp_wide(x.ks(), x.ke, g.b);
    for (;; ++g.n)
    {
        // The last step leaves out what c = (a - b) / 2 changes in a, phi and zeta: with a - b below 2^-254, that is far
        // below the bits that the logarithm needs
        const auto gap {fx_sub(g.a, g.b)};
        const bool last {!fx_less(g.b, g.a) || (gap.w[4] | gap.w[3] | gap.w[2] | gap.w[1]) == 0U};
        fx<6> lo {};
        fx<6> hi {};
        const bool neg {ellint_psi_wide(g, last, lo, hi)};
        if (last)
        {
            break;
        }
        const bool flat {ellint_sides_wide(g, lo, hi)};
        ellint_agm_step(g, atan_detail::atan_wide_quotient(lo, hi), flat, neg);
    }
    const auto ln_f {ellint_ln_f_wide(g)};
    return second ? fx_wide_add(ln_f, ellint_ln(ellint_ratio_wide(g))) : ln_f;
}

// The digits of F, or with second of E, next to the rounding boundary b * 10^e for k below 1 and phi below 10^9: b
// where the logarithm of the result from the AGM in five words is at least that of b, else b - 1
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_boundary_digits(const ellint_args& x, const bool second, const boost::int128::uint128_t& b, const int e) noexcept -> boost::int128::uint128_t
{
    return exp_detail::exp_wide_reaches(ellint_ln_wide(x, second), false, log_detail::log_wide_of<5>(b, e, log_detail::log_base::e)) ? b : b - 1U;
}

// A rounding boundary b * 10^e that ellint_words leaves to its caller: the words of ellint_words then are not below
// those of ellint_boundary_digits
struct ellint_pending
{
    boost::int128::uint128_t b;
    int e;
};

// What ellint_words leaves to its caller: nothing, as out is set, the last words with taylor, or a comparison with the
// boundary in pend
enum class ellint_step { rounded, retry, boundary };

// phi = sig * 10^e = n pi/2 +- rf with 37 digits for F and 38 for E, and up = 10^-e for phi > pi/4, where e > -39. up and
// the values of the AGM are over 2^scale: F / 32, but in the first try F < 4
template <int N, int W>
struct ellint_phi
{
    boost::int128::uint128_t sig;
    boost::int128::uint128_t up;
    trig::trig_arg<W> r;
    fx<N> rf;
    fx<N> z;                // rf^2
    int e;
    int scale;
    int lead;               // the leading zeros of rf
    bool unreduced;         // phi = rf below 1
    bool is_near;           // F and E need no multiple of the complete integral
};

template <typename T, int N, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_phi_of(const ellint_args& x, const bool second, ellint_phi<N, W>& v) noexcept -> void
{
    using sig_type = boost::int128::uint128_t;
    constexpr int p {precision_v<T>};
    const int digits {second ? 38 : 37};
    v.scale = second || fx_is(N < fx_words(p)) ? 0 : 5;
    v.sig = x.ps() * pow10(static_cast<sig_type>(digits - p));
    v.e = x.pe + p - digits;
    v.up = (v.e < 0 ? pow10(static_cast<sig_type>(v.e > -39 ? -v.e : 0)) : sig_type {1U}) << v.scale;
    v.rf = ellint_reduce<T, N>(T {x.ps(), x.pe}, v.r);
    v.z = fx_mul(v.rf, v.rf);
    v.lead = fx_countl_zero(v.rf);
    v.unreduced = v.r.n == 0U && x.pe + p <= 0;
    v.is_near = v.unreduced || (v.r.n == 1U && v.r.neg && !decimal_at_least(x.ps(), x.pe, p, 20U, 1));
}

// sin(r) / r and cos(r) for |r| = rf, and sin(r)
template <int N>
struct ellint_circle
{
    fx<N> sinc;
    fx<N> cr;
    fx<N> sr;
};

template <int N, bool FirstTry, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_circle_of(const ellint_phi<N, W>& v, const bool taylor) noexcept -> ellint_circle<N>
{
    const auto sinc {ellint_sinc(v.z, FirstTry, taylor)};
    return {sinc, ellint_cos(v.z, FirstTry, taylor), fx_mul(v.rf, sinc)};
}

// g * 10^-lead = (F - phi) / phi or (phi - E) / phi for a small k min(phi, 1): k^2 = tk^2 * 10^-2ak times a series,
// which takes its own precision next to the digits of phi
template <typename T, int N, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_small_k(const ellint_args& x, const ellint_phi<N, W>& v, const ellint_circle<N>& c, const bool second, const bool is_small, const int order, int& lead) noexcept -> fx<N>
{
    constexpr int p {precision_v<T>};
    auto w {fx_mul(c.sinc, c.cr)};
    if (!v.unreduced)
    {
        // 1 / phi = (0.01 / u) * 10^(2 - pe - p) for phi = u * 10^(pe + p) >= pi/4, so 10^up10 is at most 100
        const int up10 {2 - x.pe - p};
        const auto ratio {atan_detail::decimal_ratio<N>(1U, 2, x.ps(), p)};
        const auto inv {up10 > 0 ? fx_mul_small(ratio, pow10(static_cast<std::uint64_t>(up10))) : fx_mul(ratio, fx_from_decimal<N>(1U, -up10))};
        w = fx_mul(fx_mul(c.sr, c.cr), inv);
    }
    const bool odd {(v.r.n & 1U) != 0U};
    const auto& s1 {is_small ? c.sinc : odd ? c.cr : c.sr};
    const bool tiny_k {x.ke + p <= -6};
    const auto q {ellint_k2_series(fx_from_decimal<N>(x.ks(), -x.ke), w, odd != v.r.neg, fx_mul(s1, s1), second, tiny_k ? 5U : is_small || order < -1 ? 14U : 28U, is_small, v.z)};
    int ak {};
    const auto tk {fx_lead_t<N>(x.ks(), -x.ke, ak)};
    int ap {};
    const auto tp {is_small ? fx_lead_t<N>(x.ps(), -x.pe, ap) : fx<N> {}};
    lead = 2 * ak + 2 * ap;
    return fx_mul(fx_mul(tk, tk), is_small ? fx_mul(fx_mul(tp, tp), q) : q);
}

// g as in ellint_small_k for a small phi = t * 10^-a, the exact lead term
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_small_phi(const ellint_args& x, const fx<N>& z, const bool second, int& lead) noexcept -> fx<N>
{
    // F / phi = 1 + k^2 phi^2 (1/6 + phi^2 S), S = 3k^2/40 - 1/30 + phi^2 (1/315 - k^2/28 + 5k^4/112). E / phi has
    // -k^2 and S = k^2/40 - 1/30 + phi^2 (1/315 - k^2/84 + k^4/112). phi = t * 10^-a is the exact lead term
    const auto one {fx_one<N>()};
    const auto k {fx_from_decimal<N>(x.ks(), -x.ke)};
    const auto k2 {x.band == 5U ? one : fx_mul(k, k)};
    const auto c30 {fx_div_small(one, 30U)};
    const auto d {fx_div_small(second ? k2 : fx_mul_small(k2, 3U), 40U)};
    const auto sixth {fx_div_small(one, 6U)};
    // The term in phi^6 decides where the terms before it add up to a rounding boundary: k4 is k^4 / 112
    const auto k4 {fx_div_small(fx_mul(k2, k2), 112U)};
    const auto up6 {fx_add(fx_div_small(one, 315U), second ? k4 : fx_mul_small(k4, 5U))};
    const auto down6 {fx_div_small(k2, second ? 84U : 28U)};
    const bool falls6 {fx_less(up6, down6)};
    const fx_signed<N> c6 {fx_mul(z, falls6 ? fx_sub(down6, up6) : fx_sub(up6, down6)), falls6};
    const bool falls4 {fx_less(d, c30)};
    const auto s {fx_signed_add(fx_signed<N> {falls4 ? fx_sub(c30, d) : fx_sub(d, c30), falls4}, c6)};
    const auto rest {s.neg ? fx_sub(sixth, fx_mul(z, s.m)) : fx_add(sixth, fx_mul(z, s.m))};
    int a {};
    const auto t {fx_lead_t<N>(x.ps(), -x.pe, a)};
    const auto g {fx_mul(fx_mul(k2, fx_mul(t, t)), rest)};
    lead = 2 * a;
    return g;
}

// F(psi) and 2K/pi over 2^scale, or E(psi) and 2E/pi
template <int N>
struct ellint_value
{
    fx<N> value;
    fx<N> g;
};

// The values from the parts of the AGM
template <int N>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_value_of(const ellint_parts<N>& w, const bool second, const int scale) noexcept -> ellint_value<N>
{
    const auto ur {fx_mul(w.u, w.r)};
    if (second)
    {
        return {fx_signed_add(fx_signed<N> {ellint_shift(fx_mul(w.ratio, ur), w.s), false}, w.zeta).m, ellint_shift(fx_mul(w.ratio, w.r), w.s)};
    }
    return {ellint_shift(ur, w.s - scale), ellint_shift(w.r, w.s - scale)};
}

// The AGM for the values, with one part on the stack at a time
template <int N, bool FirstTry, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_agm_value(const ellint_args& x, const ellint_phi<N, W>& v, const ellint_circle<N>& c, const bool second, const int stop) noexcept -> ellint_value<N>
{
    const bool odd {(v.r.n & 1U) != 0U};
    auto g {ellint_agm_from<N, FirstTry>(x.ks(), x.ke, x.band, odd ? c.sr : c.cr, odd ? c.cr : c.sr)};
    ellint_agm_steps<N, FirstTry>(g, true, second, stop);
    return ellint_value_of(ellint_agm_end<N, FirstTry>(g, true, second, stop), second, v.scale);
}

// The values for k = 1, where F(psi) = ln((1 + s) / c) and E(psi) = s
template <int N, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_one_value(const ellint_phi<N, W>& v, const ellint_circle<N>& c, const bool second) noexcept -> ellint_value<N>
{
    const auto& s {(v.r.n & 1U) != 0U ? c.cr : c.sr};
    return second ? ellint_value<N> {s, fx_recip(fx_top<N>(fx_table::half_pi))} : ellint_value<N> {ellint_f_k_one(v.r, s, c.sinc, c.cr), {}};
}

// The digits of F or E from the values, with the next 64 bits of the fraction in frac for the last step of decimal128_t
template <int N, int W>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_value_digits(const ellint_phi<N, W>& v, const ellint_value<N>& w, std::uint64_t& frac) noexcept -> boost::int128::uint128_t
{
    using sig_type = boost::int128::uint128_t;
    if (v.unreduced)
    {
        // value / phi, with phi in [1, 2) after the shift
        const int l {v.lead - 1};
        const auto ratio {fx_div(ellint_shift(w.value, l), ellint_shift(v.rf, l))};
        return fx_is(N == 3) ? fx_scale(v.sig << v.scale, ratio, frac) : fx_scale(v.sig << v.scale, ratio);
    }
    if (v.is_near)
    {
        return fx_is(N == 3) ? fx_scale(v.up, w.value, frac) : fx_scale(v.up, w.value);
    }
    const bool odd {(v.r.n & 1U) != 0U};
    const bool psi_neg {odd ? !v.r.neg : v.r.neg};
    const auto gp {fx_mul(w.g, odd ? fx_sub(fx_top<N>(fx_table::half_pi), v.rf) : v.rf)};
    const bool below {fx_less(w.value, gp)};

    // a + b with the fractions of both, where b scales by 10^-e
    std::uint64_t fa {};
    std::uint64_t fb {};
    const auto a {fx_scale(v.sig << v.scale, w.g, fa)};
    auto bd {fx_scale(v.up, below ? fx_sub(gp, w.value) : fx_sub(w.value, gp), fb)};
    if (v.e > 0)
    {
        const auto t {v.e < 39 ? ((bd << 64U) | sig_type {fb}) / pow10(static_cast<sig_type>(v.e)) : sig_type {0U}};
        bd = t >> 64U;
        fb = t.low;
    }
    if (below != psi_neg)
    {
        frac = fa - fb;
        return a - bd - (fa < fb ? 1U : 0U);
    }
    frac = fa + fb;
    return a + bd + (fa + fb < fa ? 1U : 0U);
}

// F or E for 0 < k <= 1 and phi > 0 in N words: phi = m pi + psi gives F(phi) = 2K/pi phi + (F(psi) - 2K/pi psi), where
// the first term keeps the precision of phi. In fewer words, a first try for k <= 0.99 and phi >= 1/2. The parts run
// out of line one after the other.
template <typename T, int N>
BOOST_DECIMAL_NO_INLINE constexpr auto ellint_words(const ellint_args& x, const ellint_kind kind, const bool neg, T& out, ellint_pending& pend, const bool taylor = false) noexcept -> ellint_step
{
    const bool second {kind == ellint_kind::second};
    constexpr int p {precision_v<T>};
    constexpr bool first_try {N < fx_words(p)};
    using sig_type = boost::int128::uint128_t;

    if (fx_is(first_try) && (x.band > 3U || !decimal_at_least(x.ps(), x.pe, p, 50U, 0)))
    {
        return ellint_step::retry;
    }

    // The last words first stop the AGM at 2^-8 in one word and at 2^-20 in two, which saves a step and leaves an error
    // below 2^-33 and 2^-81
    const bool early {N < 3 && !first_try && !taylor};
    const bool k_one {x.band == 5U};
    ellint_phi<N, trig::trig_traits<T>::words> v {};
    ellint_phi_of<T>(x, second, v);

    sig_type digits_of {};
    std::uint64_t frac {};
    const bool small_phi {fx_is(!first_try) && v.unreduced && v.lead - 2 >= ellint_series_bits(p)};
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(!first_try))
    {
        // Where k min(phi, 1) is below 10^-1, or 10^-3 with 16 digits, F - phi and phi - E are too small for the stages
        // below. The series runs in the second run, next to a rounding boundary, or where three words go to the series
        // in phi.
        constexpr int gate {p == 16 ? -3 : -1};
        const int order {x.ke + p + (v.unreduced ? x.pe + p : 0)};
        if ((taylor || (fx_is(N == 3) && small_phi)) && !k_one && x.ks() != 0U && order <= gate)
        {
            int lead {};
            const auto g {ellint_small_k<T>(x, v, ellint_circle_of<N, false>(v, true), second, v.unreduced && v.lead >= 8, order, lead)};
            digits_of = fx_is(N == 3) ? fx_lead_digits(v.sig, g, lead, second, frac) : fx_lead_digits(v.sig, g, lead, second);
            // Next to a rounding boundary, the AGM in five words decides for k and phi from 10^-6 on. Below, the term in
            // its own precision is more exact.
            sig_type b {};
            if (fx_is(N == 3) && x.ke + p >= -5 && x.pe + p >= -5 && x.pe + p <= 9 && fx_boundary_near(digits_of, frac, b))
            {
                pend = {b, v.e};
                return ellint_step::boundary;
            }
            out = fx_round<T>(digits_of, v.e, neg);
            return ellint_step::rounded;
        }
    }

    if (small_phi)
    {
        int lead {};
        const auto g {ellint_small_phi(x, v.z, second, lead)};
        digits_of = fx_is(N == 3) ? fx_lead_digits(v.sig, g, lead, second, frac) : fx_lead_digits(v.sig, g, lead, second);
    }
    else
    {
        if (k_one && !second && !v.is_near)
        {
            out = neg ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::infinity();
            return ellint_step::rounded;
        }
        const auto c {ellint_circle_of<N, first_try>(v, taylor)};
        digits_of = ellint_value_digits(v, fx_is(!first_try) && k_one ? ellint_one_value(v, c, second) : ellint_agm_value<N, first_try>(x, v, c, second, early ? (N == 1 ? 9 : 21) : 16 * N), frac);
        // In three words the polynomials of sin and cos are good to a unit of the 38 digits: near a boundary the series
        // decides
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 3))
        {
            if (k_one && second && (v.r.n & 1U) != 0U && v.z.w[N - 1] == 0U && v.e < 0)
            {
                digits_of = ellint_e_one_digits(digits_of, v.up, v.rf, v.z, v.lead, v.r.neg);
            }
            else if (!taylor && fx_near_boundary_mode<T>(digits_of))
            {
                return ellint_step::retry;
            }
        }
    }

    // F > phi and E < phi
    if (second ? digits_of >= v.sig : digits_of < v.sig)
    {
        if (first_try)
        {
            return ellint_step::retry;
        }
        digits_of = second ? v.sig - 1U : v.sig;
        frac = UINT64_C(1) << 63U;
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(first_try && N == 2))
    {
        // digits_of has an error below R digits_of 2^-126 + 2 units: R is 175, 210 or 265 for F and 290, 310 or 350
        // for E, with k up to 0.7, 0.9 or 0.99
        const std::uint64_t err {x.band == 0U ? (second ? 290U : 175U) : x.band == 1U ? (second ? 310U : 210U) : (second ? 350U : 265U)};
        if (fx_near_boundary_mode<T>(digits_of, ((digits_of >> 64U) * err >> 62U).low + 2U))
        {
            return ellint_step::retry;
        }
        out = fx_round<T>(digits_of, v.e, neg);
        return ellint_step::rounded;
    }
    else BOOST_DECIMAL_IF_CONSTEXPR (first_try)
    {
        // 19 digits q with an error below R q 2^-62 + 2 units, with R for F and E by k up to 0.7, 0.9, 0.97 or 0.99,
        // for phi below pi/2 and above
        constexpr std::uint8_t bound[2][4][2] {{{40U, 62U}, {50U, 66U}, {53U, 66U}, {66U, 77U}}, {{20U, 29U}, {29U, 46U}, {38U, 62U}, {63U, 77U}}};
        const std::uint64_t err {bound[v.is_near ? 0 : 1][x.band][second ? 1 : 0]};
        const int drop {num_digits(digits_of) - 19};
        const auto q {impl::divmod_pow10_dispatch(digits_of, drop, pow10(static_cast<sig_type>(drop))).quotient.low};
        return fx_try_round_mode(q, v.e + drop, neg, (static_cast<sig_type>(q) * err >> 62U).low + 2U, out) ? ellint_step::rounded : ellint_step::retry;
    }
    else
    {
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N < 3))
        {
            // The early stop in one word, and the polynomials of sin and cos in two with errors near 2^-74: next to
            // a boundary of p digits, in a window of 2^-32 and 2^-66 of the digits, the series and all AGM steps decide
            if (!taylor && ellint_near_boundary(digits_of, p, N == 1 ? 32U : 66U))
            {
                return ellint_step::retry;
            }
        }
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(N == 3))
        {
            // Three words are far below fx_wide_window off: next to a rounding boundary b, the digits are b where the
            // logarithm of the result from the AGM in five words is at least that of b, else b - 1, for k below 1
            // and phi below 10^9
            sig_type b {};
            if (x.band < 5U && x.pe + p <= 9 && fx_boundary_near(digits_of, frac, b))
            {
                pend = {b, v.e};
                return ellint_step::boundary;
            }
        }
        out = fx_round<T>(digits_of, v.e, neg);
        return ellint_step::rounded;
    }
}

// The digits of |k| and |phi| for ellint_fixed
template <typename T>
constexpr auto ellint_args_of(const T k, const T phi) noexcept -> ellint_args
{
    ellint_args x {};
    const auto ks {static_cast<boost::int128::uint128_t>(frexp10(k, &x.ke))};
    const auto ps {static_cast<boost::int128::uint128_t>(frexp10(phi, &x.pe))};
    x.k_words[0] = ks.low;
    x.k_words[1] = ks.high;
    x.p_words[0] = ps.low;
    x.p_words[1] = ps.high;
    x.band = ellint_band(ks, x.ke, precision_v<T>);
    return x;
}

// ellint_words, with a first try in one word fewer for decimal64_t and decimal128_t
template <typename T>
constexpr auto ellint_fixed(const ellint_args& x, const ellint_kind kind, const bool neg) noexcept -> T
{
    constexpr int words {fx_words(precision_v<T>)};
    T r {};
    ellint_pending pend {};
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words > 1))
    {
        if (ellint_words<T, (words > 1 ? words - 1 : 1)>(x, kind, neg, r, pend) == ellint_step::rounded)
        {
            return r;
        }
    }
    auto step {ellint_words<T, words>(x, kind, neg, r, pend)};
    if (step == ellint_step::retry)
    {
        step = ellint_words<T, words>(x, kind, neg, r, pend, true);
    }
    BOOST_DECIMAL_ASSERT(step != ellint_step::retry);
    if (step == ellint_step::boundary)
    {
        return fx_round<T>(ellint_boundary_digits(x, kind == ellint_kind::second, pend.b, pend.e), pend.e, neg);
    }
    return r;
}

template <bool b>
struct ellint_fit_table_imp
{
    // K / 2 and E / 2 in u = 8m - i on m = k^2 in [i / 8, (i + 1) / 8) for i < 6, and P_K / 2 and P_E / 2 in u = 4c on
    // c = 1 - m below 1/4: polynomials as two's complement words times 2^62, by interval from the constant term
    static constexpr std::uint64_t k[96] = {
        UINT64_C(0x3243F6A8885A308D),
        UINT64_C(0x01921FB54442D185),
        UINT64_C(0x001C463ABECCB2B3),
        UINT64_C(0x000274518B3AA939),
        UINT64_C(0x00003C21CDD31237),
        UINT64_C(0x000006169F66AC89),
        UINT64_C(0x000000A3B59FE57D),
        UINT64_C(0x00000011A511C3FC),
        UINT64_C(0x00000001F0334732),
        UINT64_C(0x00000000376D8A59),
        UINT64_C(0x000000000620D16B),
        UINT64_C(0x0000000000CD38A9),
        UINT64_C(0x000000000009233F),
        UINT64_C(0x000000000005AB90),
        UINT64_C(0x33F513DA0D2D70A4),
        UINT64_C(0x01D31C7B385AA857),
        UINT64_C(0x00255425F139F50F),
        UINT64_C(0x0003B170EB760C0D),
        UINT64_C(0x0000673D47882025),
        UINT64_C(0x00000BEEF230A3BD),
        UINT64_C(0x0000016E6EE3EED0),
        UINT64_C(0x0000002D1C7BAB46),
        UINT64_C(0x00000005A8EAF87E),
        UINT64_C(0x00000000B953365C),
        UINT64_C(0x0000000016F6DFD4),
        UINT64_C(0x0000000003C14302),
        UINT64_C(0x000000000013798F),
        UINT64_C(0x000000000024AE9D),
        UINT64_C(0x35F1AABA647EF1EA),
        UINT64_C(0x022ABBC0F3FB8ED9),
        UINT64_C(0x003365271DB762EE),
        UINT64_C(0x0005EA0E39E920F9),
        UINT64_C(0x0000C08B07B044D8),
        UINT64_C(0x000019EF629A5412),
        UINT64_C(0x000003A05849D9C1),
        UINT64_C(0x0000008542852410),
        UINT64_C(0x000000137C1D2DE3),
        UINT64_C(0x00000002ECE1EEE4),
        UINT64_C(0x00000000670BE4E9),
        UINT64_C(0x00000000178F8200),
        UINT64_C(0xFFFFFFFFFF4D4532),
        UINT64_C(0x000000000144E215),
        UINT64_C(0x385694679D61465C),
        UINT64_C(0x02A6E23512E49BF8),
        UINT64_C(0x004AEDE3B9A6E711),
        UINT64_C(0x000A4FCC5F9D4DD7),
        UINT64_C(0x0001920ED8F8D57F),
        UINT64_C(0x000040E7D4081A9C),
        UINT64_C(0x00000AE181286E11),
        UINT64_C(0x000001DF7B7DBBD5),
        UINT64_C(0x000000542833FEA1),
        UINT64_C(0x0000000F04686815),
        UINT64_C(0x00000002AB79EA2D),
        UINT64_C(0x0000000089B3536A),
        UINT64_C(0x000000000C532AA5),
        UINT64_C(0x000000000B33C962),
        UINT64_C(0xFFFFFFFFFDF9A7C0),
        UINT64_C(0x0000000000C12511),
        UINT64_C(0x3B54946AEB3C9661),
        UINT64_C(0x03638BD3AFBBD129),
        UINT64_C(0x0076A928D5D67919),
        UINT64_C(0x00145546F61E6A34),
        UINT64_C(0x0003DCD6FEF5B160),
        UINT64_C(0x0000C743B76FE387),
        UINT64_C(0x000029B77837ED51),
        UINT64_C(0x000008F84A2A8CAC),
        UINT64_C(0x000001F79090D290),
        UINT64_C(0x000000702C967F7B),
        UINT64_C(0x0000001923A7D7A4),
        UINT64_C(0x00000005FD410575),
        UINT64_C(0x00000000FA93E91B),
        UINT64_C(0x00000000A9E3DFCA),
        UINT64_C(0xFFFFFFFFCBA13A6F),
        UINT64_C(0x0000000029CE35AF),
        UINT64_C(0xFFFFFFFFF43D450E),
        UINT64_C(0x0000000002753971),
        UINT64_C(0x3F47F8014E5F4062),
        UINT64_C(0x04A283BE66731D2F),
        UINT64_C(0x00D619C870043311),
        UINT64_C(0x0030B1AC9F01ED8C),
        UINT64_C(0x000C4DAF5533A0B7),
        UINT64_C(0x00034CFB3EB2789D),
        UINT64_C(0x0000EB9F639D72CE),
        UINT64_C(0x00004380461C4288),
        UINT64_C(0x000013B9950E6A43),
        UINT64_C(0x000005DC1886ECDC),
        UINT64_C(0x000001BCEB5CB1D3),
        UINT64_C(0x00000095999B3747),
        UINT64_C(0x0000001025625B84),
        UINT64_C(0x00000033966DC978),
        UINT64_C(0xFFFFFFD70548D022),
        UINT64_C(0x00000028A5E7FE13),
        UINT64_C(0xFFFFFFE7092157AC),
        UINT64_C(0x0000000B7FCD7FE3),
        UINT64_C(0xFFFFFFFCCF6CC928),
        UINT64_C(0x0000000076F5C963)
    };
    static constexpr std::uint64_t e[92] = {
        UINT64_C(0x3243F6A8885A308D),
        UINT64_C(0xFE6DE04ABBBD2E78),
        UINT64_C(0xFFF69341C0666FD5),
        UINT64_C(0xFFFF8256175A9D57),
        UINT64_C(0xFFFFF768E29936DB),
        UINT64_C(0xFFFFFF52D1D5454B),
        UINT64_C(0xFFFFFFF11E12F989),
        UINT64_C(0xFFFFFFFEA470A428),
        UINT64_C(0xFFFFFFFFDF102E60),
        UINT64_C(0xFFFFFFFFFC98B8E9),
        UINT64_C(0xFFFFFFFFFFC3BB81),
        UINT64_C(0xFFFFFFFFFFEF4056),
        UINT64_C(0x30A7E3366E266927),
        UINT64_C(0xFE5967AE307C7C41),
        UINT64_C(0xFFF4DEF5A5CA36DA),
        UINT64_C(0xFFFF57D42F913BB1),
        UINT64_C(0xFFFFF2ED44D679F4),
        UINT64_C(0xFFFFFED3C8A905AF),
        UINT64_C(0xFFFFFFE29552B94D),
        UINT64_C(0xFFFFFFFCF076F028),
        UINT64_C(0xFFFFFFFFAADA7366),
        UINT64_C(0xFFFFFFFFF66FC178),
        UINT64_C(0xFFFFFFFFFEE602AF),
        UINT64_C(0xFFFFFFFFFFDE90B4),
        UINT64_C(0xFFFFFFFFFFFC3DC2),
        UINT64_C(0xFFFFFFFFFFFF601B),
        UINT64_C(0x0000000000000025),
        UINT64_C(0xFFFFFFFFFFFFFA8F),
        UINT64_C(0x2EF5734EA751E1DD),
        UINT64_C(0xFE40F22510B4BBFD),
        UINT64_C(0xFFF28A433F69F6B7),
        UINT64_C(0xFFFF15014300E2F1),
        UINT64_C(0xFFFFEACEB7713FE4),
        UINT64_C(0xFFFFFDCA4C35267D),
        UINT64_C(0xFFFFFFBF7F548BB2),
        UINT64_C(0xFFFFFFF82F560E5D),
        UINT64_C(0xFFFFFFFF02D6EC3F),
        UINT64_C(0xFFFFFFFFDEA9F901),
        UINT64_C(0xFFFFFFFFFBC434A9),
        UINT64_C(0xFFFFFFFFFF3743AE),
        UINT64_C(0x0000000000004108),
        UINT64_C(0xFFFFFFFFFFF6FE48),
        UINT64_C(0x2D27ED07C93614D9),
        UINT64_C(0xFE22E41AB1F8CD12),
        UINT64_C(0xFFEF2F795A42E2C6),
        UINT64_C(0xFFFEA3C2ADC0D400),
        UINT64_C(0xFFFFDA8EED27BA41),
        UINT64_C(0xFFFFFB559F43879D),
        UINT64_C(0xFFFFFF5D0B5AF941),
        UINT64_C(0xFFFFFFE85AE4E416),
        UINT64_C(0xFFFFFFFC6B7C3C39),
        UINT64_C(0xFFFFFFFF6D7CCFED),
        UINT64_C(0xFFFFFFFFEBBA4F01),
        UINT64_C(0xFFFFFFFFF9E7CD0F),
        UINT64_C(0x00000000007A95ED),
        UINT64_C(0xFFFFFFFFFF9A19CF),
        UINT64_C(0x2B387984348D8FD6),
        UINT64_C(0xFDFC7CA3292A1F2E),
        UINT64_C(0xFFE9FF789271A121),
        UINT64_C(0xFFFDCE59E4C8D717),
        UINT64_C(0xFFFFB517BC900353),
        UINT64_C(0xFFFFF4634569D564),
        UINT64_C(0xFFFFFE06A498002C),
        UINT64_C(0xFFFFFFA48F59E50D),
        UINT64_C(0xFFFFFFEEB33EF7DA),
        UINT64_C(0xFFFFFFFC988C51A3),
        UINT64_C(0xFFFFFFFF5895EA56),
        UINT64_C(0xFFFFFFFFD30BF5B3),
        UINT64_C(0x0000000000ECD6F6),
        UINT64_C(0xFFFFFFFFF915F7DD),
        UINT64_C(0x0000000001C92287),
        UINT64_C(0xFFFFFFFFFF7C6585),
        UINT64_C(0x291C6B0A7D936593),
        UINT64_C(0xFDC871E7518536EB),
        UINT64_C(0xFFE10D515066C899),
        UINT64_C(0xFFFBF546854AEA05),
        UINT64_C(0xFFFF49B2DE90364B),
        UINT64_C(0xFFFFDA874AA7CA3F),
        UINT64_C(0xFFFFF789A6F9E058),
        UINT64_C(0xFFFFFDF6B84B6E5C),
        UINT64_C(0xFFFFFF7CB54FC6DE),
        UINT64_C(0xFFFFFFDDC25A9DD9),
        UINT64_C(0xFFFFFFF6E01CD0E0),
        UINT64_C(0xFFFFFFFD62AD41BD),
        UINT64_C(0xFFFFFFFF82617A13),
        UINT64_C(0xFFFFFFFF7CBFC944),
        UINT64_C(0x000000004F5C8FC6),
        UINT64_C(0xFFFFFFFFA95C1894),
        UINT64_C(0x0000000033FD0093),
        UINT64_C(0xFFFFFFFFE7A704F4),
        UINT64_C(0x0000000006BEA3A1),
        UINT64_C(0xFFFFFFFFFEFECC5C)
    };
    static constexpr std::uint64_t pk[16] = {
        UINT64_C(0x2C5C85FDF473DE6B),
        UINT64_C(0x00C5C85FDF473DE7),
        UINT64_C(0x000FD02D7B660486),
        UINT64_C(0x0001E979AC88D8A9),
        UINT64_C(0x000047D04A05C5F0),
        UINT64_C(0x00000BC937F7919E),
        UINT64_C(0x00000214C330A5F2),
        UINT64_C(0x000000630B866336),
        UINT64_C(0x000000131F42637D),
        UINT64_C(0x00000003D2DF1902),
        UINT64_C(0x00000000BDF85580),
        UINT64_C(0x000000003412B5DA),
        UINT64_C(0xFFFFFFFFFE9F46CE),
        UINT64_C(0x000000000837BF62),
        UINT64_C(0xFFFFFFFFFDDC4A64),
        UINT64_C(0x00000000009CCF01)
    };
    static constexpr std::uint64_t pe[16] = {
        UINT64_C(0x2000000000000000),
        UINT64_C(0x038B90BFBE8E7BCE),
        UINT64_C(0x001D1591F9DD5B6A),
        UINT64_C(0x0002CB5ECF0A9CBC),
        UINT64_C(0x00005E929DBD7D7E),
        UINT64_C(0x00000EA07712D831),
        UINT64_C(0x0000027C520783FA),
        UINT64_C(0x000000732BF0807A),
        UINT64_C(0x00000015CD14AC52),
        UINT64_C(0x000000044ADB3497),
        UINT64_C(0x00000000D33099E4),
        UINT64_C(0x0000000038C6B5B1),
        UINT64_C(0xFFFFFFFFFECF1200),
        UINT64_C(0x0000000008BF56E5),
        UINT64_C(0xFFFFFFFFFDBD52F6),
        UINT64_C(0x0000000000A68663)
    };
    // 2 / pi
    static constexpr std::uint64_t two_over_pi {UINT64_C(0x28BE60DB9391054A)};
};

template <bool b>
constexpr std::uint64_t ellint_fit_table_imp<b>::k[96];

template <bool b>
constexpr std::uint64_t ellint_fit_table_imp<b>::e[92];

template <bool b>
constexpr std::uint64_t ellint_fit_table_imp<b>::pk[16];

template <bool b>
constexpr std::uint64_t ellint_fit_table_imp<b>::pe[16];

template <bool b>
constexpr std::uint64_t ellint_fit_table_imp<b>::two_over_pi;

using ellint_fit_table = ellint_fit_table_imp<true>;

// K(k) or E(k) for k = sig * 10^-q < 1 in one word, as digits * 10^exp10 below err units of 2^-62 off: polynomials in
// m = k^2 below 3/4, else K = P_K(c) + K(c) ln(1 / c) / pi and E = P_E(c) + (K(c) - E(c)) ln(1 / c) / pi, c = 1 - m
constexpr auto ellint_fit(const boost::int128::uint128_t& sig, const int q, const ellint_kind kind, std::uint64_t& err, int& exp10) noexcept
    -> boost::int128::uint128_t
{
    using sig_type = boost::int128::uint128_t;
    using table = ellint_fit_table;
    constexpr int kf[7] {0, 14, 28, 42, 58, 76, 96};
    constexpr int ef[7] {0, 12, 28, 42, 56, 72, 92};

    const bool second {kind == ellint_kind::second};
    const auto s2 {sig * sig};
    const auto m {fx_from_decimal<1>(s2, 2 * q)};
    if (m.w[0] < (UINT64_C(3) << 60U))
    {
        // The value / 2 has an error below 4 units, and m one unit: K or E is below 8 + 2 units off, plus a margin
        const auto i {static_cast<int>(m.w[0] >> 59U)};
        const std::uint64_t u {m.w[0] << 5U};
        fx<1> v {};
        v.w[0] = second ? fx_poly_signed(table::e, ef[i], ef[i + 1], u) : fx_poly_signed(table::k, kf[i], kf[i + 1], u);
        err = 16U;
        exp10 = -18;
        return fx_scale(pow10(static_cast<sig_type>(18)) * 2U, v);
    }

    // Here k > 0.86 has p digits, so 10^(2q) fits
    const auto cs {pow10(static_cast<sig_type>(2 * q)) - s2};
    const auto c {fx_from_decimal<1>(cs, 2 * q)};
    const auto ic {static_cast<int>(c.w[0] >> 59U)};
    const std::uint64_t uc {c.w[0] << 5U};
    const std::uint64_t kc {fx_poly_signed(table::k, kf[ic], kf[ic + 1], uc)};
    fx<1> qv {};
    qv.w[0] = second ? kc - fx_poly_signed(table::e, ef[ic], ef[ic + 1], uc) : kc;
    fx<1> two_pi {};
    two_pi.w[0] = table::two_over_pi;
    fx<1> pv {};
    pv.w[0] = fx_poly_signed(second ? table::pe : table::pk, 0, 16, c.w[0] << 4U) << 1U;
    // ln(1 / c) = 2q ln(10) - ln(cs) below 74
    const auto l {fx_wide_add(fx_wide<1> {}, log_detail::log_wide_of<1>(cs, -2 * q, log_detail::log_base::e), true)};
    const auto w {fx_wide_add(fx_widen(pv), fx_wide_mul(l, fx_mul(qv, two_pi)))};
    // P is 8 units off and Q 6, which ln(1 / c) multiplies, and ln(1 / c) is 4 units off
    const std::uint64_t whole {(w.w[1] << 2U) | (w.w[0] >> 62U)};
    const std::uint64_t lw {(l.w[1] << 2U) | (l.w[0] >> 62U)};
    const int s {whole >= 10U ? 17 : 18};
    fx<1> frac {};
    frac.w[0] = w.w[0] & ((UINT64_C(1) << 62U) - 1U);
    const auto p10 {pow10(static_cast<sig_type>(s))};
    err = 16U + 6U * (lw + 1U);
    exp10 = -s;
    return p10 * whole + fx_scale(p10, frac);
}

// K(k) or E(k) for 0 <= k < 1 in N words as digits * 10^e, truncated, where the value / 2^scale is below 2
template <int N, bool Precise = false>
constexpr auto comp_ellint_digits(const boost::int128::uint128_t& sig, const int q, const unsigned band, const ellint_kind kind, const int scale, const int e, std::uint64_t* const rest = nullptr) noexcept -> boost::int128::uint128_t
{
    const bool second {kind == ellint_kind::second};
    auto g {ellint_agm_from<N, Precise>(sig, q, band, fx_one<N>(), fx<N> {})};
    ellint_agm_steps<N, Precise>(g, false, second, 16 * N);
    const auto v {ellint_agm_end<N, Precise>(g, false, second, 16 * N)};
    const auto f {fx_mul(fx_top<N>(fx_table::half_pi), second ? fx_mul(v.ratio, v.r) : v.r)};
    std::uint64_t frac {};
    const auto digits {fx_scale(pow10(static_cast<boost::int128::uint128_t>(-e)) << scale, ellint_shift(f, v.s - scale), frac)};
    if (rest != nullptr)
    {
        *rest = frac;
    }
    return digits;
}

// K(k) or E(k) for 0 <= k < 1, rounded once in the current mode
template <typename T>
constexpr auto comp_ellint_fixed(const boost::int128::uint128_t& sig, const int e, const unsigned band, const ellint_kind kind) noexcept -> T
{
    const bool second {kind == ellint_kind::second};
    constexpr int words {fx_words(precision_v<T>)};

    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words <= 2))
    {
        // A first try in one word from the polynomials of K and E
        std::uint64_t err {};
        int exp10 {};
        const auto digits {ellint_fit(sig, -e, kind, err, exp10)};
        T r {};
        if (fx_try_round_word(digits, exp10, false, err, r))
        {
            return r;
        }
    }
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words == 3))
    {
        // For 0 < k < 10^-6, the term of k^2 takes its own precision, as it can be below the last bit of three words: K
        // is pi/2 (1 + k^2 (1/4 + 9/64 k^2 + ...)) and E has -(1/4 + 3/64 k^2 + ...), with k^2 = t^2 * 10^-2a
        if (sig != 0U && e + precision_v<T> <= -6)
        {
            const auto kk {fx_from_decimal<3>(sig, -e)};
            const auto m {fx_mul(kk, kk)};
            constexpr std::uint16_t num[2][4] {{9U, 25U, 1225U, 3969U}, {3U, 5U, 175U, 441U}};
            constexpr std::uint32_t den[4] {64U, 256U, 16384U, 65536U};
            fx<3> c[5] {fx_shr(fx_one<3>(), 2U)};
            for (std::size_t i {}; i < 4U; ++i)
            {
                c[i + 1U] = fx_mul_small(fx_div_small(fx_one<3>(), den[i]), num[second ? 1 : 0][i]);
            }
            int a {};
            const auto t {fx_lead_t<3>(sig, -e, a)};
            const auto g {fx_mul(fx_mul(fx_table::half_pi, fx_mul(t, t)), fx_horner(m, c))};
            return fx_round<T>(atan_detail::pi_digits(false, g, 2 * a, !second), -37, false);
        }
        // For k <= 0.99, where K < 4 and k' needs no u, a first try in two words: its error is below 15, 22 or 50 units
        // of the 38 digits for K and 13, 17 or 23 for E, with k up to 0.7, 0.9 or 0.99
        if (band <= 3U)
        {
            const auto d2 {comp_ellint_digits<2, true>(sig, e, band, kind, second ? 0 : 2, -37)};
            if (!fx_near_boundary(d2, band == 0U ? (second ? 13U : 15U) : band == 1U ? (second ? 17U : 22U) : (second ? 23U : 50U)))
            {
                return fx_round<T>(d2, -37, false);
            }
        }
    }
    // K stays below 48 and E below 2: K / 32 keeps K in fx, and K takes one digit more before the point
    const int ed {second ? -37 : -36};
    std::uint64_t rest {};
    const auto digits {comp_ellint_digits<words>(sig, e, band, kind, second ? 0 : 5, ed, &rest)};
    BOOST_DECIMAL_IF_CONSTEXPR (fx_is(words == 3))
    {
        // Three words are far below fx_wide_window off: next to a rounding boundary b, the digits are b where the
        // logarithm of the result from the AGM in five words is at least that of b, else b - 1
        boost::int128::uint128_t b {};
        if (fx_boundary_near(digits, rest, b))
        {
            const auto ln_b {log_detail::log_wide_of<5>(b, ed, log_detail::log_base::e)};
            return fx_round<T>(exp_detail::exp_wide_reaches(comp_ellint_ln_wide(sig, e, second), false, ln_b) ? b : b - 1U, ed, false);
        }
    }
    return fx_round<T>(digits, ed, false);
}

// ellint_1 or ellint_2 of any k and phi: the checks of the arguments are the same for the two kinds
template <typename T>
constexpr auto ellint_checked(const T k, const T phi, const ellint_kind kind) noexcept -> T
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    if (isnan(k) || isnan(phi))
    {
        return detail::check_non_finite(k, phi);
    }
    #endif

    const auto x {ellint_args_of(k, phi)};
    // Raw bits can store a coefficient of p + 1 digits: k is then above 1 where it rounds to 1
    if (x.band == 5U && (ellint_above_one(x.ks(), x.ke, precision_v<T>) || raw_inexact(k)))
    {
        #ifndef BOOST_DECIMAL_FAST_MATH
        return std::numeric_limits<T>::quiet_NaN();
        #else
        return T {0};
        #endif
    }
    #ifndef BOOST_DECIMAL_FAST_MATH
    // The integral grows without bound in phi
    if (isinf(phi))
    {
        return phi;
    }
    #endif

    if (x.ks() == 0U || x.ps() == 0U)
    {
        return phi;
    }
    return ellint_fixed<T>(x, kind, signbit(phi));
}

// comp_ellint_1 or comp_ellint_2 of any k
template <typename T>
constexpr auto comp_ellint_checked(const T k, const ellint_kind kind) noexcept -> T
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    if (isnan(k))
    {
        return detail::check_non_finite(k);
    }
    #endif

    int e {};
    const auto sig {static_cast<boost::int128::uint128_t>(frexp10(k, &e))};
    const auto band {ellint_band(sig, e, precision_v<T>)};
    if (band == 5U && (ellint_above_one(sig, e, precision_v<T>) || raw_inexact(k)))
    {
        #ifndef BOOST_DECIMAL_FAST_MATH
        return std::numeric_limits<T>::quiet_NaN();
        #else
        return T {0};
        #endif
    }
    // K has a pole at k = 1, and E(1) = 1
    if (band == 5U)
    {
        return kind == ellint_kind::first ? std::numeric_limits<T>::infinity() : T {1};
    }
    return comp_ellint_fixed<T>(sig, e, band, kind);
}

} //namespace ellint_detail

} //namespace detail
} //namespace decimal
} //namespace boost

#endif //BOOST_DECIMAL_DETAIL_CMATH_IMPL_ELLINT_IMPL_HPP
