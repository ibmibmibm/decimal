// Copyright 2024 Matt Borland
// Copyright 2024 Christopher Kormanyos
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_RIEMANN_ZETA_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_RIEMANN_ZETA_HPP

#include <boost/decimal/fwd.hpp> // NOLINT(llvm-include-order)
#include <boost/decimal/detail/cmath/impl/riemann_zeta_impl.hpp>
#include <boost/decimal/detail/check_non_finite.hpp>
#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/type_traits.hpp>
#include <boost/decimal/detail/cmath/frexp10.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <type_traits>
#include <cstdint>
#include <limits>
#endif

namespace boost {
namespace decimal {

namespace detail {

template <typename T>
constexpr auto riemann_zeta_impl(const T x) noexcept
    BOOST_DECIMAL_REQUIRES(detail::is_decimal_floating_point_v, T)
{
    constexpr int p {precision_v<T>};
    using sig_type = boost::int128::uint128_t;

    const auto fpc = fpclassify(x);

    const bool is_neg { signbit(x) };

    if (fpc == FP_ZERO)
    {
        // The value of riemann_zeta(0) is -1/2.

        return T { 5U, -1, true };
    }
    #ifndef BOOST_DECIMAL_FAST_MATH
    if (fpc != FP_NORMAL && fpc != FP_SUBNORMAL)
    {
        // zeta has no limit at -infinity, where it changes sign at each even integer
        return ((fpc == FP_INFINITE) ? (is_neg ? std::numeric_limits<T>::quiet_NaN() : T {1, 0}) : detail::check_non_finite(x));
    }
    #endif
    int e {};
    const auto sig {static_cast<sig_type>(frexp10(x, &e))};
    if (!is_neg && e == 1 - p && sig == pow10(static_cast<sig_type>(p - 1)))
    {
        // The argument is exactly one. The result is complex-infinity.
        #ifndef BOOST_DECIMAL_FAST_MATH
        return std::numeric_limits<T>::quiet_NaN();
        #else
        return T{0};
        #endif
    }

    // zeta(x) = -1/2 - x ln(2 pi) / 2 + O(x^2) for |x| < 10^-11 with 7 digits. With more digits, more terms of the
    // series for |x| < 10^-5, or 10^-14 with 34 digits.
    if (e + p <= (p <= 7 ? -11 : p <= 16 ? -5 : -14))
    {
        BOOST_DECIMAL_IF_CONSTEXPR (fx_is(p > 7))
        {
            return fx_round<T>(riemann_zeta_detail::zeta_next_to_zero(sig, e, is_neg), -37, true);
        }
        else
        {
            const auto c {fx_top<fx_words(p)>(fx_table::ln_sqrt_2pi)};
            const auto t {e + 37 >= 0 ? fx_scale(sig * pow10(static_cast<sig_type>(e + 37)), c)
                                      : (-e - 37 < 39 ? fx_scale(sig, c) / pow10(static_cast<sig_type>(-e - 37)) : sig_type {0U})};
            const auto half {pow10(static_cast<sig_type>(36)) * 5U};
            return fx_round<T>(is_neg ? half - t - 1U : half + t, -37, true);
        }
    }

    // zeta(x) = 1 + 2^-x + ... rounds as a value just above 1 where 2^-x is below half a unit in the last place
    constexpr unsigned top {p <= 7 ? 21U : p <= 16 ? 51U : 111U};
    constexpr int d {p <= 16 ? 2 : 3};
    if (!is_neg && (e + p > d || (e + p == d && sig > pow10(static_cast<sig_type>(p - d)) * top)))
    {
        return fx_round<T>(pow10(static_cast<sig_type>(37)), -37, false);
    }
    return is_neg ? riemann_zeta_detail::zeta_negative<T>(sig, e) : riemann_zeta_detail::zeta_positive<T>(sig, e);
}

// n mod 4 for n < 0, and 0 for an unsigned type
template <typename Integer, std::enable_if_t<is_signed_v<Integer>, bool> = true>
constexpr auto riemann_zeta_negative_rest(const Integer n) noexcept -> int
{
    return n < 0 ? static_cast<int>(n % 4) : 0;
}

template <typename Integer, std::enable_if_t<!is_signed_v<Integer>, bool> = true>
constexpr auto riemann_zeta_negative_rest(const Integer&) noexcept -> int
{
    return 0;
}

} //namespace detail

BOOST_DECIMAL_EXPORT template <typename T>
constexpr auto riemann_zeta(const T x) noexcept
    BOOST_DECIMAL_REQUIRES(detail::is_decimal_floating_point_v, T)
{
    using evaluation_type = detail::evaluation_type_t<T>;

    return static_cast<T>(detail::riemann_zeta_impl(static_cast<evaluation_type>(x)));
}

BOOST_DECIMAL_EXPORT template <typename T, typename IntegralType>
constexpr auto riemann_zeta(const IntegralType n) noexcept
    BOOST_DECIMAL_REQUIRES_TWO_RETURN(detail::is_decimal_floating_point_v, T, detail::is_integral_v, IntegralType, T)
{
    using evaluation_type = detail::evaluation_type_t<T>;

    // TODO(ckormanyos) Consider making an integral-argument specialization.
    // Some exact values are known. Some simplifications for small-n are possible.

    const auto x {static_cast<evaluation_type>(n)};
    const auto r {detail::riemann_zeta_negative_rest(n)};

    // x can be even for an odd n of more digits, where zeta(n) is out of range with the sign of n mod 4
    if ((r == -1 || r == -3) && x <= evaluation_type {-1, 4})
    {
        return static_cast<T>(evaluation_type {1U, 2 * std::numeric_limits<evaluation_type>::max_exponent10, r == -1});
    }
    return static_cast<T>(detail::riemann_zeta_impl(x));
}

} //namespace decimal
} //namespace boost

#endif // BOOST_DECIMAL_DETAIL_CMATH_RIEMANN_ZETA_HPP
