//  (C) Copyright John Maddock 2006.
//  (C) Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_DECIMAL_DETAIL_CMATH_LEGENDRE_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_LEGENDRE_HPP

#include <boost/decimal/fwd.hpp>
#include <boost/decimal/detail/concepts.hpp>
#include <boost/decimal/detail/check_non_finite.hpp>
#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/cmath/impl/polynomial_impl.hpp>
#include <boost/decimal/detail/cmath/impl/raw_coefficient.hpp>
#include <boost/decimal/detail/promotion.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <type_traits>
#include <limits>
#endif

namespace boost {
namespace decimal {

namespace detail {

// P_l(x) for |x| <= 1, where c is poly_versus_one of x
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE T>
constexpr auto legendre_checked(const unsigned l, const T x, const int c) noexcept -> T
{
    // P_0 = 1, P_l(1) = 1 and P_l(-1) = (-1)^l, and P_1(x) = x
    if (l == 0U || (c == 0 && !signbit(x)))
    {
        return T {1};
    }
    if (c == 0)
    {
        return (l & 1U) != 0U ? T {-1} : T {1};
    }
    if (l == 1U)
    {
        return x;
    }
    return poly_detail::poly_fixed<poly_detail::poly_kind::legendre>(l, 0U, x);
}

// The Legendre polynomial P_l(x)
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE T>
constexpr auto legendre_impl(const unsigned l, const T x) noexcept
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    if (isnan(x))
    {
        return detail::check_non_finite(x);
    }
    #endif

    int e {};
    const auto sig {static_cast<boost::int128::uint128_t>(frexp10(x, &e))};
    const int c {poly_detail::poly_versus_one(sig, e, precision_v<T>)};
    // Raw bits can store a coefficient of p + 1 digits: x is then above 1 where it rounds to 1
    if (c > 0 || l > 128 || (c == 0 && raw_inexact(x)))
    {
        #ifndef BOOST_DECIMAL_FAST_MATH
        return std::numeric_limits<T>::quiet_NaN();
        #else
        return T{0};
        #endif
    }
    return legendre_checked(l, x, c);
}

} //namespace detail

BOOST_DECIMAL_EXPORT template <typename T>
constexpr auto legendre(const unsigned n, const T x) noexcept
    BOOST_DECIMAL_REQUIRES(detail::is_decimal_floating_point_v, T)
{
    using evaluation_type = detail::evaluation_type_t<T>;

    return static_cast<T>(detail::legendre_impl(n, static_cast<evaluation_type>(x)));
}

} //namespace decimal
} //namespace boost

#endif //BOOST_DECIMAL_DETAIL_CMATH_LEGENDRE_HPP
