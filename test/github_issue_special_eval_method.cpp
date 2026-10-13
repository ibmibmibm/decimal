// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The special functions with BOOST_DECIMAL_DEC_EVAL_METHOD 1 and 2, which the Jamfile sets: a special value and a value
// next to a rounding boundary of decimal32_t for each family. The result has the type of the argument.

#include <boost/decimal.hpp>
#include <boost/core/lightweight_test.hpp>
#include <limits>
#include <type_traits>

using namespace boost::decimal;
using namespace boost::decimal::literals;

static_assert(std::is_same<decltype(erf(1_DF)), decimal32_t>::value, "erf");
static_assert(std::is_same<decltype(riemann_zeta(3_DF)), decimal32_t>::value, "riemann_zeta");
static_assert(std::is_same<decltype(ellint_1(1_DF, 1_DF)), decimal32_t>::value, "ellint_1");

namespace {

void test_special()
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    const auto inf {std::numeric_limits<decimal32_t>::infinity()};
    BOOST_TEST_EQ(erf(-inf), -1_DF);
    BOOST_TEST_EQ(erfc(inf), 0_DF);
    BOOST_TEST(isnan(tgamma(-1_DF)));
    BOOST_TEST_EQ(lgamma(-1_DF), inf);
    BOOST_TEST(isnan(beta(0_DF, 1_DF)));
    BOOST_TEST_EQ(comp_ellint_1(1_DF), inf);
    BOOST_TEST(isnan(ellint_2(2_DF, 1_DF)));
    BOOST_TEST(isnan(riemann_zeta(1_DF)));
    BOOST_TEST(isnan(legendre(2U, 2_DF)));
    BOOST_TEST(isnan(hermite(65536U, 1_DF)));
    #endif
}

void test_boundary()
{
    // The exact values of beta(4, 2) and assoc_laguerre(1, 2, 3)
    BOOST_TEST_EQ(beta(4_DF, 2_DF), 0.05_DF);
    BOOST_TEST_EQ(assoc_laguerre(1U, 2U, 3_DF), 0_DF);

    #ifndef BOOST_DECIMAL_NO_CONSTEVAL_DETECTION
    // fesetround has an effect only with the detection of constant evaluation
    fesetround(rounding_mode::fe_dec_upward);
    BOOST_TEST_EQ(erfc(-1e-20_DF), 1.000001_DF);
    BOOST_TEST_EQ(erfc(0.5183075_DF), 0.4635600_DF);
    BOOST_TEST_EQ(tgamma(0.3631528_DF), 2.450483_DF);
    BOOST_TEST_EQ(ellint_1(1e-17_DF, 1_DF), 1.000001_DF);
    BOOST_TEST_EQ(riemann_zeta(300_DF), 1.000001_DF);
    BOOST_TEST_EQ(laguerre(3U, 0.7_DF), -0.4221666_DF);

    fesetround(rounding_mode::fe_dec_downward);
    BOOST_TEST_EQ(erf(43.36809_DF), 0.9999999_DF);
    BOOST_TEST_EQ(lgamma(73.88057_DF), 242.7557_DF);
    BOOST_TEST_EQ(beta(2.5E-8_DF, 3.3_DF), 3.999999E+7_DF);
    BOOST_TEST_EQ(riemann_zeta(0.75_DF), -3.441286_DF);
    BOOST_TEST_EQ(laguerre(3U, 0.7_DF), -0.4221667_DF);
    fesetround(rounding_mode::fe_dec_to_nearest);
    #endif
}

} // namespace

int main()
{
    test_special();
    test_boundary();

    return boost::report_errors();
}
