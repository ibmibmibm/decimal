// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#include <boost/decimal.hpp>
#include <boost/core/lightweight_test.hpp>
#include "quiet_nan.hpp"
#include <limits>

using namespace boost::decimal;
using namespace boost::decimal::literals;

// The expected values are zeta(x) rounded once, from MPFR
void test_nearest()
{
    // Arguments made to put the result next to a rounding boundary, closer than the last stage told apart
    BOOST_TEST_EQ(riemann_zeta(-8161590497075773e-31_DD), -4999999999999992e-16_DD);
    BOOST_TEST_EQ(riemann_zeta(-9249802563352544e-31_DD), -4999999999999991e-16_DD);
    // x >= 0 by a polynomial in one word or by Euler-Maclaurin, also next to the pole at 1 where 1 / (x - 1) is an
    // exact division
    BOOST_TEST_EQ(riemann_zeta(2.5_DD), 1.341487257250917_DD);
    BOOST_TEST_EQ(riemann_zeta(0.25_DL), "-0.8132784052618916565214478200735256"_DL);
    BOOST_TEST_EQ(riemann_zeta(1.001_DF), 1000.577_DF);
    BOOST_TEST_EQ(riemann_zeta(0.999_DL), "-999.4228571557887900099207604196947"_DL);
    BOOST_TEST_EQ(riemann_zeta(1.25_DD), 4.595111825842943_DD);
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>(3), 1.202057_DF);
    BOOST_TEST_EQ(riemann_zeta(2.5_DDF), 1.341487257250917_DDF);
    BOOST_TEST_EQ(riemann_zeta(40_DL), "1.000000000000909494784026388928253"_DL);

    // One word keeps 19 digits of the sum next to the pole, and takes the full path where it has 18
    BOOST_TEST_EQ(riemann_zeta(0.901_DF), -9.531050_DF);
    BOOST_TEST_EQ(riemann_zeta(0.901_DD), -9.531050350927562_DD);

    // Next to a rounding boundary, where the first try in one word cannot round
    BOOST_TEST_EQ(riemann_zeta(0.8847344349874664_DD), -8.106859235038839_DD);
    BOOST_TEST_EQ(riemann_zeta(1.836612874317278_DD), 1.829883296033672_DD);
    BOOST_TEST_EQ(riemann_zeta(6.475079494978107_DD), 1.012226563231261_DD);
    BOOST_TEST_EQ(riemann_zeta(5.44106e-8_DF), -0.5000000_DF);

    // x < 0 by the functional equation, with sin(pi x / 2) from the distance to the next even integer
    BOOST_TEST_EQ(riemann_zeta(-0.25_DL), "-0.3204512642285772827904444930548725"_DL);
    BOOST_TEST_EQ(riemann_zeta(-0.75_DD), -0.1336427744365846_DD);
    BOOST_TEST_EQ(riemann_zeta(-5.5_DF), -0.002671458_DF);
    BOOST_TEST_EQ(riemann_zeta("-1.9999999999"_DL), "-3.044845706168144658976147765095535E-12"_DL);
    BOOST_TEST_EQ(riemann_zeta(-3_DD), 0.008333333333333333_DD);
    BOOST_TEST_EQ(riemann_zeta(-199.5_DL), "7.270321237219865278251936806011302E+213"_DL);
    BOOST_TEST_EQ(riemann_zeta(-70.5_DF), 1.213177E+44_DF);
    BOOST_TEST_EQ(riemann_zeta(-1.25_DL), "-0.04890886762685481250801734162719492"_DL);
    BOOST_TEST_EQ(riemann_zeta(-2.75_DD), 0.009147150069079764_DD);
    // Next to a rounding boundary, where the first try cannot round: in one word for decimal64_t and in two for
    // decimal128_t
    BOOST_TEST_EQ(riemann_zeta(-8.004_DD), -3.330458193007699E-5_DD);
    BOOST_TEST_EQ(riemann_zeta(-1.002_DL), "-0.08300299094523644254387770777679441"_DL);
    BOOST_TEST_EQ(riemann_zeta("-1.234567890123456789012345678901234E-6"_DL), "-0.4999988655095229084763728920966713"_DL);
    BOOST_TEST_EQ(riemann_zeta(-5.5_DFF), -0.002671458_DFF);

    // Exact zeros, values beyond the range, and subnormal arguments
    BOOST_TEST_EQ(riemann_zeta(-4_DF), 0_DF);
    BOOST_TEST_EQ(riemann_zeta(-30_DD), 0_DD);
    BOOST_TEST_EQ(riemann_zeta(-300_DL), 0_DL);
    BOOST_TEST_EQ(riemann_zeta(-1E+20_DD), 0_DD);
    BOOST_TEST_EQ(riemann_zeta(-12345670_DF), 0_DF);
    #ifndef BOOST_DECIMAL_FAST_MATH
    BOOST_TEST_EQ(riemann_zeta(-1234567_DF), std::numeric_limits<decimal32_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta(-1001_DD), -std::numeric_limits<decimal64_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta(-12345.5_DL), -std::numeric_limits<decimal128_t>::infinity());
    #endif
    BOOST_TEST_EQ(riemann_zeta(std::numeric_limits<decimal64_t>::denorm_min()), -0.5_DD);
    #ifndef BOOST_DECIMAL_FAST_MATH
    BOOST_TEST(isnan(riemann_zeta(-std::numeric_limits<decimal32_t>::infinity())));
    BOOST_TEST_EQ(riemann_zeta(std::numeric_limits<decimal32_t>::infinity()), 1_DF);
    #endif
    // A result next to a rounding boundary that is a constant plus a small term, where the values of the argument next to
    // each other give results that three words do not tell apart
    BOOST_TEST_EQ(riemann_zeta("1130946478124643058704056426097968e-54"_DL), "-5000000000000000000010392702977409e-34"_DL);
    BOOST_TEST_EQ(riemann_zeta("7921348658350439762749344162280232e-32"_DL), "1000000000000000000000001426804523e-33"_DL);
    // Arguments that put the result next to a rounding boundary, closer than three words tell apart: the logarithm of
    // the result in five words gives the side. The first one is a found argument.
    BOOST_TEST_EQ(riemann_zeta("1520000000012345702352417885592489e-32"_DL), "1000026623770476359342541599509209e-33"_DL);
    BOOST_TEST_EQ(riemann_zeta("1300000000012345678901237330216649e-33"_DL), "3931949211673232072589650231066357e-33"_DL);
    BOOST_TEST_EQ(riemann_zeta("-7300000000012345678901234892114073e-33"_DL), "3936040865688496663108067978711745e-36"_DL);
}

void test_directed()
{
    #ifndef BOOST_DECIMAL_NO_CONSTEVAL_DETECTION
    // fesetround has an effect only with the detection of constant evaluation
    fesetround(rounding_mode::fe_dec_upward);
    BOOST_TEST_EQ(riemann_zeta(1234e-16_DF), -5e-1_DF);
    // Arguments made to put the result next to a rounding boundary, closer than the last stage told apart
    BOOST_TEST_EQ(riemann_zeta(-6964557224171373e-30_DD), -4999999999999935e-16_DD);
    BOOST_TEST_EQ(riemann_zeta("1531229806854338316375002109440468e-56"_DL), "-5000000000000000000000140710607271e-34"_DL);
    BOOST_TEST_EQ(riemann_zeta("9756800575650124993124220955625547e-32"_DL), "1000000000000000000000000000004257e-33"_DL);
    BOOST_TEST_EQ(riemann_zeta(1E-40_DD), -0.5_DD);
    BOOST_TEST_EQ(riemann_zeta(300_DF), 1.000001_DF);
    BOOST_TEST_EQ(riemann_zeta(100_DD), 1.000000000000001_DD);
    BOOST_TEST_EQ(riemann_zeta(0.5_DL), "-1.460354508809586812889499152515298"_DL);
    // Arguments that put the result next to a representable value, closer than three words tell apart
    BOOST_TEST_EQ(riemann_zeta("1520000000012345700214129367437448e-32"_DL), "1000026623770476359342936699370899e-33"_DL);
    BOOST_TEST_EQ(riemann_zeta("3000000000012345678901240974279852e-34"_DL), "-9045592572564060404306388137945952e-34"_DL);
    BOOST_TEST_EQ(riemann_zeta("-3000000000012345678901234864923188e-34"_DL), "-2938130681290929015995180642545565e-34"_DL);

    fesetround(rounding_mode::fe_dec_downward);
    BOOST_TEST_EQ(riemann_zeta(1234e-16_DF), -5.000001e-1_DF);
    // Arguments made to put the result next to a rounding boundary, closer than the last stage told apart
    BOOST_TEST_EQ(riemann_zeta(-6964557224171373e-30_DD), -4999999999999936e-16_DD);
    BOOST_TEST_EQ(riemann_zeta(-1E-40_DD), -0.5_DD);
    BOOST_TEST_EQ(riemann_zeta(0.75_DF), -3.441286_DF);
    BOOST_TEST_EQ(riemann_zeta(20.5_DD), 1.000000674515618_DD);
    BOOST_TEST_EQ(riemann_zeta("1520000000012345700214129367437448e-32"_DL), "1000026623770476359342936699370898e-33"_DL);
    BOOST_TEST_EQ(riemann_zeta("3000000000012345678901240974279852e-34"_DL), "-9045592572564060404306388137945953e-34"_DL);
    BOOST_TEST_EQ(riemann_zeta("-3000000000012345678901234864923188e-34"_DL), "-2938130681290929015995180642545566e-34"_DL);

    fesetround(rounding_mode::fe_dec_toward_zero);
    BOOST_TEST_EQ(riemann_zeta(-1234e-16_DF), -4.999999e-1_DF);
    BOOST_TEST_EQ(riemann_zeta("1234567890123456789012345678901234e-46"_DL), "-5.000000000001134492006091789865769e-1"_DL);

    fesetround(rounding_mode::fe_dec_to_nearest_from_zero);
    BOOST_TEST_EQ(riemann_zeta(-1234e-16_DF), -5e-1_DF);
    BOOST_TEST_EQ(riemann_zeta("1234567890123456789012345678901234e-46"_DL), "-5.000000000001134492006091789865769e-1"_DL);

    fesetround(rounding_mode::fe_dec_to_nearest);
    #endif
}

// A signaling NaN operand gives a quiet NaN (IEEE 754 6.2)
template <typename T>
void test_snan()
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    for (const auto s : {snan<T>("7"), -snan<T>("7")})
    {
        BOOST_TEST(is_quiet_of(riemann_zeta(s), s));
    }
    #endif
}

// An odd integer below -10^p, which T cannot hold, is out of range with the sign of n mod 4
void test_integral()
{
    #ifndef BOOST_DECIMAL_FAST_MATH
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>(-10000001), -std::numeric_limits<decimal32_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>(-10000003), std::numeric_limits<decimal32_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta<decimal64_t>(-10000000000000001LL), -std::numeric_limits<decimal64_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta<decimal128_t>(-10000003), std::numeric_limits<decimal128_t>::infinity());
    BOOST_TEST_EQ(riemann_zeta<decimal_fast64_t>((std::numeric_limits<long long>::min)() + 1), std::numeric_limits<decimal_fast64_t>::infinity());
    #endif
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>(-10000002), 0_DF);
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>((std::numeric_limits<long long>::min)()), 0_DF);
    BOOST_TEST_EQ(riemann_zeta<decimal64_t>(-3), 0.008333333333333333_DD);
    BOOST_TEST_EQ(riemann_zeta<decimal64_t>(3U), riemann_zeta(3_DD));
    BOOST_TEST_EQ(riemann_zeta<decimal128_t>(detail::u256 {3U}), riemann_zeta(3_DL));
    BOOST_TEST_EQ(riemann_zeta<decimal128_t>(boost::int128::uint128_t {3U}), riemann_zeta(3_DL));
    BOOST_TEST_EQ(riemann_zeta<decimal32_t>(boost::int128::int128_t {-10000001}), -std::numeric_limits<decimal32_t>::infinity());
}

int main()
{
    test_integral();
    test_nearest();
    test_directed();
    test_snan<decimal32_t>();
    test_snan<decimal64_t>();
    test_snan<decimal128_t>();
    test_snan<decimal_fast32_t>();
    test_snan<decimal_fast64_t>();
    test_snan<decimal_fast128_t>();

    return boost::report_errors();
}
