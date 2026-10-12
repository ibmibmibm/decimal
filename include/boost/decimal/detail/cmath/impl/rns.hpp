// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_CMATH_IMPL_RNS_HPP
#define BOOST_DECIMAL_DETAIL_CMATH_IMPL_RNS_HPP

#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/int128.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <cstdint>
#endif

namespace boost {
namespace decimal {
namespace detail {

// The offsets c of the first 944 primes 2^63 - c below 2^63, in order: 262 of them in c, and the next ones in next
template <bool>
struct rns_table_imp
{
    static constexpr std::uint16_t c[262] =
    {
        25, 165, 259, 301, 375, 387, 391, 409, 457, 471, 517, 529, 549, 627, 649, 669,
        711, 735, 751, 849, 871, 891, 915, 1011, 1069, 1095, 1129, 1179, 1221, 1237, 1249, 1297,
        1299, 1309, 1357, 1395, 1467, 1489, 1501, 1531, 1551, 1561, 1575, 1609, 1629, 1635, 1755, 1809,
        1831, 1855, 1909, 1941, 2025, 2169, 2247, 2251, 2289, 2301, 2319, 2331, 2365, 2379, 2401, 2455,
        2515, 2635, 2739, 2761, 2847, 2851, 2859, 2905, 2961, 3007, 3075, 3127, 3261, 3339, 3379, 3441,
        3519, 3567, 3639, 3667, 3747, 3757, 3769, 3819, 3831, 3835, 3855, 3939, 3967, 3975, 4011, 4059,
        4071, 4081, 4105, 4119, 4135, 4195, 4237, 4239, 4245, 4249, 4267, 4321, 4351, 4357, 4569, 4581,
        4659, 4699, 4737, 4785, 4791, 4869, 4897, 4995, 5059, 5085, 5217, 5239, 5457, 5487, 5499, 5521,
        5605, 5655, 5679, 5781, 5869, 5887, 5985, 6009, 6045, 6087, 6349, 6387, 6439, 6451, 6477, 6505,
        6519, 6559, 6565, 6577, 6645, 6667, 6705, 6709, 6745, 6747, 6799, 6835, 6841, 6967, 6985, 7035,
        7065, 7129, 7269, 7299, 7311, 7341, 7357, 7381, 7461, 7471, 7539, 7651, 7707, 7725, 7837, 7927,
        7969, 7989, 8095, 8175, 8199, 8299, 8325, 8425, 8437, 8515, 8571, 8647, 8677, 8721, 8725, 8787,
        8839, 8845, 8865, 8949, 9021, 9037, 9057, 9267, 9421, 9429, 9487, 9547, 9565, 9609, 9639, 9679,
        9747, 9775, 9777, 9795, 9799, 9867, 9981, 9999, 10015, 10035, 10041, 10101, 10237, 10251, 10285, 10287,
        10321, 10435, 10465, 10485, 10489, 10509, 10635, 10665, 10717, 10789, 10807, 10861, 10885, 10917, 10965, 11055,
        11115, 11121, 11169, 11185, 11191, 11211, 11251, 11259, 11295, 11307, 11337, 11391, 11407, 11491, 11521, 11557,
        11575, 11725, 11751, 11785, 11797, 11869
    };
    static constexpr std::uint16_t next[682] =
    {
        11895, 11961, 11995, 12001, 12091, 12157, 12187, 12225, 12309, 12355, 12415, 12435, 12525, 12655, 12681, 12751,
        12781, 12795, 13009, 13029, 13051, 13095, 13135, 13165, 13257, 13279, 13327, 13341, 13345, 13347, 13401, 13629,
        13687, 13689, 13699, 13737, 13785, 13797, 13885, 13939, 13951, 13981, 13999, 14031, 14067, 14107, 14157, 14247,
        14257, 14389, 14419, 14431, 14569, 14571, 14577, 14611, 14679, 14751, 14755, 14761, 14775, 14779, 14839, 14859,
        14871, 15019, 15129, 15165, 15171, 15285, 15315, 15337, 15447, 15489, 15559, 15607, 15691, 15739, 15795, 15799,
        15861, 15885, 15901, 15999, 16029, 16047, 16065, 16069, 16099, 16275, 16279, 16317, 16359, 16371, 16419, 16429,
        16509, 16599, 16639, 16659, 16699, 16707, 16749, 16789, 16831, 16875, 16887, 16917, 16939, 16951, 17007, 17055,
        17119, 17121, 17185, 17227, 17241, 17407, 17409, 17419, 17427, 17481, 17491, 17559, 17565, 17595, 17671, 17787,
        17811, 17829, 17889, 17899, 18031, 18051, 18085, 18115, 18189, 18217, 18241, 18249, 18255, 18385, 18387, 18421,
        18441, 18457, 18487, 18615, 18627, 18655, 18681, 18699, 18739, 18751, 18759, 18787, 18927, 18931, 18997, 19045,
        19059, 19077, 19201, 19255, 19267, 19275, 19309, 19311, 19315, 19395, 19399, 19441, 19465, 19549, 19557, 19575,
        19581, 19597, 19639, 19725, 19735, 19749, 19767, 19849, 19869, 19939, 20031, 20071, 20079, 20095, 20115, 20235,
        20299, 20331, 20377, 20407, 20461, 20527, 20551, 20577, 20619, 20635, 20667, 20719, 20881, 20929, 20965, 20967,
        21019, 21111, 21129, 21247, 21261, 21291, 21399, 21417, 21457, 21459, 21481, 21489, 21511, 21525, 21607, 21619,
        21759, 21765, 21819, 21829, 21879, 21919, 21955, 22005, 22011, 22035, 22057, 22119, 22141, 22171, 22207, 22215,
        22249, 22291, 22309, 22315, 22341, 22357, 22369, 22399, 22425, 22431, 22575, 22581, 22627, 22707, 22801, 22839,
        22885, 22897, 22915, 22935, 22939, 22941, 23025, 23071, 23077, 23085, 23245, 23247, 23257, 23287, 23319, 23355,
        23377, 23379, 23431, 23527, 23617, 23637, 23685, 23767, 23875, 23895, 23919, 23931, 23947, 23949, 23991, 24139,
        24159, 24211, 24301, 24309, 24345, 24355, 24411, 24427, 24531, 24561, 24757, 24771, 24841, 24861, 24937, 24975,
        25017, 25035, 25081, 25125, 25207, 25261, 25311, 25377, 25485, 25491, 25575, 25639, 25641, 25771, 25821, 25897,
        25911, 25927, 25941, 25945, 26031, 26059, 26065, 26095, 26107, 26109, 26119, 26185, 26205, 26259, 26301, 26305,
        26367, 26415, 26445, 26469, 26505, 26509, 26521, 26577, 26667, 26785, 26829, 26887, 26889, 26929, 27001, 27111,
        27115, 27199, 27205, 27297, 27309, 27367, 27391, 27421, 27429, 27471, 27495, 27577, 27589, 27675, 27811, 27817,
        27825, 27909, 27961, 27975, 27999, 28009, 28041, 28065, 28131, 28159, 28185, 28191, 28219, 28221, 28315, 28317,
        28341, 28357, 28371, 28441, 28527, 28555, 28557, 28567, 28579, 28611, 28627, 28675, 28731, 28735, 28741, 28759,
        28815, 28837, 28945, 28965, 29005, 29019, 29061, 29085, 29139, 29161, 29175, 29281, 29407, 29425, 29461, 29577,
        29617, 29637, 29641, 29707, 29781, 29907, 29965, 30055, 30079, 30121, 30141, 30169, 30217, 30237, 30301, 30411,
        30469, 30505, 30565, 30651, 30657, 30825, 30867, 30921, 30945, 31059, 31219, 31239, 31261, 31267, 31285, 31327,
        31447, 31485, 31531, 31635, 31705, 31735, 31779, 31791, 31815, 31899, 31917, 31989, 32017, 32041, 32067, 32149,
        32175, 32199, 32247, 32281, 32317, 32329, 32367, 32395, 32427, 32475, 32569, 32835, 32925, 33049, 33081, 33127,
        33165, 33175, 33205, 33219, 33309, 33331, 33357, 33409, 33411, 33429, 33511, 33549, 33577, 33585, 33621, 33645,
        33649, 33651, 33655, 33687, 33709, 33807, 33871, 33879, 33927, 33949, 33961, 33981, 34051, 34095, 34125, 34195,
        34209, 34215, 34267, 34447, 34461, 34479, 34639, 34659, 34729, 34737, 34771, 34785, 34827, 34849, 34857, 34869,
        34891, 34941, 34951, 35025, 35091, 35107, 35115, 35235, 35245, 35275, 35287, 35311, 35371, 35451, 35487, 35509,
        35649, 35661, 35731, 35755, 35761, 35817, 35821, 35839, 35889, 35907, 35955, 36019, 36045, 36091, 36169, 36171,
        36189, 36255, 36271, 36279, 36337, 36351, 36417, 36427, 36487, 36505, 36511, 36571, 36607, 36651, 36675, 36775,
        36817, 36861, 36901, 36937, 36951, 36985, 37009, 37027, 37107, 37147, 37179, 37197, 37215, 37275, 37299, 37371,
        37471, 37527, 37557, 37575, 37587, 37665, 37699, 37701, 37707, 37711, 37755, 37761, 37779, 37795, 37821, 37945,
        37951, 37971, 37975, 38019, 38049, 38119, 38121, 38181, 38197, 38251, 38307, 38329, 38335, 38439, 38461, 38587,
        38649, 38659, 38737, 38817, 38889, 38925, 38941, 39039, 39079, 39085, 39169, 39207, 39265, 39345, 39429, 39435,
        39441, 39447, 39451, 39459, 39501, 39555, 39591, 39637, 39651, 39745, 39769, 39787, 39799, 39835, 39865, 39867,
        39951, 39981, 40057, 40071, 40137, 40149, 40179, 40201, 40275, 40285, 40287, 40369, 40479, 40611, 40717, 40725,
        40795, 40831, 40837, 40855, 40857, 40927, 40977, 40999, 41019, 41097
    };
};

template <bool b>
constexpr std::uint16_t rns_table_imp<b>::c[262];

template <bool b>
constexpr std::uint16_t rns_table_imp<b>::next[682];

using rns_table = rns_table_imp<true>;

constexpr auto rns_offset(const unsigned i) noexcept -> std::uint64_t
{
    return i < 262U ? rns_table::c[i] : rns_table::next[i - 262U];
}

// a * b modulo m = 2^63 - c for a and b below 2^63: 2^63 = c (mod m) folds the high part two times
constexpr auto rns_mul(const std::uint64_t a, const std::uint64_t b, const std::uint64_t c) noexcept -> std::uint64_t
{
    constexpr std::uint64_t mask {(UINT64_C(1) << 63U) - 1U};
    std::uint64_t hi {};
    const auto lo {boost::int128::detail::umul(a, b, hi)};
    std::uint64_t h2 {};
    const auto l2 {boost::int128::detail::umul((hi << 1U) | (lo >> 63U), c, h2)};
    const auto s {l2 + (lo & mask)};
    h2 += s < l2 ? 1U : 0U;
    const auto r {((h2 << 1U) | (s >> 63U)) * c + (s & mask)};
    const auto m {(UINT64_C(1) << 63U) - c};
    return r >= m ? r - m : r;
}

// v modulo m = 2^63 - c, with 2^64 = 2c (mod m)
constexpr auto rns_red(const std::uint64_t v, const std::uint64_t c) noexcept -> std::uint64_t
{
    const auto m {(UINT64_C(1) << 63U) - c};
    const auto r {(v >> 63U) * c + (v & ((UINT64_C(1) << 63U) - 1U))};
    return r >= m ? r - m : r;
}

constexpr auto rns_red(const boost::int128::uint128_t& v, const std::uint64_t c) noexcept -> std::uint64_t
{
    const auto m {(UINT64_C(1) << 63U) - c};
    const auto r {rns_mul(rns_red(v.high, c), 2U * c, c) + rns_red(v.low, c)};
    return r >= m ? r - m : r;
}

constexpr auto rns_pow(std::uint64_t v, std::uint64_t n, const std::uint64_t c) noexcept -> std::uint64_t
{
    std::uint64_t r {1U};
    for (; n != 0U; n >>= 1U)
    {
        if ((n & 1U) != 0U)
        {
            r = rns_mul(r, v, c);
        }
        v = rns_mul(v, v, c);
    }
    return r;
}

// a * b + x * y modulo m = 2^63 - c for a, b, x and y up to 2^63: 2^64 = 2c (mod m) folds the high word of the sum,
// which is below 2^127
constexpr auto rns_dot(const std::uint64_t a, const std::uint64_t b, const std::uint64_t x, const std::uint64_t y, const std::uint64_t c) noexcept -> std::uint64_t
{
    constexpr std::uint64_t mask {(UINT64_C(1) << 63U) - 1U};
    std::uint64_t h1 {};
    const auto l1 {boost::int128::detail::umul(a, b, h1)};
    std::uint64_t h2 {};
    const auto l2 {boost::int128::detail::umul(x, y, h2)};
    const auto lo {l1 + l2};
    const auto hi {h1 + h2 + (lo < l1 ? 1U : 0U)};
    std::uint64_t h3 {};
    const auto l3 {boost::int128::detail::umul(hi, 2U * c, h3)};
    const auto s {l3 + lo};
    h3 += s < l3 ? 1U : 0U;
    const auto r {((h3 << 1U) | (s >> 63U)) * c + (s & mask)};
    const auto m {(UINT64_C(1) << 63U) - c};
    return r >= m ? r - m : r;
}

// The inverse modulo each of the first 128 primes of the product of its differences to the other 127
template <bool>
struct rns_weight_table_imp
{
    static constexpr std::uint64_t w[128] =
    {
        UINT64_C(0x492903E72D3F7383), UINT64_C(0x0FF9A3A216C0BB81), UINT64_C(0x7E36B519973AF3C9), UINT64_C(0x60906B4598C64081),
        UINT64_C(0x342EA133ED61303E), UINT64_C(0x5606C9D88D80246D), UINT64_C(0x6C7E04EF25B7B645), UINT64_C(0x09A5FE82D5B8E4BA),
        UINT64_C(0x5D9A3549C780A4CA), UINT64_C(0x0F5119295B3D4DF2), UINT64_C(0x04F34CBE49A3A4C7), UINT64_C(0x079670CB4D6C0B0E),
        UINT64_C(0x534677E74D5CD1AE), UINT64_C(0x3DD4DA303B4A7EEA), UINT64_C(0x57FA648D0D22E6FC), UINT64_C(0x69C9B91851A0E8E3),
        UINT64_C(0x1AD597DF8BD19E12), UINT64_C(0x042FD920E564B9DC), UINT64_C(0x45DCB5016C9CED5D), UINT64_C(0x59AEC0F560BEF774),
        UINT64_C(0x70E66C7B25ECF827), UINT64_C(0x5F211CB25E76E84E), UINT64_C(0x761E45D09A8C1C25), UINT64_C(0x32830583D9A72EA4),
        UINT64_C(0x0B1C5E1134EAD839), UINT64_C(0x578064F88C0ADD7D), UINT64_C(0x0A1A5C64105754D2), UINT64_C(0x3DD74429650823F3),
        UINT64_C(0x0D19552A9BF57A21), UINT64_C(0x519133E0884DA5F8), UINT64_C(0x0246C1D0361D5D3F), UINT64_C(0x5DBC0B35B5BE5AFD),
        UINT64_C(0x6584A836B43EEDE3), UINT64_C(0x4C1BA65420F047AA), UINT64_C(0x19C6C7D1D9F57B19), UINT64_C(0x1605C2C84EEDC7C2),
        UINT64_C(0x317DD8DA625F4A3F), UINT64_C(0x4D843B24E9460CD2), UINT64_C(0x67BA9C387555AB67), UINT64_C(0x352D3AEE5598F5DD),
        UINT64_C(0x770455C62D5591B8), UINT64_C(0x5A0A9BA98D64CD2A), UINT64_C(0x59BD93AAA6B3A5F3), UINT64_C(0x5E1E3BA4CB1691F6),
        UINT64_C(0x63651268E5AA87AE), UINT64_C(0x36C94DC9928C9F8D), UINT64_C(0x739E5406FB1F1F77), UINT64_C(0x3677F0D096614D25),
        UINT64_C(0x4B653D04F342EAA1), UINT64_C(0x53579D06157A760B), UINT64_C(0x7ABA7292DCD2073E), UINT64_C(0x2E727A2B02336572),
        UINT64_C(0x3C8730E7CD594E7E), UINT64_C(0x31B0E38F7423F08D), UINT64_C(0x77760A15AECE8B57), UINT64_C(0x3791CBDDA3451E66),
        UINT64_C(0x184B23CE67D359AF), UINT64_C(0x7926F9F7DAFED8DA), UINT64_C(0x38A0BF2553674DCD), UINT64_C(0x568417A3A7D3CFE0),
        UINT64_C(0x1A961B324FFC8985), UINT64_C(0x511A49A0D2BBCFEA), UINT64_C(0x23BF90C0EA661885), UINT64_C(0x13AD6AFB967A5F2B),
        UINT64_C(0x1B6B6A505BDB76C3), UINT64_C(0x2481C07558799FB5), UINT64_C(0x0FADA4E5D39C1266), UINT64_C(0x204308FE012BF520),
        UINT64_C(0x6537241617FBE13C), UINT64_C(0x3368CAC1778725BD), UINT64_C(0x63FEE4B6719E9EA7), UINT64_C(0x11A9A0905AA079F5),
        UINT64_C(0x130FED7DF2CA2BA6), UINT64_C(0x17E13EA61AE46726), UINT64_C(0x1E704A41C2DA708C), UINT64_C(0x6EBEEDAF0CA44D01),
        UINT64_C(0x35A239973DD2F86D), UINT64_C(0x44BE2BB94929FEDA), UINT64_C(0x7A16F2FBE40B4EC7), UINT64_C(0x663F6774F5CABE92),
        UINT64_C(0x3DEA661B0C742E3D), UINT64_C(0x0DD729F9674CF2C3), UINT64_C(0x636D495D59A81240), UINT64_C(0x6BF0402AA5FACF5E),
        UINT64_C(0x73162D3743C1626D), UINT64_C(0x36D91F683866E358), UINT64_C(0x5FF035ECEF4C7D56), UINT64_C(0x750779383474EE62),
        UINT64_C(0x4012A5899DB42E80), UINT64_C(0x0E147CA6BAAF858A), UINT64_C(0x5382B56B071227C0), UINT64_C(0x114F584BD8016B2F),
        UINT64_C(0x164759C6ABB3301A), UINT64_C(0x4AF0642C0DDE31D0), UINT64_C(0x1B12235821EB25C2), UINT64_C(0x57F0DA9E5BD4460D),
        UINT64_C(0x67EC611F7A12FDC7), UINT64_C(0x4872614653AF1C68), UINT64_C(0x372EE61FCB9A30AB), UINT64_C(0x737E5B5EB979D562),
        UINT64_C(0x354D242354ED6992), UINT64_C(0x4865B6A79CCA806C), UINT64_C(0x04A2ECDE43CACC9F), UINT64_C(0x3FA73A3B7CA4A03F),
        UINT64_C(0x62ADABA16972FE55), UINT64_C(0x6D3AE9BBA2092623), UINT64_C(0x4ECFBC68F87B9B1E), UINT64_C(0x5AF8174990757ECD),
        UINT64_C(0x3D996D990E194420), UINT64_C(0x485B960BC125103F), UINT64_C(0x4FE013C183604542), UINT64_C(0x31A9B40E4F5F9A49),
        UINT64_C(0x1916F44B38623501), UINT64_C(0x3FEE8E52DA9C0C54), UINT64_C(0x36E08BF78E8A3EAB), UINT64_C(0x52300A8C13C8157E),
        UINT64_C(0x0C27D574187D098D), UINT64_C(0x6937BBBED4327C98), UINT64_C(0x0A55F7B053053135), UINT64_C(0x30EE4DA84F15179B),
        UINT64_C(0x20A38B6168B19CF6), UINT64_C(0x3B49FD01FA6BA044), UINT64_C(0x0753A8186953BD46), UINT64_C(0x1B84AD0DBC73E852),
        UINT64_C(0x5EB222A276811071), UINT64_C(0x2B5EF33C74661DAA), UINT64_C(0x4C72406E7FDD6DF9), UINT64_C(0x2F1BD8B636D552C9)
    };
};

template <bool b>
constexpr std::uint64_t rns_weight_table_imp<b>::w[128];

using rns_weight_table = rns_weight_table_imp<true>;

// The inverse of M / m modulo m = 2^63 - c, for M the product of the first n primes and m prime i of them: each other
// prime j is c - cj more than m. Up to 128 primes, the table has the inverse with the primes from n in it too.
constexpr auto rns_weight(const unsigned i, const unsigned n) noexcept -> std::uint64_t
{
    const bool listed {n <= 128U};
    const unsigned last {listed ? 128U : n};
    const auto c {rns_offset(i)};
    const auto m {(UINT64_C(1) << 63U) - c};
    std::uint64_t w {listed ? rns_weight_table::w[i] : UINT64_C(1)};
    std::uint64_t part {1U};
    for (unsigned j {listed ? n : 0U}; j < last; ++j)
    {
        const auto cj {rns_offset(j)};
        part *= j == i ? 1U : j < i ? c - cj : cj - c;
        if ((j & 3U) == 3U || j + 1U == last)
        {
            w = rns_mul(w, part, c);
            part = 1U;
        }
    }
    // The differences to the primes above m are below zero, and a^(m - 2) is the inverse of a
    w = ((last - (listed ? n : i + 1U)) & 1U) != 0U ? m - w : w;
    return listed ? w : rns_pow(w, m - 2U, c);
}

// acc += x / m modulo 1 rounded down, for x < m = 2^63 - c. The n words of acc are 64 bits of the fraction each, low
// word first. x 2^64 = (2x + h) m + (h c + l) for 2x c = h 2^63 + l gives a word of the quotient with no division.
constexpr auto rns_add_fraction(std::uint64_t* const acc, const int n, std::uint64_t x, const std::uint64_t c) noexcept -> void
{
    const auto m {(UINT64_C(1) << 63U) - c};
    for (int k {n - 1}; k >= 0; --k)
    {
        std::uint64_t h {};
        const auto l {boost::int128::detail::umul(x, 2U * c, h)};
        h = (h << 1U) | (l >> 63U);
        auto q {2U * x + h};
        x = h * c + (l & ((UINT64_C(1) << 63U) - 1U));
        if (x >= m)
        {
            x -= m;
            ++q;
        }
        for (int t {k}; t < n && q != 0U; ++t)
        {
            acc[t] += q;
            q = acc[t] < q ? 1U : 0U;
        }
    }
}

// The result of a comparison besides the sign -1, 0 or 1
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int rns_unknown {2};

// The product of the primes is above 2^rns_prime_bits
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int rns_prime_bits {63 * 944 - 1};

// The most words of a sum of fractions
BOOST_DECIMAL_INLINE_CONSTEXPR_VARIABLE int rns_sum_words {48};

// |v| / M in the words of acc, low word first and up to count units too low, for an integer v whose residues for prime i
// and the next prime f(i, r) puts in r, with |v| below
// a quarter of the product M of count primes. Returns the sign of v, or rns_unknown where |v| / M is below count units.
template <typename F>
constexpr auto rns_fraction(const F& f, const unsigned count, const int words, std::uint64_t* const acc) noexcept -> int
{
    for (int k {}; k < words; ++k)
    {
        acc[k] = 0U;
    }
    std::uint64_t terms {};
    for (unsigned i {}; i < count; i += 2U)
    {
        std::uint64_t r[2] {};
        f(i, r);
        for (unsigned l {}; l < 2U && i + l < count; ++l)
        {
            if (r[l] != 0U)
            {
                const auto c {rns_offset(i + l)};
                ++terms;
                rns_add_fraction(acc, words, rns_mul(r[l], rns_weight(i + l, count), c), c);
            }
        }
    }
    if (terms == 0U)
    {
        return 0;
    }
    // The exact sum is below a half for v > 0, and from a half up to 1 for v < 0: then 1 less the sum is |v| / M
    const bool neg {(acc[words - 1] >> 63U) != 0U};
    if (!neg)
    {
        return 1;
    }
    std::uint64_t carry {1U};
    bool high {};
    for (int k {}; k < words; ++k)
    {
        acc[k] = ~acc[k] + carry;
        carry = carry != 0U && acc[k] == 0U ? 1U : 0U;
        high = high || (k != 0 && acc[k] != 0U);
    }
    if (!high && acc[0] < terms)
    {
        return rns_unknown;
    }
    for (int k {}; k < words && terms != 0U; ++k)
    {
        const auto t {acc[k]};
        acc[k] = t - terms;
        terms = t < terms ? 1U : 0U;
    }
    return -1;
}

// The sum of rns_fraction with the count of its primes, its words, and its top word that is not zero
struct rns_sum
{
    std::uint64_t w[static_cast<std::size_t>(rns_sum_words)];
    unsigned count;
    int words;
    int top;
};

// The sign of the integer v of f, which is below 2^(bits - 2), with its sum in a: rns_unknown where the primes do not
// hold v. Where the top word is below word low, v is smaller, and fewer primes give more of its bits.
template <typename F>
constexpr auto rns_sum_of(const F& f, int bits, const int low, rns_sum& a) noexcept -> int
{
    while (bits > 0 && bits <= rns_prime_bits)
    {
        a.count = static_cast<unsigned>(bits + 63) / 63U;
        a.words = static_cast<int>(a.count) + 4 < rns_sum_words ? static_cast<int>(a.count) + 4 : rns_sum_words;
        const int sign {rns_fraction(f, a.count, a.words, a.w)};
        if (sign == 0)
        {
            return 0;
        }
        a.top = a.words - 1;
        for (; a.top > 0 && a.w[a.top] == 0U; --a.top) {}
        if (sign != rns_unknown && a.top >= low)
        {
            return sign;
        }
        // |v| is below 2^(64 low + 1) units of the last word of the sum times M, or 2^10 units for the sign alone
        bits = 63 * static_cast<int>(a.count) - 64 * a.words + (low == 0 ? 12 : 64 * low + 3);
    }
    return rns_unknown;
}

} // namespace detail
} // namespace decimal
} // namespace boost

#endif // BOOST_DECIMAL_DETAIL_CMATH_IMPL_RNS_HPP
