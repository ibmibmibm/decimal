// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The hex form follows C and C++: a hex point, and an exponent that is a power of two

#include <boost/decimal.hpp>
#include <boost/core/lightweight_test.hpp>
#include <cerrno>
#include <cstring>
#include <limits>
#include <locale>
#include <random>
#include <string>
#include <type_traits>

using namespace boost::decimal;
using namespace boost::decimal::literals;

template <typename T>
auto print(const T value, const int precision = -1) -> std::string
{
    char buffer[1024];
    const auto r {precision < 0 ? to_chars(buffer, buffer + sizeof(buffer), value, chars_format::hex) :
                                  to_chars(buffer, buffer + sizeof(buffer), value, chars_format::hex, precision)};
    BOOST_TEST(r.ec == std::errc {});
    return {buffer, r.ptr};
}

template <typename T>
auto read(const std::string& str, const std::ptrdiff_t used) -> T
{
    T value {42};
    const auto r {from_chars(str, value, chars_format::hex)};
    BOOST_TEST(r.ec == std::errc {});
    BOOST_TEST_EQ(r.ptr - str.data(), used);
    return value;
}

template <typename T>
auto read(const std::string& str) -> T
{
    return read<T>(str, static_cast<std::ptrdiff_t>(str.size()));
}

template <typename T>
constexpr auto constant_read() -> T
{
    const char str[] {'1', '.', '8', 'p', '+', '4'};
    T value {};
    from_chars(str, str + sizeof(str), value, chars_format::hex);
    return value;
}

// The room is checked before a pointer goes past it
template <typename T>
constexpr auto constant_print() -> bool
{
    char str[1] {};
    return to_chars(str, str + 1, T{-1}, chars_format::hex, 1).ec == std::errc::value_too_large;
}

template <typename T>
void test_read()
{
    static_assert(constant_read<T>() == T{24}, "The conversion works in a constant expression");

    BOOST_TEST_EQ(read<T>("1p+2"), T{4});
    BOOST_TEST_EQ(read<T>("f.fp+3"), T(127.5_DL));
    BOOST_TEST_EQ(read<T>("-FF"), T{-255});
    BOOST_TEST_EQ(read<T>(".0008p1"), ldexp(T{1}, -12));
    BOOST_TEST_EQ(read<T>("1p-3"), T(0.125_DL));
    BOOST_TEST_EQ(read<T>("0.0p5"), T{0});

    // The prefix is not part of the text, as for std::from_chars
    BOOST_TEST_EQ(read<T>("0x123", 1), T{0});

    // Any number of digits, before and after the point
    BOOST_TEST_EQ(read<T>("1" + std::string(50U, '0') + "p-200"), T{1});
    BOOST_TEST_EQ(read<T>("0." + std::string(50U, '0') + "1p204"), T{1});
    BOOST_TEST_EQ(read<T>("1." + std::string(60U, '0') + "1"), T{1});
    BOOST_TEST_EQ(read<T>("1." + std::string(60U, '9') + "p-4"), T(0.1_DL));

    // Each power of two that the type can have, next to a second conversion
    constexpr auto max_power {std::numeric_limits<T>::max_exponent10 * 3};
    for (int power {-max_power}; power <= max_power; power += 1 + max_power / 200)
    {
        const auto text {"1.2345p" + std::to_string(power)};
        BOOST_TEST_EQ(read<T>(text), ldexp(T{0x12345}, power - 16));
    }
}

// The exponent of an exact value is the nearest to 0 (C 7.24.1.6)
void test_quantum()
{
    BOOST_TEST(to_bits(read<decimal64_t>("1.8p+4")) == to_bits(decimal64_t{24, 0}));
    BOOST_TEST(to_bits(read<decimal64_t>("6.4p+4")) == to_bits(decimal64_t{100, 0}));
    BOOST_TEST(to_bits(read<decimal64_t>("8p-4")) == to_bits(decimal64_t{5, -1}));
    BOOST_TEST(to_bits(read<decimal64_t>("0p+5")) == to_bits(decimal64_t{0, 0}));
}

#ifndef BOOST_DECIMAL_NO_CONSTEVAL_DETECTION

// The hex digits of (10^digits + tail) * 10^(exponent - 1)
std::string exact_text(const unsigned tail, const int digits, const int exponent)
{
    std::string text {"1"};
    for (int i {1}; i < digits + exponent; ++i)
    {
        unsigned carry {i == digits ? tail : 0U};
        for (auto c {text.rbegin()}; c != text.rend(); ++c)
        {
            carry += 10U * static_cast<unsigned>(*c <= '9' ? *c - '0' : *c - 'a' + 10);
            *c = "0123456789abcdef"[carry % 16U];
            carry /= 16U;
        }
        if (carry != 0U)
        {
            text.insert(0U, 1U, "0123456789abcdef"[carry]);
        }
    }
    return text;
}

// Text that has far more digits than the parser keeps, next to a value and next to a tie of two values
template <typename T>
void test_long_text()
{
    const auto mode {boost::decimal::fegetround()};
    constexpr int exponent {std::numeric_limits<T>::max_exponent10 / 2};
    constexpr int digits {std::numeric_limits<T>::digits};
    const auto one {T{1, digits - 1}};
    for (const auto offset : {T{0}, T{1}, T{2}})
    {
        // Two values next to each other with the tie between them, times a power of ten that is an integer
        const T low {scalbn(one + offset, exponent)};
        const T high {scalbn(one + offset + 1, exponent)};
        const auto text {exact_text(static_cast<unsigned>(static_cast<int>(offset)) * 10U, digits, exponent)};
        const auto tie {exact_text(static_cast<unsigned>(static_cast<int>(offset)) * 10U + 5U, digits, exponent)};

        BOOST_TEST_EQ(read<T>(text), low);
        BOOST_TEST_EQ(read<T>(text + "." + std::string(99U, '0') + "1"), low);
        BOOST_TEST_EQ(read<T>(tie), offset == T{1} ? high : low);
        BOOST_TEST_EQ(read<T>(tie + "." + std::string(99U, '0') + "1"), high);

        fesetround(rounding_mode::fe_dec_upward);
        BOOST_TEST_EQ(read<T>(text), low);
        BOOST_TEST_EQ(read<T>(text + "." + std::string(99U, '0') + "1"), high);
        BOOST_TEST_EQ(read<T>("-" + text + ".1"), -low);
        fesetround(mode);
    }
}

// The value rounds once, in the current mode, and the sign counts
void test_rounding()
{
    // 0x1312d05 / 2 is 10000002.5
    const auto mode {boost::decimal::fegetround()};
    BOOST_TEST_EQ(read<decimal32_t>("1312d05p-1"), 1.0e7_DF);
    for (const auto directed : {rounding_mode::fe_dec_upward, rounding_mode::fe_dec_downward})
    {
        fesetround(directed);
        const auto up {directed == rounding_mode::fe_dec_upward};
        BOOST_TEST_EQ(read<decimal32_t>("1312d05p-1"), up ? 1.000001e7_DF : 1.0e7_DF);
        BOOST_TEST_EQ(strtod32("-0x1312d05p-1", nullptr), up ? -1.0e7_DF : -1.000001e7_DF);
        // The tie 12345675 with a bit far below it
        BOOST_TEST_EQ(read<decimal32_t>("bc614b.0000000000000000001"), up ? 1.234568e7_DF : 1.234567e7_DF);
    }
    fesetround(mode);
    BOOST_TEST_EQ(read<decimal32_t>("bc614b"), 1.234568e7_DF);
    BOOST_TEST_EQ(read<decimal32_t>("bc6155"), 1.234568e7_DF);
    BOOST_TEST_EQ(read<decimal32_t>("bc6155.0000000000000000001"), 1.234569e7_DF);

    // A value far below the smallest one is still not zero
    fesetround(rounding_mode::fe_dec_upward);
    BOOST_TEST_EQ(read<decimal32_t>("1p-999999"), std::numeric_limits<decimal32_t>::denorm_min());
    BOOST_TEST_EQ(read<decimal128_t>("0.8p-99999"), std::numeric_limits<decimal128_t>::denorm_min());
    fesetround(mode);

    // The last of the 32 digits that the parser keeps is 0, and the next one is not
    BOOST_TEST_EQ(read<decimal32_t>("1.9999a70592e6f7f13dc55d6cc2a0f9e3p-4"), 0.1000001_DF);
    fesetround(rounding_mode::fe_dec_downward);
    BOOST_TEST_EQ(read<decimal32_t>("1c65eb85ded5030ddf39db293e4c88c0.fp52"), 1.699999e53_DF);
    // A precision rounds in the current mode
    BOOST_TEST_EQ(print(1.99_DF, 0), "1p+0");
    BOOST_TEST_EQ(print(-1.01_DF, 0), "-2p+0");
    fesetround(mode);
}

#endif

// The dropped digits put the value above the tie between the largest value and infinity
void test_overflow()
{
    const std::string text {"1.2ba094e11e899080a909849e059bf3e57p322"};
    decimal32_t value {42};
    BOOST_TEST(from_chars(text, value, chars_format::hex).ec == std::errc::result_out_of_range);
    BOOST_TEST_EQ(value, decimal32_t{42});
    errno = 0;
    static_cast<void>(strtod32(("0x" + text).c_str(), nullptr));
    BOOST_TEST_EQ(errno, ERANGE);
}

template <typename T>
void test_print()
{
    static_assert(constant_print<T>(), "The text does not fit");

    BOOST_TEST_EQ(print(T{255}), "f.fp+4");
    BOOST_TEST_EQ(print(T{24}), "1.8p+4");
    BOOST_TEST_EQ(print(T{1}), "1p+0");
    BOOST_TEST_EQ(print(T{-5, -1}), "-8p-4");
    BOOST_TEST_EQ(print(T{0}), "0p+0");
    BOOST_TEST_EQ(print(T{255}, 0), "1p+8");
    BOOST_TEST_EQ(print(T{255}, 3), "f.f00p+4");
    BOOST_TEST_EQ(print(T{0}, 2), "0.00p+0");
    BOOST_TEST_EQ(print(T{1, -1}, 2), "1.9ap-4");

    // A precision gives the digits of the exact value, also after those that tell all values apart
    BOOST_TEST_EQ(print(T{1, -1}, 100), "1." + std::string(99U, '9') + "ap-4");
    BOOST_TEST_EQ(print(T{1234567, 4}, 40), "2.dfdbf97" + std::string(33U, '0') + "p+32");
    BOOST_TEST_EQ(print(T{1, 30}, 20), "c.9f2c9cd04674edea4000p+96");

    // The zeros of the precision are written only if the exponent fits after them
    std::string text(23U, '!');
    auto result = to_chars(&text[0], &text[0] + 22, T{-1, 10}, chars_format::hex, 16);
    BOOST_TEST(result.ec == std::errc::value_too_large);
    BOOST_TEST(result.ptr == &text[0] + 22);
    BOOST_TEST_EQ(text[18], '!');
    result = to_chars(&text[0], &text[0] + 23, T{-1, 10}, chars_format::hex, 16);
    BOOST_TEST(result);
    BOOST_TEST(result.ptr == &text[0] + 23);
    BOOST_TEST_EQ(text, "-2.540be40000000000p+32");

    // A tie goes to the even digit
    BOOST_TEST_EQ(print(T{25, -1}, 0), "2p+0");
    BOOST_TEST_EQ(print(T{2500001, -6}, 0), "3p+0");
    BOOST_TEST_EQ(print(T{35, -1}, 0), "4p+0");
    BOOST_TEST_EQ(print(T{155, -1}, 0), "1p+4");
    BOOST_TEST_EQ(print(T{145, -1}, 0), "ep+0");
}

// Each value reads back from its own text, which fits the limit with a null character
template <typename T>
void test_round_trip()
{
    const auto check = [](const T value)
    {
        const auto text {print(value)};
        BOOST_TEST_EQ(read<T>(text), value);
        BOOST_TEST_LT(text.size(), static_cast<std::size_t>(formatting_limits<T>::hex_format_max_chars));
    };

    BOOST_TEST_LT(print(-(std::numeric_limits<T>::max)(), 3).size(), static_cast<std::size_t>(formatting_limits<T, 3>::hex_format_max_chars));

    using limits = std::numeric_limits<T>;
    check((limits::max)());
    check(-(limits::max)());
    check((limits::min)());
    check(-limits::denorm_min());

    std::mt19937_64 rng(42);
    for (int i {}; i < 512; ++i)
    {
        const T value {static_cast<typename T::significand_type>(rng() >> (i % 40)), static_cast<int>(rng() % 180U) - 95, i % 2 == 0};
        if (value != T{0} && !isinf(value))
        {
            check(value);
        }
    }
}

template <typename T, typename CharT, typename Function>
void check_strtod(const CharT* str, const std::ptrdiff_t used, const T expected, const int error, Function function)
{
    CharT* end {};
    errno = 0;
    BOOST_TEST_EQ(function(str, &end), expected);
    BOOST_TEST_EQ(errno, error);
    BOOST_TEST_EQ(end - str, used);
}

void check(const std::string& str, const std::ptrdiff_t used, const decimal64_t expected, const int error = 0)
{
    check_strtod(str.c_str(), used, expected, error, strtod64);
    const std::wstring wide(str.begin(), str.end());
    check_strtod(wide.c_str(), used, expected, error, wcstod64);
}

class other_point : public std::numpunct<char>
{
public:
    explicit other_point(const char c) : point {c} {}

private:
    auto do_decimal_point() const -> char override { return point; }

    char point;
};

// strtod reads the prefix 0x
void test_strtod()
{
    check("0x1.8p+4", 8, 24_DD);
    check(" -0X1.8P+4z", 10, -24_DD);
    check("+0xffg", 5, 255_DD);
    check("0x.8", 4, 0.5_DD);
    check("0x1e2", 5, 482_DD);
    check("0x" + std::string(2000U, '0') + "1p3", 2005, 8_DD);

    // Without a hex digit, the number is the 0
    check("0x", 1, 0_DD);
    check("0x.p1", 1, 0_DD);
    check("0xinf", 1, 0_DD);

    // Without an exponent digit, the number ends before the p
    check("0x1p+", 3, 1_DD);

    check("0x1p99999", 9, std::numeric_limits<decimal64_t>::infinity(), ERANGE);
    check("0xap-99999", 10, 0_DD, ERANGE);
    check("0x0p5", 5, 0_DD);

    std::locale::global(std::locale(std::locale::classic(), new other_point(',')));
    check("0x1,8p+4", 8, 24_DD);
    check("0x1.8", 3, 1_DD);

    // The point has priority over the exponent, as in C
    std::locale::global(std::locale(std::locale::classic(), new other_point('p')));
    check("0x1p4", 5, 1.25_DD);
    check("0x1p+4", 4, 1_DD);
    check("0x1p8p+0", 8, 1.5_DD);
    std::locale::global(std::locale::classic());
}

template <typename T>
void test()
{
    test_read<T>();
    test_print<T>();
    test_round_trip<T>();
    #ifndef BOOST_DECIMAL_NO_CONSTEVAL_DETECTION
    test_long_text<T>();
    #endif
}

int main()
{
    test<decimal32_t>();
    test<decimal64_t>();
    test<decimal128_t>();
    test<decimal_fast32_t>();
    test<decimal_fast64_t>();
    test<decimal_fast128_t>();

    test_quantum();
    test_overflow();
    #ifndef BOOST_DECIMAL_NO_CONSTEVAL_DETECTION
    test_rounding();
    #endif
    test_strtod();

    return boost::report_errors();
}
