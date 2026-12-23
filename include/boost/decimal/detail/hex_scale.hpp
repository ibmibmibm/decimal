// Copyright 2026 Shen-Ta Hsieh
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_DECIMAL_DETAIL_HEX_SCALE_HPP
#define BOOST_DECIMAL_DETAIL_HEX_SCALE_HPP

#include <boost/decimal/detail/config.hpp>
#include <boost/decimal/detail/attributes.hpp>
#include <boost/decimal/detail/concepts.hpp>
#include <boost/decimal/detail/countl.hpp>
#include <boost/decimal/detail/int128.hpp>
#include <boost/decimal/detail/parser.hpp>

#ifndef BOOST_DECIMAL_BUILD_MODULE
#include <cstddef>
#include <cstdint>
#endif

#if !defined(BOOST_DECIMAL_DISABLE_CLIB)

namespace boost {
namespace decimal {
namespace detail {

// The hex digits that tell all values of the type apart: 16^(digits - 1) is above 10^precision
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_CUDA_CONSTEXPR auto max_hex_digits() noexcept -> int
{
    return precision_v<DecimalType> * 83049 / 100000 + 2;
}

// The 64-bit words of the largest number. 5^n has less than 2.33 bits for each unit of n, and the significand
// and the normalization add 192 bits. store can set two words above the number
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_CUDA_CONSTEXPR auto hex_words() noexcept -> int
{
    return ((emax_v<DecimalType> + 2 * precision_v<DecimalType> + 8) * 233 / 100 + 192) / 64 + 3;
}

// Sets words, which are all zero, to x * 2^shift, and gives their number
BOOST_DECIMAL_CUDA_CONSTEXPR auto store(std::uint64_t* words, const int128::uint128_t x, const int shift) noexcept -> int
{
    const auto size {shift / 64};
    const auto bits {static_cast<unsigned>(shift % 64)};
    const auto low {x << bits};
    words[size] = low.low;
    words[size + 1] = low.high;
    words[size + 2] = (x.high >> 1U) >> (63U - bits);
    return size + 3;
}

BOOST_DECIMAL_CUDA_CONSTEXPR void multiply(std::uint64_t* words, int& size, const std::uint64_t factor) noexcept
{
    std::uint64_t carry {};
    for (int i {}; i < size; ++i)
    {
        std::uint64_t high {};
        words[i] = int128::detail::umul(words[i], factor, high) + carry;
        carry = high + static_cast<std::uint64_t>(words[i] < carry);
    }
    if (carry != 0U)
    {
        words[size++] = carry;
    }
}

BOOST_DECIMAL_CUDA_CONSTEXPR void multiply_pow5(std::uint64_t* words, int& size, int exponent) noexcept
{
    // The largest power of five that fits in 64 bits is 5^27
    for (; exponent >= 27; exponent -= 27)
    {
        multiply(words, size, UINT64_C(7450580596923828125));
    }
    std::uint64_t power {1U};
    for (; exponent > 0; --exponent)
    {
        power *= 5U;
    }
    multiply(words, size, power);
}

// The integer part of x * 2^exp2 * 5^exp5, which is less than 2^128, for exp5 of at least 0. Sets inexact if there is a fraction
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_CUDA_CONSTEXPR auto scale_up(const int128::uint128_t x, const int exp2, const int exp5, bool& inexact) noexcept -> int128::uint128_t
{
    std::uint64_t words[static_cast<std::size_t>(hex_words<DecimalType>())] {};
    int size {store(words, x, 0)};
    multiply_pow5(words, size, exp5);

    const auto right {exp2 < 0 ? -exp2 : 0};
    const auto dropped {right / 64};
    for (int i {}; i < dropped && i < size; ++i)
    {
        inexact = inexact || words[i] != 0U;
    }
    if (dropped >= size)
    {
        return 0U;
    }

    const auto bits {static_cast<unsigned>(right % 64)};
    const auto next {dropped + 1 < size ? words[dropped + 1] : 0U};
    const auto above {dropped + 2 < size ? words[dropped + 2] : 0U};
    inexact = inexact || (words[dropped] & ((std::uint64_t {1U} << bits) - 1U)) != 0U;
    const int128::uint128_t result {(next >> bits) | ((above << 1U) << (63U - bits)), (words[dropped] >> bits) | ((next << 1U) << (63U - bits))};
    return result << static_cast<unsigned>(exp2 > 0 ? exp2 : 0);
}

// The exact value of significand * 10^exp10 / 2^exp2, which is less than 1, as a source of hex digits
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
class hex_quotient
{
private:
    std::uint64_t rest[static_cast<std::size_t>(hex_words<DecimalType>())] {};
    std::uint64_t divisor[static_cast<std::size_t>(hex_words<DecimalType>())] {};
    int size {};

public:
    BOOST_DECIMAL_CUDA_CONSTEXPR hex_quotient(const int128::uint128_t significand, const int exp10, const int exp2) noexcept
    {
        const auto shift {exp10 - exp2};
        int rest_size {store(rest, significand, shift > 0 ? shift : 0)};
        multiply_pow5(rest, rest_size, exp10 > 0 ? exp10 : 0);
        size = store(divisor, 1U, shift < 0 ? -shift : 0);
        multiply_pow5(divisor, size, exp10 < 0 ? -exp10 : 0);
        while (divisor[size - 1] == 0U)
        {
            --size;
        }

        // The top bit of the divisor is set, so that its top word gives the next digits or the value below them
        const auto factor {std::uint64_t {1U} << static_cast<unsigned>(countl_zero(divisor[size - 1]))};
        multiply(rest, rest_size, factor);
        multiply(divisor, size, factor);
    }

    // Sets rest to rest * 2^shift - digits * divisor, and gives the part of it above the words
    BOOST_DECIMAL_CUDA_CONSTEXPR auto step(const unsigned shift, const int digits) noexcept -> std::int64_t
    {
        std::uint64_t above {};
        std::uint64_t borrow {};
        for (int i {}; i < size; ++i)
        {
            const auto left {(rest[i] << shift) | above};
            above = (rest[i] >> 1U) >> (63U - shift);
            std::uint64_t high {};
            const auto low {int128::detail::umul(divisor[i], static_cast<std::uint64_t>(digits), high) + borrow};
            borrow = high + static_cast<std::uint64_t>(low < borrow) + static_cast<std::uint64_t>(left < low);
            rest[i] = left - low;
        }
        return static_cast<std::int64_t>(above) - static_cast<std::int64_t>(borrow);
    }

    // Compares rest with the divisor
    BOOST_DECIMAL_CUDA_CONSTEXPR auto compare() const noexcept -> int
    {
        for (int i {size}; i-- > 0;)
        {
            if (rest[i] != divisor[i])
            {
                return rest[i] < divisor[i] ? -1 : 1;
            }
        }
        return 0;
    }

    BOOST_DECIMAL_CUDA_CONSTEXPR auto is_zero() const noexcept -> bool
    {
        int i {size};
        while (i > 0 && rest[i - 1] == 0U)
        {
            --i;
        }
        return i == 0;
    }

    // Gives the next one to seven digits as one value. The rest is below the divisor, from the constructor on, so the
    // digits are below 2^28. The divisor rounds up by at most 2^-31 of it, so the estimate is at most one too small
    BOOST_DECIMAL_CUDA_CONSTEXPR auto next_digits(const unsigned count) noexcept -> int
    {
        const auto shift {4U * count};
        auto digits {static_cast<int>((rest[size - 1] >> (32U - shift)) / ((divisor[size - 1] >> 32U) + 1U))};
        if (step(shift, digits) != 0 || compare() >= 0)
        {
            step(0U, 1);
            ++digits;
        }
        return digits;
    }

    // Compares the hex digits from first, which have the point 4 bits below exp2, with this value
    BOOST_DECIMAL_CUDA_CONSTEXPR auto compare_text(const char* first, const char* last) noexcept -> int
    {
        auto carry {step(4U, 0)};
        while (carry == 0 && compare() < 0 && !is_zero())
        {
            // Seven digits at a time, with zeros after the last one
            int digits {};
            for (int i {}; i < 7; ++i)
            {
                first += static_cast<int>(first != last && *first == '.');
                const auto is_digit {first != last && is_hex_char(*first)};
                digits = digits * 16 + (is_digit ? digit_from_char(*first) : 0);
                first += static_cast<int>(is_digit);
            }
            carry = step(28U, digits);
        }
        if (carry != 0 || !is_zero())
        {
            return carry < 0 ? 1 : -1;
        }

        // Without a rest, only a nonzero digit makes the text larger
        while (first != last && (*first == '0' || *first == '.'))
        {
            ++first;
        }
        return static_cast<int>(first != last && is_hex_char(*first));
    }
};

// Gives scaled, the integer part of a number times 10^scale, one more if the hex digits of the number say so.
// The digits from first have the point at 2^exp2. Clears inexact if the result is exact
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_NO_INLINE BOOST_DECIMAL_CUDA_CONSTEXPR auto step_to_text(const int128::uint128_t scaled, const int scale, const int exp2,
                                                                       const char* first, const char* last, bool& inexact) noexcept -> int128::uint128_t
{
    const auto order {hex_quotient<DecimalType>{scaled + 1U, -scale, exp2 + 4}.compare_text(first, last)};
    inexact = order != 0;
    return scaled + static_cast<unsigned>(order >= 0);
}

// The integer part of significand * 2^exponent * 10^scale, as scale_up, for a scale below 0
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_NO_INLINE BOOST_DECIMAL_CUDA_CONSTEXPR auto scale_down(const int128::uint128_t significand, const int exponent, const int scale, bool& inexact) noexcept -> int128::uint128_t
{
    hex_quotient<DecimalType> quotient {significand, scale, 128 - exponent};
    int128::uint128_t result {};
    for (int i {}; i < 5; ++i)
    {
        const auto count {i < 4 ? 7U : 4U};
        result = (result << (4U * count)) | static_cast<std::uint64_t>(quotient.next_digits(count));
    }
    inexact = !quotient.is_zero();
    return result;
}

// Turns significand * 2^exponent into a decimal significand, and exponent into its power of ten. An inexact
// significand has at least two digits more than the type and never ends in 0 or 5, so that it rounds as the value.
// The text from first to last has the digits of the value, of which significand has the first 32
template <BOOST_DECIMAL_DECIMAL_FLOATING_TYPE DecimalType>
BOOST_DECIMAL_CUDA_CONSTEXPR auto hex_to_decimal(const int128::uint128_t significand, std::int32_t& exponent, const char* first, const char* last) noexcept -> int128::uint128_t
{
    if (significand == 0U)
    {
        exponent = 0;
        return 0U;
    }

    // The value is at least 10^log10, and less than 10^(log10 + 1.31). 646456993 is log10(2) * 2^31
    const auto log2 {static_cast<std::int64_t>(127 - countl_zero(significand)) + exponent};
    const auto log10 {static_cast<int>((log2 * INT64_C(646456993)) >> 31U)};
    if (log10 > emax_v<DecimalType>)
    {
        exponent = emax_v<DecimalType> + 1;
        return 1U;
    }

    // Digits far below the smallest value do not change the result
    constexpr int max_scale {precision_v<DecimalType> + 1 - emin_v<DecimalType>};
    if (log10 + 2 <= -max_scale)
    {
        exponent = -max_scale;
        return 1U;
    }
    const auto digits_scale {precision_v<DecimalType> + 1 - log10};
    auto scale {digits_scale < max_scale ? digits_scale : max_scale};
    bool inexact {};
    auto result {scale < 0 ? scale_down<DecimalType>(significand, exponent, scale, inexact) :
                             scale_up<DecimalType>(significand, exponent + scale, scale, inexact)};
    if ((significand.high >> 60U) != 0U)
    {
        while (*first == '-' || *first == '.' || *first == '0')
        {
            ++first;
        }
        auto dropped {first};
        for (int digits {}; dropped != last && (*dropped == '.' || *dropped == '0' || (digits < 32 && is_hex_char(*dropped))); ++dropped)
        {
            digits += static_cast<int>(*dropped != '.');
        }
        if (dropped != last && is_hex_char(*dropped))
        {
            // The digits after the first 32 change the rounding only if they reach a result that ends in 0 or 5
            inexact = true;
            if (result % 5U == 4U)
            {
                result = step_to_text<DecimalType>(result, scale, exponent + 128, first, last, inexact);
            }
        }
    }
    if (inexact)
    {
        result += static_cast<unsigned>(result % 5U == 0U);
    }
    else
    {
        // An exact value has the exponent that is the nearest to 0
        while (scale > 0 && result % 10U == 0U)
        {
            result /= 10U;
            --scale;
        }
    }

    exponent = -scale;
    return result;
}

} // namespace detail
} // namespace decimal
} // namespace boost

#endif // BOOST_DECIMAL_DISABLE_CLIB

#endif // BOOST_DECIMAL_DETAIL_HEX_SCALE_HPP
