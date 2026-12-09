#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace cjt::detail
{

// Half the lemniscate constant: the normalized time of maximum curvature, sl(varpi / 2) = 1.
inline constexpr double kHalfLemniscateConstant = 1.3110287771460599052324197949455597068;

constexpr double constexprAbs(double x)
{
    return x < 0.0 ? -x : x;
}

// Square root by Newton's iteration, usable in constant evaluation. Requires a finite x >= 0. The initial guess
// halves the exponent; after the first step the iterates lie above the root and decrease, so the iteration stops
// once they no longer do. The result is within 1 ulp of std::sqrt (not always correctly rounded).
constexpr double newtonSqrt(double x)
{
    if (x == 0.0)
    {
        return x;
    }
    double const guess = std::bit_cast<double>((std::bit_cast<uint64_t>(x) >> 1) + (uint64_t{1023} << 51));
    double current = 0.5 * (guess + x / guess);
    for (;;)
    {
        double const next = 0.5 * (current + x / current);
        if (!(next < current))
        {
            return current;
        }
        current = next;
    }
}

constexpr double constexprSqrt(double x)
{
    if consteval
    {
        return newtonSqrt(x);
    }
    else
    {
        return std::sqrt(x);
    }
}

// Carlson's symmetric elliptic integral of the first kind R_F(x, y, z) for x, y, z >= 0 (at most one zero),
// computed with the duplication theorem and a fifth-order series. The series error is of order r^6 for a
// relative spread r of the arguments, so stopping at r < 1e-3 is accurate to double precision.
constexpr double carlsonRF(double x, double y, double z)
{
    constexpr double kTolerance = 1e-3;
    for (;;)
    {
        double const mean = (x + y + z) / 3.0;
        double const dx = 1.0 - x / mean;
        double const dy = 1.0 - y / mean;
        double const dz = 1.0 - z / mean;
        if (std::max({constexprAbs(dx), constexprAbs(dy), constexprAbs(dz)}) < kTolerance)
        {
            double const e2 = dx * dy - dz * dz;
            double const e3 = dx * dy * dz;
            return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0) / constexprSqrt(mean);
        }
        double const lambda = constexprSqrt(x * y) + constexprSqrt(y * z) + constexprSqrt(z * x);
        x = (x + lambda) / 4.0;
        y = (y + lambda) / 4.0;
        z = (z + lambda) / 4.0;
    }
}

// Inverse lemniscatic sine for 0 <= s <= 1: arcsl(s) = integral_0^s dt / sqrt(1 - t^4) = s * R_F(1 - s^2, 1 + s^2, 1).
constexpr double arcsl(double s)
{
    return s * carlsonRF((1.0 - s) * (1.0 + s), 1.0 + s * s, 1.0);
}

} // namespace cjt::detail
