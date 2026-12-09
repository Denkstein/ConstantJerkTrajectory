#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace cjt::detail
{

template <uint32_t NCoefficients>
struct Coefficients
{
    std::array<double, NCoefficients> x_coefficients;
    std::array<double, NCoefficients> y_coefficients;
};

// Evaluates sum_m c[m] * tau^(4m + PowerOffset) using Horner's scheme in tau^4.
template <uint32_t PowerOffset, std::size_t N>
constexpr double evaluateSeries(std::array<double, N> const& coefficients, double tau)
{
    double const tau4 = tau * tau * tau * tau;
    double sum = 0.0;
    for (std::size_t m = N; m-- > 0;)
    {
        sum = sum * tau4 + coefficients[m];
    }
    for (uint32_t i = 0; i < PowerOffset; ++i)
    {
        sum *= tau;
    }
    return sum;
}

template <uint32_t N>
constexpr Coefficients<N> computeVelocityCoefficients()
{
    Coefficients<N> result{};

    result.x_coefficients[0] = 1.0; // v_x(0)          = 1
    result.y_coefficients[0] = 0.5; // \ddot v_y(0)/2! = 1/2

    for (uint32_t m = 1; m < N; ++m)
    {
        // ---- X_m ----
        double sx = 0.0;
        for (uint32_t j = 1; j <= m - 1; ++j)
        {
            sx += result.x_coefficients[j] * result.x_coefficients[m - j];
        }
        double sy = 0.0;
        for (uint32_t j = 0; j <= m - 1; ++j)
        {
            sy += result.y_coefficients[j] * result.y_coefficients[m - 1 - j];
        }
        result.x_coefficients[m] = -0.5 * (sx + sy);

        // ---- Y_m  (uses the just-computed X[m]) ----
        double s1 = 0.0;
        for (uint32_t i = 0; i <= m - 1; ++i)
        {
            double coeff = 16.0 * (i + 1) * (4 * i + 3) * (m - i) * (4 * (m - i) - 1);
            s1 += coeff * result.x_coefficients[i + 1] * result.x_coefficients[m - i];
        }

        double s2 = 0.0;
        for (uint32_t i = 1; i <= m - 1; ++i)
        {
            double coeff = (4 * i + 2) * (4 * i + 1) * (4 * (m - i) + 2) * (4 * (m - i) + 1);
            s2 += coeff * result.y_coefficients[i] * result.y_coefficients[m - i];
        }

        double Sn = -(s1 + s2);
        double n = 4 * m + 2;
        result.y_coefficients[m] = Sn / (2.0 * n * (n - 1));
    }

    return result;
}

template <uint32_t N>
constexpr Coefficients<N> computePositionCoefficients()
{
    Coefficients<N> pos_coefficients = computeVelocityCoefficients<N>();

    for (uint32_t m = 0; m < N; ++m)
    {
        pos_coefficients.x_coefficients[m] /= (4 * m + 1);
        pos_coefficients.y_coefficients[m] /= (4 * m + 3);
    }
    return pos_coefficients;
}

template <uint32_t N>
constexpr Coefficients<N> computeAccelerationCoefficients()
{
    Coefficients<N + 1> vel_coefficients = computeVelocityCoefficients<N + 1>();

    Coefficients<N> acc_coefficients{};

    for (uint32_t m = 0; m < N; ++m)
    {
        acc_coefficients.x_coefficients[m] = vel_coefficients.x_coefficients[m + 1] * (4 * m + 4);
        acc_coefficients.y_coefficients[m] = vel_coefficients.y_coefficients[m] * (4 * m + 2);
    }
    return acc_coefficients;
}

template <uint32_t N>
constexpr Coefficients<N> computeJerkCoefficients()
{
    Coefficients<N> jerk_coefficients = computeAccelerationCoefficients<N>();

    for (uint32_t m = 0; m < N; ++m)
    {
        jerk_coefficients.x_coefficients[m] *= (4 * m + 3);
        jerk_coefficients.y_coefficients[m] *= (4 * m + 1);
    }
    return jerk_coefficients;
}

} // namespace cjt::detail
