#pragma once

#include <array>
#include <concepts>
#include <cstdint>
#include <format>
#include <stdexcept>

#include "detail/CJTCoefficients.hpp"
#include "detail/CJTMath.hpp"

namespace cjt
{

// A 2D vector type the trajectory can return: default constructible, with doubles assignable to [0] (x) and [1] (y).
// Indices 0 and 1 must be valid on a default constructed value, so for example std::vector<double> does not work.
template <typename T>
concept Vector2Like = std::default_initializable<T> && requires(T vector, double value) {
    vector[0] = value;
    vector[1] = value;
};

// Smallest number of coefficients for which evaluating position, velocity and acceleration at
// tau = varpi / 2 no longer changes (bitwise) when another coefficient is added.
inline constexpr uint32_t kConvergedCoefficientCount = 30;

// Smallest coefficient counts for which every component of position, velocity and acceleration has a relative error
// below a tolerance (compared to kConvergedCoefficientCount) on 0 < tau <= varpi / 2. The truncation error grows with
// tau, so the bound is attained at varpi / 2, and the acceleration converges slowest. A trajectory that ends earlier
// because of an acceleration limit is more accurate than the bound.
inline constexpr uint32_t kFloatEpsilonCoefficientCount = 15; // relative error < std::numeric_limits<float>::epsilon()
inline constexpr uint32_t kRelativeError1e9CoefficientCount = 18; // relative error < 1e-9

// Parameters of a ConstantJerkTrajectory, meant to be initialized with designated initializers, e.g.
// {.speed = 10.0, .max_acceleration = 2.0, .jerk = 1.0}. All must be positive and finite; a member left out is zero
// and therefore rejected by the constructor.
struct Parameters
{
    double speed;            // constant speed |v| along the whole trajectory
    double max_acceleration; // acceleration limit; the trajectory ends early where |a| reaches it
    double jerk;             // constant jerk magnitude |j|
};

// Planar trajectory with constant speed and constant jerk magnitude (see README). It starts at the origin heading
// along +x with zero acceleration and turns counterclockwise with increasing curvature. The trajectory ends at the
// time of maximum curvature: either where the acceleration limit is reached, or at the natural maximum of the
// curvature, where the acceleration magnitude is sqrt(speed * jerk).
//
// All parameters and times must be finite (no inf or NaN). Everything is constexpr; at compile time the square roots
// use detail::newtonSqrt, so results may differ from a runtime evaluation in the last bits.
template <uint32_t NCoefficients = kConvergedCoefficientCount, Vector2Like TVector = std::array<double, 2>>
struct ConstantJerkTrajectory
{
    constexpr explicit ConstantJerkTrajectory(Parameters const& parameters)
    {
        double const speed = parameters.speed;
        double const max_acceleration = parameters.max_acceleration;
        double const jerk = parameters.jerk;
        requirePositive(speed, "speed");
        requirePositive(max_acceleration, "max_acceleration");
        requirePositive(jerk, "jerk");

        double const time_scale = detail::constexprSqrt(speed / jerk); // T in the README
        m_inverse_time_scale = 1.0 / time_scale;
        m_position_scale = speed * time_scale;
        m_velocity_scale = speed;
        m_acceleration_scale = speed / time_scale;
        m_jerk_scale = jerk;

        double const normalized_max_acceleration = max_acceleration / m_acceleration_scale; // alpha in the README
        double const normalized_end_time = normalized_max_acceleration >= 1.0
                                               ? detail::kHalfLemniscateConstant
                                               : detail::arcsl(normalized_max_acceleration);
        m_max_curvature_time = normalized_end_time * time_scale;
    }

    // Time at which the curvature (and with it the acceleration magnitude) is maximal. This is also the end time
    // of the trajectory.
    constexpr double maxCurvatureTime() const
    {
        return m_max_curvature_time;
    }

    constexpr TVector position(double t) const
    {
        return evaluate<1, 3>(kPositionCoefficients, normalizedTime(t), m_position_scale);
    }

    constexpr TVector velocity(double t) const
    {
        return evaluate<0, 2>(kVelocityCoefficients, normalizedTime(t), m_velocity_scale);
    }

    constexpr TVector acceleration(double t) const
    {
        return evaluate<3, 1>(kAccelerationCoefficients, normalizedTime(t), m_acceleration_scale);
    }

    constexpr TVector jerk(double t) const
    {
        return evaluate<2, 0>(kJerkCoefficients, normalizedTime(t), m_jerk_scale);
    }

private:
    static constexpr detail::Coefficients<NCoefficients> kPositionCoefficients =
        detail::computePositionCoefficients<NCoefficients>();
    static constexpr detail::Coefficients<NCoefficients> kVelocityCoefficients =
        detail::computeVelocityCoefficients<NCoefficients>();
    static constexpr detail::Coefficients<NCoefficients> kAccelerationCoefficients =
        detail::computeAccelerationCoefficients<NCoefficients>();
    static constexpr detail::Coefficients<NCoefficients> kJerkCoefficients =
        detail::computeJerkCoefficients<NCoefficients>();

    static constexpr void requirePositive(double value, char const* name)
    {
        if (!(value > 0.0))
        {
            throw std::invalid_argument(std::format("{} must be positive", name));
        }
    }

    // Maps t to the normalized time tau of the power series and checks that t lies within [0, maxCurvatureTime()].
    constexpr double normalizedTime(double t) const
    {
        if (t < 0.0 || t > m_max_curvature_time)
        {
            throw std::out_of_range(std::format("time {} is outside of [0, {}]", t, m_max_curvature_time));
        }
        return t * m_inverse_time_scale;
    }

    // The power offsets follow from the symmetry of the series, see detail::computeVelocityCoefficients.
    template <uint32_t XPowerOffset, uint32_t YPowerOffset>
    static constexpr TVector evaluate(detail::Coefficients<NCoefficients> const& coefficients, double tau, double scale)
    {
        TVector result{};
        result[0] = scale * detail::evaluateSeries<XPowerOffset>(coefficients.x_coefficients, tau);
        result[1] = scale * detail::evaluateSeries<YPowerOffset>(coefficients.y_coefficients, tau);
        return result;
    }

    double m_inverse_time_scale{};
    double m_position_scale{};
    double m_velocity_scale{};
    double m_acceleration_scale{};
    double m_jerk_scale{};
    double m_max_curvature_time{};
};

} // namespace cjt
