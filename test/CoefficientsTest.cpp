#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

#include "ConstantJerkTrajectory.hpp"
#include "detail/Coefficients.hpp"
#include "detail/Math.hpp"

// These tests check the implementation details directly.
using namespace cjt;
using namespace cjt::detail;

namespace
{

struct Vec2
{
    double x;
    double y;
};

struct State
{
    Vec2 position;
    Vec2 velocity;
    Vec2 acceleration;
    Vec2 jerk;
};

double norm(Vec2 v)
{
    return std::hypot(v.x, v.y);
}

template <uint32_t XPowerOffset, uint32_t YPowerOffset, uint32_t N>
Vec2 evaluate(Coefficients<N> const& coefficients, double tau)
{
    return {evaluateSeries<XPowerOffset>(coefficients.x_coefficients, tau),
            evaluateSeries<YPowerOffset>(coefficients.y_coefficients, tau)};
}

// Normalized trajectory (speed 1, jerk magnitude 1) at normalized time tau. The power offsets follow from the
// symmetry of the series: x only contains powers tau^(4m), y only tau^(4m + 2) in the velocity.
template <uint32_t N>
State evaluateState(double tau)
{
    return {
        evaluate<1, 3>(computePositionCoefficients<N>(), tau), evaluate<0, 2>(computeVelocityCoefficients<N>(), tau),
        evaluate<3, 1>(computeAccelerationCoefficients<N>(), tau), evaluate<2, 0>(computeJerkCoefficients<N>(), tau)};
}

void expectBitwiseEqual(Vec2 a, Vec2 b)
{
    EXPECT_EQ(a.x, b.x);
    EXPECT_EQ(a.y, b.y);
}

bool bitwiseEqual(Vec2 a, Vec2 b)
{
    return a.x == b.x && a.y == b.y;
}

constexpr int kSamples = 100;

double sampleTau(int i)
{
    return kHalfLemniscateConstant * i / kSamples;
}

Vec2 evaluatePosition(double tau)
{
    static Coefficients<kConvergedCoefficientCount> const coefficients =
        computePositionCoefficients<kConvergedCoefficientCount>();
    return evaluate<1, 3>(coefficients, tau);
}

// Fourth-order central difference for the first derivative.
Vec2 differentiateOnce(double tau, double h)
{
    Vec2 const p2 = evaluatePosition(tau + 2.0 * h);
    Vec2 const p1 = evaluatePosition(tau + h);
    Vec2 const m1 = evaluatePosition(tau - h);
    Vec2 const m2 = evaluatePosition(tau - 2.0 * h);
    double const denominator = 12.0 * h;
    return {(-p2.x + 8.0 * p1.x - 8.0 * m1.x + m2.x) / denominator,
            (-p2.y + 8.0 * p1.y - 8.0 * m1.y + m2.y) / denominator};
}

// Fourth-order central difference for the third derivative.
Vec2 differentiateThrice(double tau, double h)
{
    Vec2 const p3 = evaluatePosition(tau + 3.0 * h);
    Vec2 const p2 = evaluatePosition(tau + 2.0 * h);
    Vec2 const p1 = evaluatePosition(tau + h);
    Vec2 const m1 = evaluatePosition(tau - h);
    Vec2 const m2 = evaluatePosition(tau - 2.0 * h);
    Vec2 const m3 = evaluatePosition(tau - 3.0 * h);
    double const denominator = 8.0 * h * h * h;
    return {(-p3.x + 8.0 * p2.x - 13.0 * p1.x + 13.0 * m1.x - 8.0 * m2.x + m3.x) / denominator,
            (-p3.y + 8.0 * p2.y - 13.0 * p1.y + 13.0 * m1.y - 8.0 * m2.y + m3.y) / denominator};
}

double relativeError(Vec2 value, Vec2 reference)
{
    return std::max(std::abs(value.x - reference.x) / std::abs(reference.x),
                    std::abs(value.y - reference.y) / std::abs(reference.y));
}

// Largest relative error of any component of position, velocity and acceleration on 0 < tau <= varpi / 2, compared
// to the converged series.
template <uint32_t N>
double maxRelativeError()
{
    double result = 0.0;
    for (int i = 1; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        State const state = evaluateState<N>(tau);
        State const reference = evaluateState<kConvergedCoefficientCount>(tau);
        result = std::max({result, relativeError(state.position, reference.position),
                           relativeError(state.velocity, reference.velocity),
                           relativeError(state.acceleration, reference.acceleration)});
    }
    return result;
}

} // namespace

TEST(CoefficientsTest, InitialConditions)
{
    State const state = evaluateState<kConvergedCoefficientCount>(0.0);

    EXPECT_EQ(state.position.x, 0.0);
    EXPECT_EQ(state.position.y, 0.0);
    EXPECT_EQ(state.velocity.x, 1.0);
    EXPECT_EQ(state.velocity.y, 0.0);
    EXPECT_EQ(state.acceleration.x, 0.0);
    EXPECT_EQ(state.acceleration.y, 0.0);
    EXPECT_EQ(state.jerk.x, 0.0);
    EXPECT_EQ(state.jerk.y, 1.0);
}

TEST(CoefficientsTest, SpeedIsConstant)
{
    for (int i = 0; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        SCOPED_TRACE(testing::Message() << "tau = " << tau);

        EXPECT_NEAR(norm(evaluateState<kConvergedCoefficientCount>(tau).velocity), 1.0, 1e-15);
    }
}

TEST(CoefficientsTest, JerkMagnitudeIsConstant)
{
    for (int i = 0; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        SCOPED_TRACE(testing::Message() << "tau = " << tau);

        EXPECT_NEAR(norm(evaluateState<kConvergedCoefficientCount>(tau).jerk), 1.0, 1e-14);
    }
}

// Differentiates the evaluated position curve numerically, independent of the velocity and jerk coefficients.
// The step sizes balance truncation error (~h^4) against rounding error (~eps / h^k for the k-th derivative).
TEST(CoefficientsTest, NumericalDerivativesOfPositionHaveConstantSpeedAndJerk)
{
    constexpr double kSpeedStep = 1e-3;
    constexpr double kJerkStep = 5e-3;

    for (int i = 0; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        SCOPED_TRACE(testing::Message() << "tau = " << tau);

        EXPECT_NEAR(norm(differentiateOnce(tau, kSpeedStep)), 1.0, 1e-11);
        EXPECT_NEAR(norm(differentiateThrice(tau, kJerkStep)), 1.0, 1e-6);
    }
}

TEST(CoefficientsTest, AccelerationIsPerpendicularToVelocity)
{
    for (int i = 0; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        SCOPED_TRACE(testing::Message() << "tau = " << tau);

        State const state = evaluateState<kConvergedCoefficientCount>(tau);
        EXPECT_NEAR(state.velocity.x * state.acceleration.x + state.velocity.y * state.acceleration.y, 0.0, 1e-15);
    }
}

TEST(CoefficientsTest, AccelerationIncreasesUpToMaximumCurvature)
{
    double previous = 0.0;
    for (int i = 1; i <= kSamples; ++i)
    {
        double const tau = sampleTau(i);
        SCOPED_TRACE(testing::Message() << "tau = " << tau);

        double const acceleration = norm(evaluateState<kConvergedCoefficientCount>(tau).acceleration);
        EXPECT_GT(acceleration, previous);
        previous = acceleration;
    }
}

// Closed-form values at tau = varpi / 2, where sl = 1 and cl = 0 (see README, "Analytical solution").
TEST(CoefficientsTest, MaximumCurvatureMatchesAnalyticalSolution)
{
    State const state = evaluateState<kConvergedCoefficientCount>(kHalfLemniscateConstant);

    double const half_pi = std::numbers::pi / 2.0;
    double const arsinh_one = std::asinh(1.0);
    EXPECT_NEAR(state.position.x, 0.5 * (half_pi + arsinh_one), 1e-15);
    EXPECT_NEAR(state.position.y, 0.5 * (half_pi - arsinh_one), 1e-15);

    // Heading pi/4
    EXPECT_NEAR(state.velocity.x, std::numbers::sqrt2 / 2.0, 1e-15);
    EXPECT_NEAR(state.velocity.y, std::numbers::sqrt2 / 2.0, 1e-15);

    // |a| = sl(varpi / 2) = 1, pointing along the normal (-sin, cos) of the heading
    EXPECT_NEAR(state.acceleration.x, -std::numbers::sqrt2 / 2.0, 1e-15);
    EXPECT_NEAR(state.acceleration.y, std::numbers::sqrt2 / 2.0, 1e-15);

    // kappa' = 0, so the jerk is purely tangential: -kappa^2 * t. The jerk components are limited to ~2e-14 by
    // rounding errors in the high-order coefficients, which the jerk weights with factors ~(4m)^2.
    EXPECT_NEAR(state.jerk.x, -std::numbers::sqrt2 / 2.0, 3e-14);
    EXPECT_NEAR(state.jerk.y, -std::numbers::sqrt2 / 2.0, 3e-14);
}

// Position, velocity and acceleration at maximum curvature are converged to the last bit with
// kConvergedCoefficientCount, and stay unchanged when more coefficients are added. The jerk is excluded from the
// bitwise comparison: the recursion amplifies rounding errors (coefficient m has a relative error of roughly
// 3^m * 1e-16), and the jerk weights the high-order coefficients with factors ~(4m)^2, so its components keep
// drifting by a few 1e-15 instead of settling.
TEST(CoefficientsTest, ConvergedAtMaximumCurvature)
{
    State const converged = evaluateState<kConvergedCoefficientCount>(kHalfLemniscateConstant);

    [&]<uint32_t... Extra>(std::integer_sequence<uint32_t, Extra...>) {
        (
            [&] {
                SCOPED_TRACE(testing::Message() << "N = " << kConvergedCoefficientCount + 1 + Extra);
                State const more = evaluateState<kConvergedCoefficientCount + 1 + Extra>(kHalfLemniscateConstant);
                expectBitwiseEqual(converged.position, more.position);
                expectBitwiseEqual(converged.velocity, more.velocity);
                expectBitwiseEqual(converged.acceleration, more.acceleration);
                EXPECT_NEAR(converged.jerk.x, more.jerk.x, 1e-14);
                EXPECT_NEAR(converged.jerk.y, more.jerk.y, 1e-14);
            }(),
            ...);
    }(std::make_integer_sequence<uint32_t, 10>{});
}

TEST(CoefficientsTest, NotConvergedWithOneCoefficientLess)
{
    State const fewer = evaluateState<kConvergedCoefficientCount - 1>(kHalfLemniscateConstant);
    State const converged = evaluateState<kConvergedCoefficientCount>(kHalfLemniscateConstant);

    EXPECT_FALSE(bitwiseEqual(fewer.position, converged.position) && bitwiseEqual(fewer.velocity, converged.velocity) &&
                 bitwiseEqual(fewer.acceleration, converged.acceleration));
}

TEST(CoefficientsTest, FloatEpsilonCoefficientCount)
{
    constexpr double kTolerance = std::numeric_limits<float>::epsilon();
    EXPECT_LT(maxRelativeError<kFloatEpsilonCoefficientCount>(), kTolerance);
    EXPECT_GE(maxRelativeError<kFloatEpsilonCoefficientCount - 1>(), kTolerance);
}

TEST(CoefficientsTest, RelativeError1e9CoefficientCount)
{
    constexpr double kTolerance = 1e-9;
    EXPECT_LT(maxRelativeError<kRelativeError1e9CoefficientCount>(), kTolerance);
    EXPECT_GE(maxRelativeError<kRelativeError1e9CoefficientCount - 1>(), kTolerance);
}
