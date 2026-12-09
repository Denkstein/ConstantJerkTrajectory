#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "ConstantJerkTrajectory.hpp"

namespace
{

// Non-unit parameters so that every scale factor is exercised: sqrt(speed * jerk) = 6, time scale sqrt(v / j) = 1/2.
constexpr double kSpeed = 3.0;
constexpr double kJerk = 12.0;
constexpr double kNaturalMaxAcceleration = 6.0;
constexpr double kTimeScale = 0.5;

constexpr int kSamples = 100;

using Vec = std::array<double, 2>;

// Sample i of kSamples evenly spaced times in [0, end]. Clamped because the product may round past end, e.g. when
// -ffast-math reassociates it.
double sampleTime(double end, int i)
{
    return std::min(end * (static_cast<double>(i) / kSamples), end);
}

// User-defined vector type that only offers operator[].
struct CustomVector
{
    double values[2]{};

    constexpr double& operator[](std::size_t i)
    {
        return values[i];
    }

    constexpr double operator[](std::size_t i) const
    {
        return values[i];
    }
};

struct NamedMembers
{
    double x;
    double y;
};

double norm(Vec v)
{
    return std::hypot(v[0], v[1]);
}

// Expects value and reference to agree within 4 ulp of the reference's magnitude. A per-component ulp comparison
// would fail near zero crossings, where a component is much smaller than the vector but its rounding error is not.
template <typename V>
void expectNearlyEqual(V const& value, Vec reference)
{
    double const tolerance = 4.0 * std::numeric_limits<double>::epsilon() * norm(reference);
    EXPECT_NEAR(value[0], reference[0], tolerance);
    EXPECT_NEAR(value[1], reference[1], tolerance);
}

// Fourth-order central difference of a vector-valued function.
template <typename F>
Vec differentiate(F const& f, double t, double h)
{
    Vec const p2 = f(t + 2.0 * h);
    Vec const p1 = f(t + h);
    Vec const m1 = f(t - h);
    Vec const m2 = f(t - 2.0 * h);
    double const denominator = 12.0 * h;
    return {(-p2[0] + 8.0 * p1[0] - 8.0 * m1[0] + m2[0]) / denominator,
            (-p2[1] + 8.0 * p1[1] - 8.0 * m1[1] + m2[1]) / denominator};
}

// Reference values from the series sum_n binom(2n, n) x^(4n+1) / (4^n (4n+1)), summed exactly.
constexpr double kArcslHalf = 0.5032094431773309;
constexpr double kArcslNineTenths = 0.9866757046815599;

int64_t ulpDistance(double a, double b)
{
    int64_t const distance = std::bit_cast<int64_t>(a) - std::bit_cast<int64_t>(b);
    return distance < 0 ? -distance : distance;
}

} // namespace

static_assert(cjt::detail::constexprAbs(cjt::detail::arcsl(0.5) - kArcslHalf) < 1e-15);
static_assert(cjt::detail::constexprAbs(cjt::detail::arcsl(0.9) - kArcslNineTenths) < 1e-15);
static_assert(cjt::detail::constexprAbs(cjt::detail::arcsl(1.0) - cjt::detail::kHalfLemniscateConstant) < 1e-15);
static_assert(cjt::detail::newtonSqrt(0.0) == 0.0);
static_assert(cjt::detail::newtonSqrt(4.0) == 2.0);

static_assert(cjt::Vector2Like<std::array<double, 2>>);
static_assert(cjt::Vector2Like<std::array<float, 2>>);
static_assert(cjt::Vector2Like<CustomVector>);
static_assert(!cjt::Vector2Like<double>);
static_assert(!cjt::Vector2Like<NamedMembers>);
static_assert(
    std::is_same_v<
        decltype(cjt::ConstantJerkTrajectory<>({.speed = 1.0, .max_acceleration = 1.0, .jerk = 1.0}).position(0.0)),
        std::array<double, 2>>);

constexpr cjt::ConstantJerkTrajectory<cjt::kConvergedCoefficientCount, CustomVector> kCustomVectorTrajectory(
    {.speed = kSpeed, .max_acceleration = 1.0, .jerk = kJerk});
static_assert(kCustomVectorTrajectory.velocity(0.0)[0] == kSpeed);
static_assert(kCustomVectorTrajectory.jerk(0.0)[1] == kJerk);

// Trajectory evaluated entirely at compile time, with an acceleration limit so that the constructor runs arcsl.
constexpr cjt::ConstantJerkTrajectory<> kCompileTimeTrajectory({.speed = kSpeed,
                                                                .max_acceleration = 0.5 * kNaturalMaxAcceleration,
                                                                .jerk = kJerk});
constexpr double kCompileTimeEndTime = kCompileTimeTrajectory.maxCurvatureTime();

constexpr double squaredNorm(Vec v)
{
    return v[0] * v[0] + v[1] * v[1];
}

static_assert(cjt::detail::constexprAbs(kCompileTimeEndTime - kArcslHalf * kTimeScale) < 1e-15);
static_assert(cjt::detail::constexprAbs(squaredNorm(kCompileTimeTrajectory.velocity(kCompileTimeEndTime)) -
                                        kSpeed * kSpeed) < 1e-14);
static_assert(cjt::detail::constexprAbs(squaredNorm(kCompileTimeTrajectory.acceleration(kCompileTimeEndTime)) -
                                        0.25 * kNaturalMaxAcceleration * kNaturalMaxAcceleration) < 1e-13);
static_assert(cjt::detail::constexprAbs(squaredNorm(kCompileTimeTrajectory.jerk(kCompileTimeEndTime)) - kJerk * kJerk) <
              1e-12);

// An evaluation that throws is not a constant expression, so out-of-range times fail to compile.
template <double T>
constexpr bool kIsConstantPosition =
    requires { typename std::integral_constant<double, kCompileTimeTrajectory.position(T)[0]>; };

static_assert(kIsConstantPosition<0.0>);
static_assert(kIsConstantPosition<kCompileTimeEndTime>);
static_assert(!kIsConstantPosition<-1e-9>);
static_assert(!kIsConstantPosition<2.0 * kCompileTimeEndTime>);

// Each start value is scaled by up to 2, so the largest one is max() / 2 to keep all inputs finite.
TEST(ConstantJerkTrajectoryTest, NewtonSqrtIsWithinOneUlp)
{
    for (double const x : {std::numeric_limits<double>::denorm_min(), 1e-300, 1e-10, 0.3, 1.0, 2.0, 1e10, 1e300,
                           std::numeric_limits<double>::max() / 2.0})
    {
        for (int i = 0; i < 1000; ++i)
        {
            double const value = x * (1.0 + i / 1000.0);
            SCOPED_TRACE(testing::Message() << "x = " << value);

            EXPECT_LE(ulpDistance(cjt::detail::newtonSqrt(value), std::sqrt(value)), 1);
        }
    }
}

TEST(ConstantJerkTrajectoryTest, ConstexprArcslMatchesRuntime)
{
    constexpr double kCompileTimeHalf = cjt::detail::arcsl(0.5);
    constexpr double kCompileTimeOne = cjt::detail::arcsl(1.0);

    // volatile prevents the arguments from being treated as constants
    double volatile half = 0.5;
    double volatile one = 1.0;
    EXPECT_LE(ulpDistance(kCompileTimeHalf, cjt::detail::arcsl(half)), 2);
    EXPECT_LE(ulpDistance(kCompileTimeOne, cjt::detail::arcsl(one)), 2);
}

TEST(ConstantJerkTrajectoryTest, ConstexprEvaluationMatchesRuntime)
{
    // volatile prevents the runtime trajectory from being constant folded
    double volatile max_acceleration = 0.5 * kNaturalMaxAcceleration;
    cjt::ConstantJerkTrajectory<> const trajectory(
        {.speed = kSpeed, .max_acceleration = max_acceleration, .jerk = kJerk});

    EXPECT_NEAR(trajectory.maxCurvatureTime(), kCompileTimeEndTime, 1e-15);

    constexpr double kT = 0.5 * kCompileTimeEndTime;
    constexpr Vec kPosition = kCompileTimeTrajectory.position(kT);
    constexpr Vec kVelocity = kCompileTimeTrajectory.velocity(kT);
    constexpr Vec kAcceleration = kCompileTimeTrajectory.acceleration(kT);
    constexpr Vec kJerkVector = kCompileTimeTrajectory.jerk(kT);
    EXPECT_NEAR(trajectory.position(kT)[0], kPosition[0], 1e-15);
    EXPECT_NEAR(trajectory.position(kT)[1], kPosition[1], 1e-15);
    EXPECT_NEAR(trajectory.velocity(kT)[0], kVelocity[0], 1e-14);
    EXPECT_NEAR(trajectory.velocity(kT)[1], kVelocity[1], 1e-14);
    EXPECT_NEAR(trajectory.acceleration(kT)[0], kAcceleration[0], 1e-14);
    EXPECT_NEAR(trajectory.acceleration(kT)[1], kAcceleration[1], 1e-14);
    EXPECT_NEAR(trajectory.jerk(kT)[0], kJerkVector[0], 1e-13);
    EXPECT_NEAR(trajectory.jerk(kT)[1], kJerkVector[1], 1e-13);
}

TEST(ConstantJerkTrajectoryTest, CustomVectorTypeGivesSameResults)
{
    cjt::ConstantJerkTrajectory<> const reference(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});
    cjt::ConstantJerkTrajectory<cjt::kConvergedCoefficientCount, CustomVector> const custom(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});

    for (int i = 0; i <= kSamples; ++i)
    {
        double const t = sampleTime(reference.maxCurvatureTime(), i);
        SCOPED_TRACE(testing::Message() << "t = " << t);

        // Not bitwise: -ffast-math may reassociate each instantiation differently.
        expectNearlyEqual(custom.position(t), reference.position(t));
        expectNearlyEqual(custom.velocity(t), reference.velocity(t));
        expectNearlyEqual(custom.acceleration(t), reference.acceleration(t));
        expectNearlyEqual(custom.jerk(t), reference.jerk(t));
    }
}

TEST(ConstantJerkTrajectoryTest, RejectsInvalidParameters)
{
    for (double const invalid : {0.0, -0.0, -1.0})
    {
        SCOPED_TRACE(testing::Message() << "invalid = " << invalid);

        EXPECT_THROW(cjt::ConstantJerkTrajectory<>({.speed = invalid, .max_acceleration = 1.0, .jerk = 1.0}),
                     std::invalid_argument);
        EXPECT_THROW(cjt::ConstantJerkTrajectory<>({.speed = 1.0, .max_acceleration = invalid, .jerk = 1.0}),
                     std::invalid_argument);
        EXPECT_THROW(cjt::ConstantJerkTrajectory<>({.speed = 1.0, .max_acceleration = 1.0, .jerk = invalid}),
                     std::invalid_argument);
    }
}

// A member left out of the designated initializer is zero, so it is rejected instead of silently using a default.
// GCC and Clang already warn about the missing member at compile time (-Wmissing-field-initializers, part of -Wextra);
// the warning is silenced here because leaving the members out is the point of the test.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#endif
TEST(ConstantJerkTrajectoryTest, RejectsMissingParameters)
{
    EXPECT_THROW(cjt::ConstantJerkTrajectory<>(cjt::Parameters{.max_acceleration = 1.0, .jerk = 1.0}),
                 std::invalid_argument);
    EXPECT_THROW(cjt::ConstantJerkTrajectory<>(cjt::Parameters{.speed = 1.0, .jerk = 1.0}), std::invalid_argument);
    EXPECT_THROW(cjt::ConstantJerkTrajectory<>(cjt::Parameters{.speed = 1.0, .max_acceleration = 1.0}),
                 std::invalid_argument);
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

TEST(ConstantJerkTrajectoryTest, InitialState)
{
    cjt::ConstantJerkTrajectory<> const trajectory(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});

    EXPECT_EQ(trajectory.position(0.0)[0], 0.0);
    EXPECT_EQ(trajectory.position(0.0)[1], 0.0);
    EXPECT_EQ(trajectory.velocity(0.0)[0], kSpeed);
    EXPECT_EQ(trajectory.velocity(0.0)[1], 0.0);
    EXPECT_EQ(trajectory.acceleration(0.0)[0], 0.0);
    EXPECT_EQ(trajectory.acceleration(0.0)[1], 0.0);
    EXPECT_EQ(trajectory.jerk(0.0)[0], 0.0);
    EXPECT_EQ(trajectory.jerk(0.0)[1], kJerk);
}

TEST(ConstantJerkTrajectoryTest, MaxCurvatureTimeWithoutReachingAccelerationLimit)
{
    for (double const max_acceleration : {kNaturalMaxAcceleration, 2.0 * kNaturalMaxAcceleration})
    {
        SCOPED_TRACE(testing::Message() << "max_acceleration = " << max_acceleration);

        cjt::ConstantJerkTrajectory<> const trajectory(
            {.speed = kSpeed, .max_acceleration = max_acceleration, .jerk = kJerk});
        double const end_time = trajectory.maxCurvatureTime();

        EXPECT_DOUBLE_EQ(end_time, cjt::detail::kHalfLemniscateConstant * kTimeScale);
        EXPECT_NEAR(norm(trajectory.acceleration(end_time)), kNaturalMaxAcceleration, 1e-14 * kNaturalMaxAcceleration);
    }
}

TEST(ConstantJerkTrajectoryTest, MaxCurvatureTimeWithAccelerationLimit)
{
    struct Case
    {
        double alpha;
        double arcsl_alpha;
    };
    for (Case const c : {Case{0.5, kArcslHalf}, Case{0.9, kArcslNineTenths}})
    {
        SCOPED_TRACE(testing::Message() << "alpha = " << c.alpha);

        double const max_acceleration = c.alpha * kNaturalMaxAcceleration;
        cjt::ConstantJerkTrajectory<> const trajectory(
            {.speed = kSpeed, .max_acceleration = max_acceleration, .jerk = kJerk});
        double const end_time = trajectory.maxCurvatureTime();

        EXPECT_NEAR(end_time, c.arcsl_alpha * kTimeScale, 1e-15);
        EXPECT_NEAR(norm(trajectory.acceleration(end_time)), max_acceleration, 1e-14 * max_acceleration);

        // Closed-form position at the transition (README, "State at the transition"), scaled by sqrt(v^3 / j)
        double const position_scale = kSpeed * kTimeScale;
        Vec const position = trajectory.position(end_time);
        EXPECT_NEAR(position[0], position_scale * 0.5 * (std::asin(c.alpha) + std::asinh(c.alpha)), 1e-14);
        EXPECT_NEAR(position[1], position_scale * 0.5 * (std::asin(c.alpha) - std::asinh(c.alpha)), 1e-14);
    }
}

TEST(ConstantJerkTrajectoryTest, SpeedAndJerkMagnitudeAreConstant)
{
    cjt::ConstantJerkTrajectory<> const trajectory(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});

    for (int i = 0; i <= kSamples; ++i)
    {
        double const t = sampleTime(trajectory.maxCurvatureTime(), i);
        SCOPED_TRACE(testing::Message() << "t = " << t);

        EXPECT_NEAR(norm(trajectory.velocity(t)), kSpeed, 1e-15 * kSpeed);
        EXPECT_NEAR(norm(trajectory.jerk(t)), kJerk, 1e-14 * kJerk);
    }
}

// Checks the scale factors between the quantities by differentiating each one numerically.
TEST(ConstantJerkTrajectoryTest, DerivativesAreConsistent)
{
    cjt::ConstantJerkTrajectory<> const trajectory(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});
    double const h = 1e-3 * kTimeScale;
    auto const position = [&](double t) { return trajectory.position(t); };
    auto const velocity = [&](double t) { return trajectory.velocity(t); };
    auto const acceleration = [&](double t) { return trajectory.acceleration(t); };

    // Interior samples only, so that the stencil stays within [0, maxCurvatureTime()]
    for (int i = 1; i < kSamples; ++i)
    {
        double const t = sampleTime(trajectory.maxCurvatureTime(), i);
        SCOPED_TRACE(testing::Message() << "t = " << t);

        Vec const dp = differentiate(position, t, h);
        Vec const dv = differentiate(velocity, t, h);
        Vec const da = differentiate(acceleration, t, h);
        EXPECT_NEAR(dp[0], trajectory.velocity(t)[0], 1e-10 * kSpeed);
        EXPECT_NEAR(dp[1], trajectory.velocity(t)[1], 1e-10 * kSpeed);
        EXPECT_NEAR(dv[0], trajectory.acceleration(t)[0], 1e-10 * kNaturalMaxAcceleration);
        EXPECT_NEAR(dv[1], trajectory.acceleration(t)[1], 1e-10 * kNaturalMaxAcceleration);
        EXPECT_NEAR(da[0], trajectory.jerk(t)[0], 1e-10 * kJerk);
        EXPECT_NEAR(da[1], trajectory.jerk(t)[1], 1e-10 * kJerk);
    }
}

TEST(ConstantJerkTrajectoryTest, EvaluationOutsideTimeRangeThrows)
{
    cjt::ConstantJerkTrajectory<> const trajectory(
        {.speed = kSpeed, .max_acceleration = kNaturalMaxAcceleration, .jerk = kJerk});
    double const end_time = trajectory.maxCurvatureTime();
    // Smallest normal magnitude rather than a subnormal one, which -ffast-math flushes to zero.
    double const before_start = -std::numeric_limits<double>::min();
    // Towards the largest finite value rather than infinity, which is undefined behavior under -ffast-math.
    double const after_end = std::nextafter(end_time, std::numeric_limits<double>::max());

    for (double const t : {before_start, after_end})
    {
        SCOPED_TRACE(testing::Message() << "t = " << t);

        EXPECT_THROW(trajectory.position(t), std::out_of_range);
        EXPECT_THROW(trajectory.velocity(t), std::out_of_range);
        EXPECT_THROW(trajectory.acceleration(t), std::out_of_range);
        EXPECT_THROW(trajectory.jerk(t), std::out_of_range);
    }

    for (double const t : {0.0, end_time})
    {
        SCOPED_TRACE(testing::Message() << "t = " << t);

        EXPECT_NO_THROW(trajectory.position(t));
        EXPECT_NO_THROW(trajectory.velocity(t));
        EXPECT_NO_THROW(trajectory.acceleration(t));
        EXPECT_NO_THROW(trajectory.jerk(t));
    }
}
