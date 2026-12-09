#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <format>
#include <iostream>
#include <vector>

#include "ConstantJerkTrajectory.hpp"

namespace
{

constexpr double kSpeed = 3.0;
constexpr double kJerk = 12.0;
constexpr double kNaturalMaxAcceleration = 6.0;

constexpr int kInputs = 1000000;

// Results are summed and written here, so the compiler cannot drop the measured calls.
double volatile g_sink = 0.0;

// Returns the average time per call over one pass through all inputs, in nanoseconds.
template <typename F>
double nanosecondsPerCall(std::vector<double> const& inputs, F const& f)
{
    double sum = 0.0;
    auto const start = std::chrono::steady_clock::now();
    for (double const input : inputs)
    {
        sum += f(input);
    }
    auto const stop = std::chrono::steady_clock::now();
    g_sink = g_sink + sum;
    return std::chrono::duration<double, std::nano>(stop - start).count() / static_cast<double>(inputs.size());
}

// Inputs evenly spaced in [0, end], generated from a volatile scale so they are not compile-time constants. Clamped
// because the product may round past end, e.g. when -ffast-math reassociates it.
std::vector<double> makeInputs(double end)
{
    double volatile scale = 1.0;
    std::vector<double> inputs(kInputs);
    for (int i = 0; i < kInputs; ++i)
    {
        inputs[i] = std::min(end * scale * (static_cast<double>(i) / (kInputs - 1)), end);
    }
    return inputs;
}

template <uint32_t N>
void measure(char const* name)
{
    double volatile max_acceleration = 0.9 * kNaturalMaxAcceleration;
    cjt::ConstantJerkTrajectory<N> const trajectory(
        {.speed = kSpeed, .max_acceleration = max_acceleration, .jerk = kJerk});
    std::vector<double> const times = makeInputs(trajectory.maxCurvatureTime());

    // Acceleration limits between 0.1 and 1.0 times the natural maximum, so the constructor runs arcsl.
    std::vector<double> limits = makeInputs(0.9 * kNaturalMaxAcceleration);
    for (double& limit : limits)
    {
        limit += 0.1 * kNaturalMaxAcceleration;
    }

    double const construct = nanosecondsPerCall(limits, [](double limit) {
        return cjt::ConstantJerkTrajectory<N>({.speed = kSpeed, .max_acceleration = limit, .jerk = kJerk})
            .maxCurvatureTime();
    });
    double const position = nanosecondsPerCall(times, [&](double t) {
        auto const p = trajectory.position(t);
        return p[0] + p[1];
    });
    double const velocity = nanosecondsPerCall(times, [&](double t) {
        auto const v = trajectory.velocity(t);
        return v[0] + v[1];
    });
    double const acceleration = nanosecondsPerCall(times, [&](double t) {
        auto const a = trajectory.acceleration(t);
        return a[0] + a[1];
    });
    double const jerk = nanosecondsPerCall(times, [&](double t) {
        auto const j = trajectory.jerk(t);
        return j[0] + j[1];
    });

    std::cout << std::format("{:<36} {:>4} {:>11.1f} {:>10.1f} {:>10.1f} {:>13.1f} {:>8.1f}\n", name, N, construct,
                             position, velocity, acceleration, jerk);
}

} // namespace

// Prints the time per call in nanoseconds; there are no assertions, as timings depend on the machine.
TEST(PerformanceTest, EvaluationTimePerCoefficientCount)
{
    std::cout << std::format("{:<36} {:>4} {:>11} {:>10} {:>10} {:>13} {:>8}\n", "coefficient count [ns per call]", "N",
                             "constructor", "position", "velocity", "acceleration", "jerk");
    measure<cjt::kFloatEpsilonCoefficientCount>("kFloatEpsilonCoefficientCount");
    measure<cjt::kRelativeError1e9CoefficientCount>("kRelativeError1e9CoefficientCount");
    measure<cjt::kConvergedCoefficientCount>("kConvergedCoefficientCount");
}
