// Writes the data for the README figures as JSON to stdout. Build and run from the repository root:
//   g++ -std=c++23 -O2 -Iinc doc/generate_figure_data.cpp -o figure_data && ./figure_data > doc/figure_data.json
//   python3 doc/plot_figures.py
// All values are normalized: speed v = 1 and jerk j = 1, so lengths are in units of sqrt(v^3 / j).

#include <cmath>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "ConstantJerkTrajectory.hpp"

namespace
{

constexpr int kSamples = 400;

struct Point
{
    double x;
    double y;
};

std::string toJson(std::vector<Point> const& points)
{
    std::string json = "[";
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        json += std::format("{}[{:.6f},{:.6f}]", i == 0 ? "" : ",", points[i].x, points[i].y);
    }
    return json + "]";
}

// Transition from the library, ending where the acceleration reaches max_acceleration (or at maximum curvature).
// The following circle has radius v^2 / |a| and its center lies along the acceleration at the end point.
std::string transitionCase(double max_acceleration)
{
    cjt::ConstantJerkTrajectory<> const trajectory(1.0, max_acceleration, 1.0);
    double const end_time = trajectory.maxCurvatureTime();

    std::vector<Point> path;
    for (int i = 0; i <= kSamples; ++i)
    {
        double const t = std::min(end_time * (static_cast<double>(i) / kSamples), end_time);
        auto const p = trajectory.position(t);
        path.push_back({p[0], p[1]});
    }

    auto const end = trajectory.position(end_time);
    auto const velocity = trajectory.velocity(end_time);
    auto const acceleration = trajectory.acceleration(end_time);
    double const a = std::hypot(acceleration[0], acceleration[1]);
    double const radius = 1.0 / a;
    Point const center{end[0] + radius * acceleration[0] / a, end[1] + radius * acceleration[1] / a};

    return std::format(R"({{"max_acceleration":{},"end_time":{:.6f},"path":{},"end":[{:.6f},{:.6f}],)"
                       R"("heading":{:.6f},"radius":{:.6f},"center":[{:.6f},{:.6f}]}})",
                       max_acceleration, end_time, toJson(path), end[0], end[1], std::atan2(velocity[1], velocity[0]),
                       radius, center.x, center.y);
}

// sl and cl by argument halving, a short series, and the doubling formulas
//   sl(2a) = 2 s c / (1 - s^2 c^2),  cl(2a) = (c^2 - s^2) / (1 + s^2 c^2)
void lemniscatic(double tau, double& sl, double& cl)
{
    int halvings = 0;
    double x = tau;
    while (std::abs(x) > 0.05)
    {
        x /= 2.0;
        ++halvings;
    }
    double const x4 = x * x * x * x;
    double s = x * (1.0 + x4 * (-1.0 / 10.0 + x4 * (1.0 / 120.0 - x4 * 11.0 / 15600.0)));
    double c = std::sqrt((1.0 - s * s) / (1.0 + s * s));
    for (int i = 0; i < halvings; ++i)
    {
        double const sc = s * c;
        double const s_next = 2.0 * sc / (1.0 - sc * sc);
        c = (c * c - s * s) / (1.0 + sc * sc);
        s = s_next;
    }
    sl = s;
    cl = c;
}

// Full analytical position (README, "Position"): P_X = (E + arsinh sl) / 2, P_Y = (E - arsinh sl) / 2, where the
// amplitude E is the continuous angle with sin E = sl and cos E = cl sqrt(1 + sl^2).
std::string analyticCase(double end_tau)
{
    constexpr int kAnalyticSamples = 4000;
    std::vector<Point> path;
    double previous_e = 0.0;
    double turns = 0.0;
    double max_difference = 0.0;
    cjt::ConstantJerkTrajectory<> const reference(1.0, 2.0, 1.0);
    for (int i = 0; i <= kAnalyticSamples; ++i)
    {
        double const tau = end_tau * i / kAnalyticSamples;
        double sl = 0.0;
        double cl = 1.0;
        lemniscatic(tau, sl, cl);
        double e = std::atan2(sl, cl * std::sqrt(1.0 + sl * sl)) + 2.0 * std::numbers::pi * turns;
        if (e < previous_e - std::numbers::pi)
        {
            turns += 1.0;
            e += 2.0 * std::numbers::pi;
        }
        previous_e = e;
        double const arsinh = std::asinh(sl);
        Point const p{0.5 * (e + arsinh), 0.5 * (e - arsinh)};
        path.push_back(p);
        if (tau <= reference.maxCurvatureTime())
        {
            auto const r = reference.position(tau);
            max_difference = std::max({max_difference, std::abs(p.x - r[0]), std::abs(p.y - r[1])});
        }
    }
    std::cerr << std::format("analytical vs library on [0, varpi/2]: max difference {:.1e}\n", max_difference);
    return std::format(R"({{"end_tau":{:.6f},"varpi":{:.15f},"path":{}}})", end_tau,
                       2.0 * cjt::detail::kHalfLemniscateConstant, toJson(path));
}

// Position and acceleration at a few evenly spaced times along the curve up to maximum curvature.
std::string accelerationSamples(int count)
{
    cjt::ConstantJerkTrajectory<> const trajectory(1.0, 2.0, 1.0);
    double const end_time = trajectory.maxCurvatureTime();
    std::string json = "[";
    for (int i = 0; i <= count; ++i)
    {
        double const t = std::min(end_time * (static_cast<double>(i) / count), end_time);
        auto const p = trajectory.position(t);
        auto const a = trajectory.acceleration(t);
        json += std::format("{}[{:.6f},{:.6f},{:.6f},{:.6f}]", i == 0 ? "" : ",", p[0], p[1], a[0], a[1]);
    }
    return json + "]";
}

// Time, position, velocity and jerk at evenly spaced times up to maximum curvature: [t, px, py, vx, vy, jx, jy].
std::string kinematicsSamples(int count)
{
    cjt::ConstantJerkTrajectory<> const trajectory(1.0, 2.0, 1.0);
    double const end_time = trajectory.maxCurvatureTime();
    std::string json = "[";
    for (int i = 0; i <= count; ++i)
    {
        double const t = std::min(end_time * (static_cast<double>(i) / count), end_time);
        auto const p = trajectory.position(t);
        auto const v = trajectory.velocity(t);
        auto const j = trajectory.jerk(t);
        json += std::format("{}[{:.6f},{:.6f},{:.6f},{:.6f},{:.6f},{:.6f},{:.6f}]", i == 0 ? "" : ",", t, p[0], p[1],
                            v[0], v[1], j[0], j[1]);
    }
    return json + "]";
}

// The library's trajectory with an acceleration limit, for the comparison with classical transition curves:
// [t, px, py, |a|, |j|] at evenly spaced times up to the end of the transition.
std::string comparisonCase(double max_acceleration, int count)
{
    cjt::ConstantJerkTrajectory<> const trajectory(1.0, max_acceleration, 1.0);
    double const end_time = trajectory.maxCurvatureTime();
    std::string json = std::format(R"({{"max_acceleration":{},"samples":[)", max_acceleration);
    for (int i = 0; i <= count; ++i)
    {
        double const t = std::min(end_time * (static_cast<double>(i) / count), end_time);
        auto const p = trajectory.position(t);
        auto const a = trajectory.acceleration(t);
        auto const j = trajectory.jerk(t);
        json += std::format("{}[{:.6f},{:.6f},{:.6f},{:.6f},{:.6f}]", i == 0 ? "" : ",", t, p[0], p[1],
                            std::hypot(a[0], a[1]), std::hypot(j[0], j[1]));
    }
    return json + "]}";
}

} // namespace

int main()
{
    double const varpi = 2.0 * cjt::detail::kHalfLemniscateConstant;
    std::cout << std::format(R"({{"full":{},"limited":{},"analytic":{},"acceleration_samples":{},"kinematics":{},)"
                             R"("comparison":{}}})",
                             transitionCase(2.0), transitionCase(0.6), analyticCase(4.0 * varpi),
                             accelerationSamples(8), kinematicsSamples(200), comparisonCase(0.9, 200))
              << "\n";
}
