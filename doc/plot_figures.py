"""Draws the README figures as SVG from doc/figure_data.json (see generate_figure_data.cpp).

Uses only the Python standard library. The SVGs switch to dark colors with prefers-color-scheme.
"""

import json
import math
from pathlib import Path

DOC = Path(__file__).parent
DATA = json.loads((DOC / "figure_data.json").read_text())

STYLE = """
<style>
  svg { --surface: #fcfcfb; --text-primary: #0b0b0b; --text-secondary: #52514e; --muted: #898781;
        --grid: #e1e0d9; --baseline: #c3c2b7; --series-1: #2a78d6; --series-2: #eb6834; }
  @media (prefers-color-scheme: dark) {
    svg { --surface: #1a1a19; --text-primary: #ffffff; --text-secondary: #c3c2b7; --muted: #898781;
          --grid: #2c2c2a; --baseline: #383835; --series-1: #3987e5; --series-2: #d95926; }
  }
  text { font-family: system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; fill: var(--text-secondary); font-size: 13px; }
  .title { fill: var(--text-primary); font-size: 15px; font-weight: 600; }
  .axis-label { fill: var(--muted); font-size: 12px; }
  .grid { stroke: var(--grid); stroke-width: 1; }
  .baseline { stroke: var(--baseline); stroke-width: 1; fill: none; }
  .line { fill: none; stroke-width: 2; stroke-linecap: round; stroke-linejoin: round; }
  .straight { stroke: var(--muted); }
  .transition { stroke: var(--series-1); stroke-width: 3; }
  .circle { stroke: var(--series-2); }
  .continuation { stroke: var(--muted); }
  .dot { stroke: var(--surface); stroke-width: 2; }
  .dot-transition { fill: var(--series-1); }
  .dot-hollow { fill: var(--surface); stroke: var(--text-secondary); stroke-width: 2; }
  .dot-filled { fill: var(--text-secondary); }
  .leader { stroke: var(--muted); stroke-width: 1; fill: none; }
  .arrow { stroke: var(--text-secondary); stroke-width: 1.5; fill: none; }
  .arrow-head { fill: var(--text-secondary); }
  .path { stroke: var(--text-secondary); stroke-width: 2; }
  .magnitude-velocity { stroke: var(--series-1); stroke-width: 3; }
  .magnitude-jerk { stroke: var(--series-2); stroke-width: 3; }
  .component { stroke: var(--muted); stroke-width: 1.5; }
  .component-y { stroke-dasharray: 6 4; }
  .limit { stroke: var(--muted); stroke-width: 1; stroke-dasharray: 2 3; fill: none; }
  .curve-constant-jerk { stroke: var(--series-1); stroke-width: 3; }
  .curve-clothoid { stroke: var(--series-2); }
  .dot-constant-jerk { fill: var(--series-1); }
  .dot-clothoid { fill: var(--series-2); }
</style>
"""


class Panel:
    """Maps data coordinates to SVG pixels with equal scaling on both axes."""

    def __init__(self, left, top, scale, x_range, y_range):
        self.left, self.top, self.scale = left, top, scale
        self.x0, self.x1 = x_range
        self.y0, self.y1 = y_range
        self.width = (self.x1 - self.x0) * scale
        self.height = (self.y1 - self.y0) * scale

    def px(self, x, y):
        return self.left + (x - self.x0) * self.scale, self.top + (self.y1 - y) * self.scale

    def polyline(self, points, cls):
        coords = " ".join("{:.1f},{:.1f}".format(*self.px(x, y)) for x, y in points)
        return f'<polyline class="line {cls}" points="{coords}"/>'

    def grid(self, step=1.0):
        parts = []
        x = math.ceil(self.x0 / step) * step
        while x <= self.x1 + 1e-9:
            (sx, _), (_, sy0), (_, sy1) = self.px(x, 0), self.px(x, self.y0), self.px(x, self.y1)
            parts.append(f'<line class="grid" x1="{sx:.1f}" y1="{sy0:.1f}" x2="{sx:.1f}" y2="{sy1:.1f}"/>')
            parts.append(f'<text class="axis-label" x="{sx:.1f}" y="{sy0 + 16:.1f}" text-anchor="middle">{x:g}</text>')
            x += step
        y = math.ceil(self.y0 / step) * step
        while y <= self.y1 + 1e-9:
            (sx0, sy), (sx1, _) = self.px(self.x0, y), self.px(self.x1, y)
            parts.append(f'<line class="grid" x1="{sx0:.1f}" y1="{sy:.1f}" x2="{sx1:.1f}" y2="{sy:.1f}"/>')
            parts.append(f'<text class="axis-label" x="{sx0 - 6:.1f}" y="{sy + 4:.1f}" text-anchor="end">{y:g}</text>')
            y += step
        return "\n".join(parts)

    def dot(self, x, y, cls, r=5):
        sx, sy = self.px(x, y)
        return f'<circle class="dot {cls}" cx="{sx:.1f}" cy="{sy:.1f}" r="{r}"/>'

    def label(self, x, y, text, dx=0, dy=0, anchor="start", cls=""):
        sx, sy = self.px(x, y)
        return f'<text class="{cls}" x="{sx + dx:.1f}" y="{sy + dy:.1f}" text-anchor="{anchor}">{text}</text>'

    def leader(self, x, y, dx, dy):
        sx, sy = self.px(x, y)
        return f'<line class="leader" x1="{sx:.1f}" y1="{sy:.1f}" x2="{sx + dx:.1f}" y2="{sy + dy:.1f}"/>'


def arrow(panel, x, y, dx, dy, cls="arrow", head_cls="arrow-head"):
    """Arrow from (x, y) to (x + dx, y + dy) in data coordinates, with a 9 px head."""
    (sx, sy), (ex, ey) = panel.px(x, y), panel.px(x + dx, y + dy)
    angle = math.atan2(ey - sy, ex - sx)
    head = [(ex, ey), (ex - 9 * math.cos(angle - 0.4), ey - 9 * math.sin(angle - 0.4)),
            (ex - 9 * math.cos(angle + 0.4), ey - 9 * math.sin(angle + 0.4))]
    bx, by = ex - 7 * math.cos(angle), ey - 7 * math.sin(angle)
    return (f'<line class="{cls}" x1="{sx:.1f}" y1="{sy:.1f}" x2="{bx:.1f}" y2="{by:.1f}"/>\n'
            f'<polygon class="{head_cls}" points="' + " ".join(f"{hx:.1f},{hy:.1f}" for hx, hy in head) + '"/>')


class TimePlot:
    """Maps (time, value) to SVG pixels, with independent scales on the two axes."""

    def __init__(self, left, top, width, height, t_range, y_range):
        self.left, self.top, self.width, self.height = left, top, width, height
        self.t0, self.t1 = t_range
        self.y0, self.y1 = y_range

    def px(self, t, y):
        return (self.left + (t - self.t0) / (self.t1 - self.t0) * self.width,
                self.top + (self.y1 - y) / (self.y1 - self.y0) * self.height)

    def polyline(self, points, cls):
        coords = " ".join("{:.1f},{:.1f}".format(*self.px(t, y)) for t, y in points)
        return f'<polyline class="line {cls}" points="{coords}"/>'

    def axes(self, t_ticks, y_ticks):
        parts = []
        for t in t_ticks:
            (sx, sy0), (_, sy1) = self.px(t, self.y0), self.px(t, self.y1)
            parts.append(f'<line class="grid" x1="{sx:.1f}" y1="{sy0:.1f}" x2="{sx:.1f}" y2="{sy1:.1f}"/>')
            parts.append(f'<text class="axis-label" x="{sx:.1f}" y="{sy0 + 16:.1f}" text-anchor="middle">{t:g}</text>')
        for y in y_ticks:
            (sx0, sy), (sx1, _) = self.px(self.t0, y), self.px(self.t1, y)
            cls = "baseline" if y == 0 else "grid"
            parts.append(f'<line class="{cls}" x1="{sx0:.1f}" y1="{sy:.1f}" x2="{sx1:.1f}" y2="{sy:.1f}"/>')
            parts.append(f'<text class="axis-label" x="{sx0 - 6:.1f}" y="{sy + 4:.1f}" text-anchor="end">{y:g}</text>')
        return "\n".join(parts)

    def label(self, t, y, text, dx=0, dy=0, anchor="start"):
        sx, sy = self.px(t, y)
        return f'<text x="{sx + dx:.1f}" y="{sy + dy:.1f}" text-anchor="{anchor}">{text}</text>'

    def dot(self, t, y, cls, r=5):
        sx, sy = self.px(t, y)
        return f'<circle class="dot {cls}" cx="{sx:.1f}" cy="{sy:.1f}" r="{r}"/>'


def subscript(symbol, index):
    return f'{symbol}<tspan dy="4" font-size="10">{index}</tspan>'


def circle_points(center, radius, start_angle, sweep, n=300):
    return [(center[0] + radius * math.cos(start_angle + sweep * i / n),
             center[1] + radius * math.sin(start_angle + sweep * i / n)) for i in range(n + 1)]


def svg(width, height, title, description, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">\n'
            f'<title id="title">{title}</title>\n<desc id="desc">{description}</desc>\n{STYLE}\n'
            f'<rect width="{width}" height="{height}" fill="var(--surface)"/>\n{body}\n</svg>\n')


def legend(items, x, y):
    """items: list of (kind, css class, text); kind is 'line' or 'dot'."""
    parts = []
    for kind, cls, text in items:
        if kind == "line":
            parts.append(f'<line class="line {cls}" x1="{x}" y1="{y}" x2="{x + 24}" y2="{y}"/>')
        else:
            parts.append(f'<circle class="dot {cls}" cx="{x + 12}" cy="{y}" r="5"/>')
        parts.append(f'<text x="{x + 32}" y="{y + 4}">{text}</text>')
        x += 32 + 7.2 * len(text) + 28
    return "\n".join(parts)


def transition_panel(panel, case, heading_label, end_label, radius_label):
    parts = [panel.grid()]
    end, center, radius = case["end"], case["center"], case["radius"]

    # Whole circle as a hairline, then the travelled part until the heading has turned by 180 degrees
    parts.append(panel.polyline(circle_points(center, radius, 0.0, 2.0 * math.pi), "baseline"))
    start_angle = math.atan2(end[1] - center[1], end[0] - center[0])
    parts.append(panel.polyline(circle_points(center, radius, start_angle, math.pi - case["heading"]), "circle"))
    parts.append(panel.polyline([(panel.x0, 0.0), (0.0, 0.0)], "straight"))
    parts.append(panel.polyline(case["path"], "transition"))
    parts.append(panel.dot(0.0, 0.0, "dot-transition"))
    parts.append(panel.dot(*end, "dot-transition"))
    parts.append(f'<text class="axis-label" x="{panel.px(*center)[0]:.1f}" y="{panel.px(*center)[1] + 4:.1f}" '
                 f'text-anchor="middle">+</text>')

    parts.append(panel.label(-0.8, 0.0, "straight", dy=-10, anchor="middle"))
    parts.append(panel.label(0.0, 0.0, "start", dy=20, anchor="middle"))
    parts.append(panel.leader(*end, 14, 14))
    parts.append(panel.label(*end, end_label, dx=16, dy=26))
    parts.append(panel.label(center[0], center[1], radius_label, dy=20, anchor="middle"))
    parts.append(f'<text class="title" x="{panel.left}" y="{panel.top - 14}">{heading_label}</text>')
    return "\n".join(parts)


def transition_figure():
    scale = 70
    x_range, y_range = (-1.8, 3.0), (-0.4, 3.5)
    left = Panel(52, 84, scale, x_range, y_range)
    right = Panel(52 + left.width + 64, 84, scale, x_range, y_range)
    width = int(right.left + right.width + 24)
    height = int(left.top + left.height + 52)

    full, limited = DATA["full"], DATA["limited"]
    body = [
        legend([("line", "straight", "straight"), ("line", "transition", "constant-jerk trajectory"),
                ("line", "circle", "circle")], 52, 28),
        transition_panel(left, full, "Without acceleration limit", "maximum curvature", "r = 1"),
        transition_panel(right, limited, "With acceleration limit α = 0.6", "acceleration limit reached",
                         "r = 1/α ≈ 1.67"),
        f'<text class="axis-label" x="{width / 2:.0f}" y="{height - 10}" text-anchor="middle">'
        "x and y in units of √(v³/j), speed v and jerk j</text>",
    ]
    description = ("Two panels with the same scale. Left: a straight line along the x axis turns into the "
                   "constant-jerk trajectory at the origin, which reaches maximum curvature at (1.23, 0.34) with "
                   "heading 45 degrees and continues as a circle of radius 1. Right: with an acceleration limit of "
                   "0.6 times the maximum, the transition ends early at (0.61, 0.04) with heading 10.5 degrees and "
                   "continues as a larger circle of radius 1.67.")
    return svg(width, height, "Straight, constant-jerk trajectory and circle", description, "\n".join(body))


def analytic_figure():
    analytic = DATA["analytic"]
    varpi, end_tau, path = analytic["varpi"], analytic["end_tau"], analytic["path"]
    n = len(path) - 1

    def at(tau):
        return path[round(tau / end_tau * n)]

    panel = Panel(52, 100, 70, (-0.4, 6.8), (-0.4, 6.8))
    width = int(panel.left + panel.width + 24)
    height = int(panel.top + panel.height + 52)
    implemented_end = round(varpi / 2 / end_tau * n)

    parts = [
        legend([("line", "transition", "implemented by the library: 0 ≤ τ ≤ ϖ/2"),
                ("line", "continuation", "mirrored copies")], 52, 22),
        legend([("dot", "dot-filled", "maximum curvature"), ("dot", "dot-hollow", "inflection point")], 52, 46),
        panel.grid(),
        panel.polyline([(0, 0), (2 * math.pi, 2 * math.pi)], "baseline"),
        panel.polyline(path[implemented_end:], "continuation"),
        panel.polyline(path[: implemented_end + 1], "transition"),
    ]
    k = 0
    while k * varpi <= end_tau + 1e-9:
        parts.append(panel.dot(*at(k * varpi), "dot-hollow", r=4))
        if (k + 0.5) * varpi < end_tau:
            parts.append(panel.dot(*at((k + 0.5) * varpi), "dot-filled"))
        k += 1
    parts.append(panel.label(math.pi, math.pi, "one period: shift (π, π)", dx=10, dy=24))
    parts.append(f'<text class="title" x="{panel.left}" y="{panel.top - 14}">Full analytical solution, two periods</text>')
    parts.append(f'<text class="axis-label" x="{width / 2:.0f}" y="{height - 10}" text-anchor="middle">'
                 "x and y in units of √(v³/j)</text>")
    description = ("The full analytical position over two periods. The curve is a serpentine along the diagonal: "
                   "its heading swings between 0 and 90 degrees, and each period of length 2 varpi shifts it by "
                   "(pi, pi). The part implemented by the library, from the start to the first maximum of the "
                   "curvature, is highlighted; the rest consists of mirrored copies of it.")
    return svg(width, height, "Full analytical solution of the constant-jerk trajectory", description, "\n".join(parts))


def trajectory_figure():
    full, limited = DATA["full"], DATA["limited"]
    panel = Panel(52, 84, 380, (-0.08, 1.8), (-0.2, 0.62))
    width = int(panel.left + panel.width + 24)
    height = int(panel.top + panel.height + 52)
    arrow_scale = 0.22

    parts = [
        legend([("line", "transition", "constant-jerk trajectory"), ("line", "arrow", "acceleration")], 52, 28),
        panel.grid(step=0.2),
        panel.polyline(full["path"], "transition"),
    ]
    for x, y, ax, ay in DATA["acceleration_samples"]:
        length = math.hypot(ax, ay) * arrow_scale
        if length < 0.02:
            continue
        parts.append(arrow(panel, x, y, ax * arrow_scale, ay * arrow_scale))
    parts += [
        panel.dot(0.0, 0.0, "dot-transition"),
        panel.dot(*limited["end"], "dot-transition"),
        panel.dot(*full["end"], "dot-transition"),
        panel.label(0.0, 0.0, "start", dy=22, anchor="middle"),
        panel.leader(*limited["end"], 0, 22),
        panel.label(*limited["end"], "end with acceleration limit α = 0.6", dy=38, anchor="middle"),
        panel.label(*full["end"], "end without limit:", dx=14, dy=0),
        panel.label(*full["end"], "maximum curvature,", dx=14, dy=17),
        panel.label(*full["end"], "heading 45°", dx=14, dy=34),
        f'<text class="title" x="{panel.left}" y="{panel.top - 14}">The trajectory implemented by the library</text>',
        f'<text class="axis-label" x="{width / 2:.0f}" y="{height - 10}" text-anchor="middle">'
        "x and y in units of √(v³/j); arrows: acceleration, 0.22 units per √(v j)</text>",
    ]
    description = ("The constant-jerk trajectory from the origin, heading along x, to maximum curvature at "
                   "(1.23, 0.34) with heading 45 degrees. Acceleration arrows perpendicular to the path grow from "
                   "zero at the start to their maximum at the end. A trajectory with an acceleration limit of 0.6 "
                   "times the maximum follows the same curve and stops early, at (0.61, 0.04).")
    return svg(width, height, "The constant-jerk trajectory", description, "\n".join(parts))


def kinematics_figure():
    """Overview: the path, and the velocity and jerk components and magnitudes over time."""
    samples = DATA["kinematics"]
    end_time = samples[-1][0]
    width = 790

    shape = Panel(52, 44, 450, (-0.08, 1.5), (-0.08, 0.42))
    n = len(samples) - 1
    parts = [
        f'<text class="title" x="{shape.left}" y="{shape.top - 14}">Path</text>',
        shape.grid(step=0.2),
        shape.polyline([(r[1], r[2]) for r in samples], "path"),
        shape.dot(0.0, 0.0, "dot-filled"),
        shape.dot(*samples[-1][1:3], "dot-filled"),
        shape.label(0.0, 0.0, "start", dy=22, anchor="middle"),
        shape.label(*samples[-1][1:3], "maximum curvature", dx=14, dy=4),
    ]

    plot_top = shape.top + shape.height + 72
    plot_width, plot_height = 290, 190
    y_range, y_ticks = (-1.0, 1.25), [-1, -0.5, 0, 0.5, 1]
    t_ticks = [0, 0.5, 1]
    plots = [
        (TimePlot(52, plot_top, plot_width, plot_height, (0, end_time), y_range), 3, "velocity", "Velocity",
         # (time, component, text, dx, dy, anchor) for the direct labels
         [(0.3, None, "|v| = 1, constant", 0, -10, "start"),
          (0.62, 0, subscript("v", "x"), 0, 20, "middle"),
          (0.95, 1, subscript("v", "y"), -6, -8, "end")]),
        (TimePlot(52 + plot_width + 100, plot_top, plot_width, plot_height, (0, end_time), y_range), 5, "jerk", "Jerk",
         [(0.3, None, "|j| = 1, constant", 0, -10, "start"),
          (0.85, 1, subscript("j", "y"), -8, 4, "end"),
          (0.6, 0, subscript("j", "x"), -10, 12, "end")]),
    ]
    for plot, column, kind, title, labels in plots:
        x_series = [(r[0], r[column]) for r in samples]
        y_series = [(r[0], r[column + 1]) for r in samples]
        magnitude = [(r[0], math.hypot(r[column], r[column + 1])) for r in samples]
        parts += [
            f'<text class="title" x="{plot.left}" y="{plot.top - 14}">{title}</text>',
            plot.axes(t_ticks, y_ticks),
            plot.polyline(x_series, "component"),
            plot.polyline(y_series, "component component-y"),
            plot.polyline(magnitude, f"magnitude-{kind}"),
        ]
        for t, component, text, dx, dy, anchor in labels:
            row = samples[round(t / end_time * n)]
            value = math.hypot(row[column], row[column + 1]) if component is None else row[column + component]
            parts.append(plot.label(row[0], value, text, dx, dy, anchor))
        parts.append(f'<text class="axis-label" x="{plot.left + plot.width / 2:.0f}" y="{plot.top + plot.height + 36:.0f}" '
                     'text-anchor="middle">time t</text>')

    height = int(plot_top + plot_height + 76)
    parts.append(f'<text class="axis-label" x="{width / 2:.0f}" y="{height - 10}" text-anchor="middle">'
                 "Speed v = 1 and jerk j = 1. Components: x solid, y dashed.</text>")
    description = ("Top: the constant-jerk trajectory for speed 1 and jerk 1, from the origin to maximum curvature at "
                   "(1.23, 0.34). Bottom left: velocity components over time; vx falls from 1 to 0.71, vy "
                   "rises from 0 to 0.71, and the magnitude stays at 1. Bottom right: jerk components over time; jx "
                   "falls from 0 to -1 and back to -0.71, jy falls from 1 to -0.71, and the magnitude stays at 1.")
    return svg(width, height, "Constant speed and constant jerk magnitude", description, "\n".join(parts))


# The clothoid for the comparison figure. Like the library's trajectory, it runs at speed 1 until the acceleration
# (= curvature at speed 1) reaches a limit, and it is scaled so that its peak jerk along the way is exactly 1. At unit speed, |a| = kappa and |j| = sqrt(kappa'^2 + kappa^4) (tangential and normal parts).

STEPS = 2000


def from_curvature(end_time, kappa, kappa_rate):
    """Samples [t, x, y, |a|, |j|] of a unit-speed curve given its curvature over time, by the trapezoidal rule."""
    samples, theta, x, y = [], 0.0, 0.0, 0.0
    dt = end_time / STEPS
    for i in range(STEPS + 1):
        t = i * dt
        if i > 0:
            theta_next = theta + 0.5 * dt * (kappa(t - dt) + kappa(t))
            x += 0.5 * dt * (math.cos(theta) + math.cos(theta_next))
            y += 0.5 * dt * (math.sin(theta) + math.sin(theta_next))
            theta = theta_next
        k = kappa(t)
        samples.append([t, x, y, k, math.hypot(kappa_rate(t), k * k)])
    return samples


def clothoid(alpha):
    # kappa = c t, peak jerk at the end: sqrt(c^2 + alpha^4) = 1
    c = math.sqrt(1.0 - alpha ** 4)
    return from_curvature(alpha / c, lambda t: c * t, lambda t: c)


def comparison_figure():
    alpha = DATA["comparison"]["max_acceleration"]
    curves = [  # (css suffix, legend text, samples)
        ("constant-jerk", "constant-jerk trajectory (this library)", DATA["comparison"]["samples"]),
        ("clothoid", "clothoid", clothoid(alpha)),
    ]
    for _, name, samples in curves:
        peak = max(r[4] for r in samples)
        assert abs(peak - 1.0) < 1e-3 and abs(samples[-1][3] - alpha) < 1e-6, (name, peak, samples[-1][3])
    width = 790
    end_time = 1.6

    shape = Panel(52, 80, 440, (-0.06, 1.56), (-0.06, 0.4))
    parts = [
        legend([("line", f"curve-{key}", name) for key, name, _ in curves], 52, 24),
        f'<text class="title" x="{shape.left}" y="{shape.top - 14}">Path</text>',
        shape.grid(step=0.2),
    ]
    for key, _, samples in reversed(curves):
        parts.append(shape.polyline([(r[1], r[2]) for r in samples], f"curve-{key}"))
    for key, _, samples in reversed(curves):
        parts.append(shape.dot(samples[-1][1], samples[-1][2], f"dot-{key}"))
    parts.append(shape.label(0.0, 0.0, "start", dy=22, anchor="middle"))

    plot_top = shape.top + shape.height + 72
    plot_width, plot_height = 290, 190
    t_ticks = [0, 0.5, 1, 1.5]
    for left, column, title, limit, limit_label in ((52, 3, "Acceleration |a|", alpha, f"limit {alpha:g}"),
                                                    (52 + plot_width + 100, 4, "Jerk |j|", 1.0, "limit 1")):
        plot = TimePlot(left, plot_top, plot_width, plot_height, (0, end_time), (0, 1.2))
        parts += [
            f'<text class="title" x="{plot.left}" y="{plot.top - 14}">{title}</text>',
            plot.axes(t_ticks, [0, 0.2, 0.4, 0.6, 0.8, 1]),
            plot.polyline([(0, limit), (end_time, limit)], "limit"),
            plot.label(end_time, limit, limit_label, dy=-6, anchor="end"),
        ]
        for key, _, samples in reversed(curves):
            parts.append(plot.polyline([(r[0], r[column]) for r in samples], f"curve-{key}"))
        for key, _, samples in reversed(curves):
            parts.append(plot.dot(samples[-1][0], samples[-1][column], f"dot-{key}"))
        parts.append(f'<text class="axis-label" x="{plot.left + plot.width / 2:.0f}" '
                     f'y="{plot.top + plot.height + 36:.0f}" text-anchor="middle">time t</text>')

    height = int(plot_top + plot_height + 76)
    parts.append(f'<text class="axis-label" x="{width / 2:.0f}" y="{height - 10}" text-anchor="middle">'
                 f"Speed v = 1, peak jerk 1 for both curves, each ends where |a| reaches {alpha:g} (dots).</text>")
    ends = ", ".join(f"{name} at t = {samples[-1][0]:.2f}" for _, name, samples in curves)
    description = (f"The constant-jerk trajectory and the clothoid at speed 1, each scaled to a peak jerk of 1 and ending "
                   f"where the acceleration reaches {alpha:g}: {ends}. Top: the paths. Bottom left: the acceleration over time. Bottom right: the jerk over time; only the "
                   "constant-jerk trajectory stays at the limit of 1 throughout.")
    return svg(width, height, "Constant-jerk trajectory versus clothoid", description, "\n".join(parts))


(DOC / "kinematics.svg").write_text(kinematics_figure())
(DOC / "transition_comparison.svg").write_text(comparison_figure())
(DOC / "trajectory.svg").write_text(trajectory_figure())
(DOC / "transition_to_circle.svg").write_text(transition_figure())
(DOC / "full_analytical_solution.svg").write_text(analytic_figure())
print("written:", ", ".join(p.name for p in sorted(DOC.glob("*.svg"))))
