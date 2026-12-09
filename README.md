# ConstantJerkTrajectory

A header-only C++23 library for a planar **transition curve** with **constant speed** and **constant jerk magnitude**. The curve starts going straight and turns into a bend as quickly as a given jerk limit allows.

![Top: the curved path from the start to maximum curvature. Bottom: velocity and jerk components over time, whose magnitudes both stay at 1](doc/kinematics.svg)

The speed $|\mathbf v|$ and the jerk magnitude $|\mathbf j|$ stay constant along the whole curve, while the curvature increases until the maximum heading angle of 45° is reached (an inherent property of the curve).

It ends where the maximum curvature, or optionally a given acceleration limit, is reached, so that a circular arc can follow. Position, velocity, acceleration and jerk can be evaluated at any time along the curve. The library may also be evaluated at compile time via `constexpr`.

## Usage

Simply copy the header files from the inc directory into your project, or alternatively add the repository to your CMake project and link the header-only target:

```cmake
add_subdirectory(ConstantJerkTrajectory)
target_link_libraries(my_target PRIVATE ConstantJerkTrajectory)
```

```cpp
#include "ConstantJerkTrajectory.hpp"

// Speed 10 m/s, acceleration limit 2 m/s^2, jerk 1 m/s^3
cjt::ConstantJerkTrajectory const trajectory({.speed = 10.0, .max_acceleration = 2.0, .jerk = 1.0});

double const end_time = trajectory.maxCurvatureTime(); // end of the transition, here about 2.0 s
std::array<double, 2> const p = trajectory.position(0.5 * end_time);
std::array<double, 2> const v = trajectory.velocity(0.5 * end_time);
std::array<double, 2> const a = trajectory.acceleration(end_time); // magnitude 2 m/s^2 at the end
std::array<double, 2> const j = trajectory.jerk(end_time);
```

- The curve starts at the origin, heading along $+x$ with zero acceleration, and turns counterclockwise (to the left). Rotate and translate the results for other start poses, and mirror $y$ for a right turn.
- It ends at `maxCurvatureTime()`. That is where the acceleration reaches the given limit, or the curve's natural maximum $\sqrt{v\thinspace j}$ if the limit is higher. Evaluating at a time before 0 or after `maxCurvatureTime()` throws `std::out_of_range`.
- The constructor takes a `cjt::Parameters` struct with the members `speed`, `max_acceleration` and `jerk`, best initialized with designated initializers as above. It throws `std::invalid_argument` unless all three are positive, so a member left out (and therefore zero) is rejected too. Parameters and times must be finite.
- Template parameters:
  - The first sets the number of Taylor coefficients:
    - `cjt::kConvergedCoefficientCount` (30, default): adding more changes nothing in double precision.
    - `cjt::kRelativeError1e9CoefficientCount` (18): relative error below $10^{-9}$.
    - `cjt::kFloatEpsilonCoefficientCount` (15): relative error below float epsilon.

    Fewer coefficients are faster: roughly 15, 22 and 46 ns per evaluation at `-O3` on the development machine.
  - The second sets the returned vector type (default `std::array<double, 2>`). Any default-constructible type whose `[0]` and `[1]` accept a `double` works, e.g. `cjt::ConstantJerkTrajectory<cjt::kConvergedCoefficientCount, MyVector>`.

To build and run the tests (googletest is downloaded by CMake):

```sh
cmake --preset default
cmake --build --preset default
ctest --test-dir build
```

## Background: transition curves

### Why not go straight into a circle?

Imagine designing a bend in a road. An intuitively attractive design would be to join a straight with a circular arc. This is because a car driving along a circle at constant speed has a constant sideways (centripetal) acceleration $v^2/r$, which passengers feel as a steady push to the side. So you might do some experiments to see which acceleration still feels comfortable to passengers, and then plug this into the formula along with the design speed of the road to obtain the required curve radius.

Unfortunately this does not work. An easy way to see why is to imagine what happens at the point where the straight meets the circle. Here, the curvature jumps from zero to $1/r$. To follow the road exactly, the driver would have to turn the steering wheel from straight to full lock in an instant, and the sideways acceleration would jump from zero to $v^2/r$ at once. Anyone who has ever sat in a car knows that this would feel very uncomfortable. The reason for this is that real-world objects are not perfectly rigid and sudden changes in acceleration can cause vibrations and high-frequency excitations. That is why in practice, motion planning algorithms typically try to limit not only the acceleration, but also its rate of change. The rate of change of acceleration is called **jerk**, and here it would be infinite.

The fix for designing the bend is a **transition curve** between the straight and the circle. Its curvature grows gradually over time. Transition curves are standard in road and railway design. They are also used in robotics and CNC machining, wherever a tool or vehicle has to change direction smoothly at speed.

### Classical transition curves

There exist a variety of commonly used transition curves that limit the jerk while increasing the curvature. Unlike the constant-jerk trajectory, however, they do not keep the jerk magnitude constant.

The classic transition curve for roads and railways is the **[Euler spiral (clothoid)](https://en.wikipedia.org/wiki/Euler_spiral)**. A car driving along it at constant speed $v$ turns its steering wheel at a constant rate, meaning that the curvature, and therefore the acceleration, grow linearly over time. Its heading angle (the direction it is pointing in) therefore grows with the square of the time, $\theta(t) = \tfrac12 c\thinspace t^2$, where $c$ sets how quickly the bend tightens. It is modeled by the following integrals:

$$
x(t) = v\int_0^t \cos\negthinspace\left(\tfrac12 c\thinspace s^2\right) ds, \qquad
y(t) = v\int_0^t \sin\negthinspace\left(\tfrac12 c\thinspace s^2\right) ds .
$$

Differentiating once gives the velocity. Its magnitude is $v$ at all times, because $\cos^2 + \sin^2 = 1$:

$$
\mathbf v(t) = v\begin{pmatrix}\cos(\tfrac12 c\thinspace t^2)\cr \sin(\tfrac12 c\thinspace t^2)\end{pmatrix} .
$$

Differentiating again (chain rule) gives the acceleration:

$$
\mathbf a(t) = v\thinspace c\thinspace t\begin{pmatrix}-\sin(\tfrac12 c\thinspace t^2)\cr \cos(\tfrac12 c\thinspace t^2)\end{pmatrix}, \qquad |\mathbf a(t)| = v\thinspace c\thinspace t .
$$

As we can see from the second expression, the magnitude of the acceleration grows **linearly** with time. This is what the clothoid is designed for: road and railway guidelines limit how fast the sideways acceleration builds up, here at the constant rate $v\thinspace c$.

On the other hand, the magnitude of the jerk is not constant. We can see this by differentiating a third time:

$$
\mathbf j(t) = v\thinspace c\begin{pmatrix}-\sin(\tfrac12 c\thinspace t^2)\cr \cos(\tfrac12 c\thinspace t^2)\end{pmatrix}
\thinspace-\thinspace v\thinspace c^2t^2\begin{pmatrix}\cos(\tfrac12 c\thinspace t^2)\cr \sin(\tfrac12 c\thinspace t^2)\end{pmatrix}, \qquad
|\mathbf j(t)| = v\thinspace c\thinspace\sqrt{1 + c^2t^4} .
$$

The first part is constant. The second part grows **quadratically** with time, so the total jerk keeps increasing along the clothoid. The effect is most significant for tight bends at lower speeds, as one might encounter in robotics for example. In any case, this means that the tolerable jerk budget is not fully utilized and a turn could be performed faster.

There are many variations of transition curves (see [Track transition curve](https://en.wikipedia.org/wiki/Track_transition_curve)), but none of them uses the full jerk for the entire trajectory.

| Curve | Acceleration | Jerk along the curve |
|---|---|---|
| Straight directly into a circle | jumps from $0$ to $v^2/r$ | - |
| Euler spiral (clothoid) | grows linearly | grows quadratically |
| This library | grows, then levels off | constant |

![Paths, acceleration and jerk over time of the constant-jerk trajectory and the clothoid, both at speed 1 with a peak jerk of 1, each ending where the acceleration reaches 0.9](doc/transition_comparison.svg)

The figure compares the two curves under the same limits: speed $v = 1$, each curve scaled so that its peak jerk is exactly $j = 1$, and each running until the acceleration reaches 0.9. The constant-jerk trajectory gets there at $t = 0.99$, the clothoid only at $t = 1.53$. The clothoid reaches the jerk limit only at its very end, while the constant-jerk trajectory uses the full jerk budget the whole time.

### Constant jerk magnitude

This library implements the curve that keeps the **total** jerk magnitude exactly at the limit $j$ the whole time, at constant speed $v$. Because the jerk is at its limit at every moment, no other curve with the same speed and jerk limit can reach a given curvature sooner. In that sense this is the quickest possible transition into a bend. It is the two-dimensional counterpart of the constant-jerk phases in the "S-curve" motion profiles used for robots and machine tools.

The curvature turns out to follow the **lemniscatic sine**, a classical special function. If an acceleration limit below $\sqrt{v\thinspace j}$ is given, the curve ends when that limit is reached, and a circle of radius $v^2/a_{\lim}$ can follow. The details are below.

![The constant-jerk trajectory from the start to maximum curvature, with acceleration arrows growing along the path, and the earlier end point for an acceleration limit of 0.6](doc/trajectory.svg)

The figure shows the trajectory the library computes. The acceleration (arrows) always points sideways, and it grows from zero at the start to its maximum at the end. With an acceleration limit, the trajectory follows the same curve but stops earlier.

![Two panels: a straight line, the constant-jerk trajectory and the following circle, without an acceleration limit (circle radius 1) and with an acceleration limit of 0.6 (circle radius 1.67)](doc/transition_to_circle.svg)

In a complete bend, the transition may connect a straight to a circle. Without an acceleration limit (left), the transition runs to maximum curvature, where it has turned by 45°, and the circle has the smallest possible radius $\sqrt{v^3/j}$. With a lower acceleration limit (right), the transition ends earlier and the circle is larger.

## Mathematical details

Given the differential equations for a planar trajectory with constant speed $v>0$ and constant jerk magnitude $j>0$

$$
v_x^2 + v_y^2 = v^2
$$
$$
\ddot v_x^2 + \ddot v_y^2 = j^2
$$

with $v_x(0) = v$, $v_y(0) = 0$, $\ddot v_x(0) = 0$, and $\ddot v_y(0) = j$.

### Normalization

Introduce the time scale $T$ and the dimensionless time $\tau$

$$
T = \sqrt{\frac{v}{j}}, \qquad \tau = \frac{t}{T} = t\sqrt{\frac{j}{v}},
$$

and write the velocity as

$$
v_x(t) = v\thinspace X(\tau), \qquad v_y(t) = v\thinspace Y(\tau).
$$

Since $\frac{d}{dt} = \frac{1}{T}\frac{d}{d\tau}$, we get $\ddot v_x = \frac{v}{T^2}X'' = j\thinspace X''$ and likewise for $y$. The equations then become independent of $v$ and $j$:

$$
X^2 + Y^2 = 1
$$
$$
X''^2 + Y''^2 = 1
$$

with $X(0) = 1$, $Y(0) = 0$, $X''(0) = 0$, and $Y''(0) = 1$.

### Taylor coefficients

Use the equating coefficients method to derive a recursive formula for the Taylor coefficients $x_n$, $y_n$ of

$$
X(\tau) = \sum_{n\ge 0} x_n\tau^n, \qquad Y(\tau) = \sum_{n\ge 0} y_n\tau^n.
$$

The initial conditions give $x_0 = 1$, $y_0 = 0$, $x_2 = \tfrac12 X''(0) = 0$ and $y_2 = \tfrac12 Y''(0) = \tfrac12$. Also $x_1 = y_1 = 0$, because the motion starts with zero acceleration.

Equating the coefficients of $\tau^n$ in $X^2 + Y^2 = 1$ and of $\tau^{n-2}$ in $X''^2 + Y''^2 = 1$ gives, for $n \ge 3$,

$$
x_0x_n + y_0y_n = \frac{R_n}{2}, \qquad x_2x_n + y_2y_n = \frac{S_n}{4n(n-1)}
$$

with

$$
R_n=-\sum_{k=1}^{n-1}(x_kx_{n-k}+y_ky_{n-k}),\qquad
S_n=-\sum_{k=1}^{n-3}(k+2)(k+1)(n-k)(n-k-1)(x_{k+2}x_{n-k}+y_{k+2}y_{n-k}).
$$

Both sums contain only coefficients with indices below $n$. Since $y_0 = x_2 = 0$, each equation contains only one of the two unknowns, which gives the recursion

$$
\boxed{x_n = \frac{R_n}{2}, \qquad y_n = \frac{S_n}{2n(n-1)}}
$$

These coefficients are pure numbers; they do not depend on $v$ or $j$ and only need to be computed once.

### Scaling to speed $v$ and jerk $j$

To evaluate the trajectory at time $t$, evaluate the normalized power series at $\tau = t\sqrt{j/v}$ and multiply the result by the factor for the quantity of interest. Each derivative with respect to $t$ adds a factor $1/T = \sqrt{j/v}$:

| Quantity     | Normalized series                                  | Multiplier                     |
|--------------|----------------------------------------------------|--------------------------------|
| Position     | $P_X(\tau)=\int_0^\tau X$, $P_Y(\tau)=\int_0^\tau Y$ | $vT = \sqrt{v^3/j}$            |
| Velocity     | $X(\tau)$, $Y(\tau)$                               | $v$                            |
| Acceleration | $X'(\tau)$, $Y'(\tau)$                             | $v/T = \sqrt{v\thinspace j}$            |
| Jerk         | $X''(\tau)$, $Y''(\tau)$                           | $v/T^2 = j$                    |

For example,

$$
x(t) = x(0) + \sqrt{\frac{v^3}{j}}\thinspace P_X\negthinspace\left(t\sqrt{\frac{j}{v}}\right), \qquad
\dot v_x(t) = \sqrt{v\thinspace j}\thinspace X'\negthinspace\left(t\sqrt{\frac{j}{v}}\right).
$$

### Analytical solution

#### Curvature as a lemniscatic sine

Because $X^2 + Y^2 = 1$, the normalized velocity is a unit vector and can be written with a heading angle $\theta(\tau)$:

$$
X = \cos\theta, \qquad Y = \sin\theta .
$$

Differentiating twice gives

$$
\begin{pmatrix}X'\cr Y'\end{pmatrix} = \theta'\begin{pmatrix}-\sin\theta\cr \cos\theta\end{pmatrix},
\qquad
\begin{pmatrix}X''\cr Y''\end{pmatrix} = \theta''\begin{pmatrix}-\sin\theta\cr \cos\theta\end{pmatrix} - \theta'^2\begin{pmatrix}\cos\theta\cr \sin\theta\end{pmatrix}.
$$

The two vectors on the right are orthonormal, so $X''^2 + Y''^2 = \theta''^2 + \theta'^4$. For a curve traversed at unit speed, $\kappa \equiv \theta'$ is the signed curvature, and the jerk condition becomes

$$
\kappa'^2 + \kappa^4 = 1 .
$$

The initial conditions translate as follows:
- $X(0)=1$, $Y(0)=0$ gives $\theta(0) = 0$.
- Differentiating $X^2+Y^2=1$ twice gives $X'^2 + Y'^2 = -(XX'' + YY'')$, which vanishes at $\tau=0$. Hence $\kappa(0) = 0$; the motion starts with zero acceleration.
- $(X''(0), Y''(0)) = \kappa'(0)\thinspace(0, 1) = (0, 1)$ gives $\kappa'(0) = 1$.

Differentiating $\kappa'^2 + \kappa^4 = 1$ gives $2\kappa'\left(\kappa'' + 2\kappa^3\right) = 0$, i.e.

$$
\kappa'' = -2\kappa^3, \qquad \kappa(0) = 0, \qquad \kappa'(0) = 1 .
$$

This is exactly the initial value problem that defines the **lemniscatic sine** $\mathop{\mathrm{sl}}\nolimits$, the inverse function of

$$
\mathop{\mathrm{arcsl}}\nolimits x = \int_0^x \frac{dt}{\sqrt{1-t^4}} .
$$

Therefore

$$
\boxed{\kappa(\tau) = \mathop{\mathrm{sl}}\nolimits\tau}
$$

> **Uniqueness.** The first-order equation $\kappa'^2 + \kappa^4 = 1$ alone also admits the constant solutions $\kappa \equiv \pm 1$ (a circle). A solution could therefore switch to a circular arc on reaching $|\kappa| = 1$. The analytic solution, which is the one the power series above represents, satisfies the second-order equation and continues as $\mathop{\mathrm{sl}}\nolimits$.

#### Maximum curvature

The lemniscate constant is

$$
\varpi = 2\int_0^1 \frac{dt}{\sqrt{1-t^4}} = 2.62205755429\ldots
$$

$\mathop{\mathrm{sl}}\nolimits$ has period $2\varpi$, satisfies $|\mathop{\mathrm{sl}}\nolimits\tau| \le 1$, and from $\kappa'^2 = 1 - \kappa^4$ reaches $|\kappa| = 1$ exactly where $\kappa' = 0$. This first happens at

$$
\tau^* = \frac{\varpi}{2} = \int_0^1 \frac{dt}{\sqrt{1-t^4}} = 1.31102877714\ldots, \qquad \mathop{\mathrm{sl}}\nolimits\tau^* = 1,
$$

and then again every $\varpi$ (alternating sign).

With speed $v$ and jerk $j$, the arc length is $s = v t = vT\tau$. The physical curvature is therefore

$$
k(t) = \frac{d\theta}{ds} = \frac{\kappa(\tau)}{vT} = \sqrt{\frac{j}{v^3}}\thinspace\mathop{\mathrm{sl}}\nolimits\negthinspace\left(t\sqrt{\frac{j}{v}}\right).
$$

The maximum curvature is reached at

$$
t^* = \frac{\varpi}{2}\sqrt{\frac{v}{j}}, \qquad
k_{\max} = \sqrt{\frac{j}{v^3}}, \qquad
r_{\min} = \sqrt{\frac{v^3}{j}}, \qquad
a_{\max} = v^2 k_{\max} = \sqrt{v\thinspace j}.
$$

#### Heading and velocity

Let $\mathop{\mathrm{cl}}\nolimits\tau = \mathop{\mathrm{sl}}\nolimits(\varpi/2 - \tau)$ be the lemniscatic cosine. Together with $\mathop{\mathrm{sl}}\nolimits$ it satisfies

$$
\mathop{\mathrm{sl}}\nolimits' = (1+\mathop{\mathrm{sl}}\nolimits^2)\mathop{\mathrm{cl}}\nolimits, \qquad
\mathop{\mathrm{cl}}\nolimits' = -(1+\mathop{\mathrm{cl}}\nolimits^2)\mathop{\mathrm{sl}}\nolimits, \qquad
(1+\mathop{\mathrm{sl}}\nolimits^2)(1+\mathop{\mathrm{cl}}\nolimits^2) = 2 .
$$

From the second identity, $\frac{d}{d\tau}\arctan(\mathop{\mathrm{cl}}\nolimits\tau) = -\mathop{\mathrm{sl}}\nolimits\tau$, so the heading integrates in closed form:

$$
\theta(\tau) = \int_0^\tau \mathop{\mathrm{sl}}\nolimits\sigma\thinspace d\sigma = \frac{\pi}{4} - \arctan(\mathop{\mathrm{cl}}\nolimits\tau) .
$$

The heading oscillates between $0$ and $\pi/2$: $\theta = \pi/4$ at maximum curvature ($\tau = \varpi/2$), $\theta = \pi/2$ at the inflection point ($\tau = \varpi$), and $\theta = 0$ again at $\tau = 2\varpi$. Expanding $\cos\theta$ and $\sin\theta$ and using the third identity gives the normalized velocity

$$
\boxed{X(\tau) = \tfrac{1}{2}\left(1 + \mathop{\mathrm{cl}}\nolimits\tau\right)\sqrt{1 + \mathop{\mathrm{sl}}\nolimits^2\tau}, \qquad
Y(\tau) = \tfrac{1}{2}\left(1 - \mathop{\mathrm{cl}}\nolimits\tau\right)\sqrt{1 + \mathop{\mathrm{sl}}\nolimits^2\tau}}
$$

The normalized acceleration is $(X', Y') = \mathop{\mathrm{sl}}\nolimits\tau\thinspace(-Y, X)$, with magnitude $|\mathop{\mathrm{sl}}\nolimits\tau|$.

#### Position

Let $E(\tau) = \mathop{\mathrm{am}}\nolimits(\tau, m=-1)$ be the Jacobi amplitude with parameter $m = -1$ (modulus $k = i$). Then $\mathop{\mathrm{sl}}\nolimits\tau = \sin E(\tau)$, and $E$ is the continuous, increasing angle with

$$
\sin E = \mathop{\mathrm{sl}}\nolimits, \qquad \cos E = \mathop{\mathrm{cl}}\nolimits\sqrt{1+\mathop{\mathrm{sl}}\nolimits^2}, \qquad E' = \sqrt{1+\mathop{\mathrm{sl}}\nolimits^2} .
$$

Since also $\frac{d}{d\tau}\mathop{\mathrm{arsinh}}\nolimits(\mathop{\mathrm{sl}}\nolimits\tau) = \mathop{\mathrm{cl}}\nolimits\sqrt{1+\mathop{\mathrm{sl}}\nolimits^2}$, the velocity components are $X = \tfrac12\big(E + \mathop{\mathrm{arsinh}}\nolimits\mathop{\mathrm{sl}}\nolimits\big)'$ and $Y = \tfrac12\big(E - \mathop{\mathrm{arsinh}}\nolimits\mathop{\mathrm{sl}}\nolimits\big)'$. Integrating them gives

$$
\boxed{P_X(\tau) = \tfrac{1}{2}\Big(E(\tau) + \mathop{\mathrm{arsinh}}\nolimits(\mathop{\mathrm{sl}}\nolimits\tau)\Big), \qquad
P_Y(\tau) = \tfrac{1}{2}\Big(E(\tau) - \mathop{\mathrm{arsinh}}\nolimits(\mathop{\mathrm{sl}}\nolimits\tau)\Big)}
$$

On the first quarter period $0 \le \tau \le \varpi/2$ the amplitude is simply $E(\tau) = \arcsin(\mathop{\mathrm{sl}}\nolimits\tau)$.

Because $E(\tau + 2\varpi) = E(\tau) + 2\pi$ while $\mathop{\mathrm{sl}}\nolimits$ is $2\varpi$-periodic, the curve is a periodic serpentine. Each period shifts it by $(\pi, \pi)$ in normalized units. Physically:
- the period is $2\varpi\sqrt{v/j}$,
- the shift per period is $\pi\sqrt{v^3/j}\thinspace(1, 1)$,
- the mean progress along the diagonal is $\frac{\pi}{\sqrt{2}\thinspace\varpi}\thinspace v \approx 0.847\thinspace v$.

![The full analytical solution over two periods: a serpentine along the diagonal, with the part implemented by the library highlighted at the start](doc/full_analytical_solution.svg)

The library only implements the first quarter period, up to maximum curvature. The rest of the curve consists of mirrored copies of that piece. By the symmetries of $\mathop{\mathrm{sl}}\nolimits$ below, the curvature runs backwards after each maximum and changes sign after each inflection point.

#### Relation to the power series

The nearest complex singularities of $X$ and $Y$ are the poles of $\mathop{\mathrm{sl}}\nolimits$ at $\tau = (\pm 1 \pm i)\thinspace\varpi/2$. The Taylor series therefore have radius of convergence $\varpi/\sqrt{2} \approx 1.854$. They converge past the point of maximum curvature $\varpi/2 \approx 1.311$, but not over a full period $2\varpi \approx 5.244$. For larger $\tau$, use the closed forms above or the symmetries

$$
\mathop{\mathrm{sl}}\nolimits(\varpi - \tau) = \mathop{\mathrm{sl}}\nolimits\tau, \qquad \mathop{\mathrm{sl}}\nolimits(\tau + \varpi) = -\mathop{\mathrm{sl}}\nolimits\tau .
$$

### Acceleration limit and transition to a circle

With constant speed, the acceleration is purely lateral. Its magnitude follows the curvature (see the multiplier table):

$$
|\mathbf a(t)| = v^2\thinspace|k(t)| = \sqrt{v\thinspace j}\thinspace\big|\mathop{\mathrm{sl}}\nolimits\tau\big|, \qquad \tau = t\sqrt{\frac{j}{v}} .
$$

To keep the acceleration at or below a limit $a_{\lim} > 0$, the curve can be followed until $|\mathbf a| = a_{\lim}$ and continued as a circle from there. Define the normalized limit

$$
\alpha = \frac{a_{\lim}}{\sqrt{v\thinspace j}} .
$$

#### When the limit is reached

- $\alpha > 1$: the limit is never reached, because $|\mathbf a| \le \sqrt{v\thinspace j}$ along the whole curve.
- $\alpha = 1$: the limit is touched exactly at maximum curvature, $t^* = \frac{\varpi}{2}\sqrt{v/j}$.
- $\alpha < 1$: on $0 \le \tau \le \varpi/2$, $\mathop{\mathrm{sl}}\nolimits$ increases monotonically from $0$ to $1$. So the limit is first reached where $\mathop{\mathrm{sl}}\nolimits\tau_a = \alpha$:

$$
\boxed{\tau_a = \mathop{\mathrm{arcsl}}\nolimits\alpha = \int_0^\alpha \frac{dt}{\sqrt{1-t^4}}, \qquad
t_a = \sqrt{\frac{v}{j}}\thinspace\mathop{\mathrm{arcsl}}\nolimits\negthinspace\left(\frac{a_{\lim}}{\sqrt{v\thinspace j}}\right)}
$$

For a numerical implementation, $\mathop{\mathrm{arcsl}}\nolimits$ is an incomplete elliptic integral of the first kind, $\mathop{\mathrm{arcsl}}\nolimits x = F(\arcsin x \mid m=-1)$. In Carlson's symmetric form it is

$$
\mathop{\mathrm{arcsl}}\nolimits x = x\thinspace R_F\negthinspace\left(1-x^2,\thinspace 1+x^2,\thinspace 1\right),
$$

which converges quickly with the duplication algorithm, including at $x = 1$ where $\mathop{\mathrm{arcsl}}\nolimits1 = \varpi/2$. Alternatively, the series

$$
\mathop{\mathrm{arcsl}}\nolimits x = \sum_{n\ge 0} \binom{2n}{n}\frac{x^{4n+1}}{4^n\thinspace(4n+1)}
$$

converges for $|x| \le 1$, but slowly near $x = 1$.

#### State at the transition

On the first quarter period, $\mathop{\mathrm{cl}}\nolimits\tau = \sqrt{(1-\mathop{\mathrm{sl}}\nolimits^2\tau)/(1+\mathop{\mathrm{sl}}\nolimits^2\tau)}$. Substituting this into the closed forms above gives the state at $\tau_a$ without evaluating any elliptic function:

$$
\theta_a = \tfrac{1}{2}\arcsin\negthinspace\left(\alpha^2\right), \qquad
\begin{pmatrix}X_a\cr Y_a\end{pmatrix} = \frac{1}{2}\begin{pmatrix}\sqrt{1+\alpha^2} + \sqrt{1-\alpha^2}\cr \sqrt{1+\alpha^2} - \sqrt{1-\alpha^2}\end{pmatrix}, \qquad
\begin{pmatrix}P_{X,a}\cr P_{Y,a}\end{pmatrix} = \frac{1}{2}\begin{pmatrix}\arcsin\alpha + \mathop{\mathrm{arsinh}}\nolimits\alpha\cr \arcsin\alpha - \mathop{\mathrm{arsinh}}\nolimits\alpha\end{pmatrix}.
$$

In physical units, using the multiplier table:
- velocity at the transition: $v\thinspace(X_a, Y_a)$
- position at the transition: $\mathbf p(0) + \sqrt{v^3/j}\thinspace(P_{X,a}, P_{Y,a})$

#### Circular continuation

For $t \ge t_a$ the curve might continue as a circle that keeps the acceleration magnitude at $a_{\lim}$:

$$
r = \frac{v^2}{a_{\lim}}, \qquad
\omega = \frac{a_{\lim}}{v}, \qquad
\theta(t) = \theta_a + \omega\thinspace(t - t_a), \qquad
\mathbf c = \mathbf p(t_a) + r\begin{pmatrix}-\sin\theta_a\cr \cos\theta_a\end{pmatrix}.
$$

Position, velocity and acceleration are continuous at $t_a$. The jerk is not, unless $\alpha = 1$. In the tangent/normal frame the normalized jerk is $\kappa'\thinspace\mathbf n - \kappa^2\thinspace\mathbf t$, which works out as follows:
- On the lemniscatic part at $\tau_a$, the jerk is $j\left(\sqrt{1-\alpha^4}\thinspace\mathbf n - \alpha^2\thinspace\mathbf t\right)$.
- On the circle, the jerk is $-\alpha^2 j\thinspace\mathbf t = -\frac{a_{\lim}^2}{v}\thinspace\mathbf t$.

The normal component $j\sqrt{1-\alpha^4}$ therefore drops to zero at the transition, and from then on the jerk magnitude is $\alpha^2 j < j$. For $\alpha = 1$ the transition happens exactly where $\kappa' = 0$, and the circle is the constant solution $\kappa \equiv 1$ of $\kappa'^2 + \kappa^4 = 1$ mentioned above. In that case the jerk stays continuous and keeps magnitude $j$.
