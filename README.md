# Double pendulum dynamics

**How much of a diverging trajectory comes from the initial conditions, and how much comes from numerical error?** This experiment changes the release angle and the integration step separately, then measures both effects in the same physical units.

[Worked notebook](walkthrough.ipynb) · [Equations and integrator](pendulum.py) · [Recorded values](results.json) · [Physical and numerical checks](test_pendulum.py)

![Position and time traces for nearly identical releases. The displacement from changing the initial angle grows far beyond the difference from halving the integration step.](overview.png)

## One comparison, three trajectories

Both rods have unit length, both point masses are equal and the pivots are frictionless. The system starts at rest with absolute angles of 2 and 1 radians from the downward vertical. Time is measured in units of $\sqrt{L/g}$. The baseline uses 240 fourth-order Runge–Kutta steps per time unit.

1. Change the first release angle by $10^{-5}$ radians and keep the baseline step size.
2. Return to the original release and double the number of steps.
3. Compare the lower mass with the baseline at matched times, using Euclidean distance in rod lengths. Cartesian coordinates avoid jumps as an angle wraps around.

| Time | Perturbed release vs baseline | Half step vs baseline |
| ---: | ---: | ---: |
| 4 | 1.17 × 10⁻⁵ | 1.73 × 10⁻¹⁰ |
| 16 | 0.00153 | 3.59 × 10⁻⁸ |
| 28 | 1.060 | 1.73 × 10⁻⁵ |
| 32 | **1.448** | **3.26 × 10⁻⁵** |
| 36 | 0.842 | 3.25 × 10⁻⁴ |

At time 32, the effect of changing the release angle is much larger than the observed change on step refinement. The separation also falls again. This finite-time example illustrates sensitivity. A Lyapunov exponent or a general claim about chaos would require a different analysis.

## Model and checks

Let $a,b$ be the absolute rod angles and $u,v$ their angular velocities. Write $c=\cos(a-b)$ and $s=\sin(a-b)$. In dimensionless units the acceleration equations are

$$
\begin{bmatrix}2 & c \\ c & 1\end{bmatrix}
\begin{bmatrix}\dot u \\ \dot v\end{bmatrix}
=
\begin{bmatrix}-2\sin a - s v^2 \\ -\sin b + s u^2\end{bmatrix}.
$$

The determinant $2-c^2$ is always at least one. The conserved energy relative to the hanging equilibrium is

$$
E=u^2+\tfrac12 v^2+uvc+2(1-\cos a)+(1-\cos b).
$$

- **Small motion.** The two squared natural frequencies are $2-\sqrt{2}$ and $2+\sqrt{2}$. The tests check the acceleration along each linear mode.
- **Time step.** At time 4, the state differences from a reference calculation at 2,560 steps per unit fall by factors approaching 16 as the step halves, consistent with fourth order.
- **Energy.** The largest absolute deviation over the baseline trajectory is about $1.86\times10^{-8}$. Energy conservation alone cannot establish long-term phase accuracy.
- **Crossings.** The notebook samples a Poincaré section by interpolating upward crossings of the first angle through zero modulo $2\pi$. The event locations have finite resolution.

## Reproduce

Python 3.10 and 3.13 were used for the standard-library calculations and tests. From this directory run

```bash
python -m unittest -v
python pendulum.py
```

The second command prints the comparison and refinement tables as JSON. The saved values use the parameters at the top of [pendulum.py](pendulum.py). Small rounding differences can amplify over a long trajectory.

For the optional diagram, install Matplotlib with `python -m pip install -r requirements-plot.txt` and run `python make_figure.py`. This recomputes the trajectories and replaces `overview.png`.

## Origin

This is a later, AI-assisted reconstruction of a numerical question inspired by the Cambridge Engineering D1 laboratory. It uses an idealised point-mass model and new simulations. The laboratory apparatus, measurements, supplied notebook, assessment and group materials are outside this repository. All values above refer to the synthetic model.
