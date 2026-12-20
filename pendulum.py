"""Planar double pendulum with equal point masses and two massless rods.

Angles are absolute and measured from downward vertical, in radians.
Length, point mass and gravitational acceleration are all one.
Time is measured in units of sqrt(length / g).
"""
from math import atan2, cos, dist, floor, hypot, isfinite, pi, sin, sqrt

REST = (0.0, 0.0, 0.0, 0.0)
RELEASE = (2.0, 1.0, 0.0, 0.0)
PERTURBATION = 1e-5


def dynamics(state):
    """Return velocities and accelerations from a two-by-two mass solve."""
    a, b, u, v = state
    c, s = cos(a-b), sin(a-b)
    f1 = -2*sin(a) - v*v*s
    f2 = -sin(b) + u*u*s
    determinant = 2 - c*c
    return u, v, (f1 - c*f2) / determinant, (2*f2 - c*f1) / determinant


def energy(state):
    """Total mechanical energy relative to the hanging equilibrium."""
    a, b, u, v = state
    kinetic = u*u + 0.5*v*v + u*v*cos(a-b)
    potential = 4*sin(a/2)**2 + 2*sin(b/2)**2
    return kinetic + potential


def tip(state):
    a, b, _, _ = state
    return sin(a) + sin(b), -cos(a) - cos(b)


def shifted(state, derivative, h):
    return tuple(x + h*y for x, y in zip(state, derivative))


def step(state, h):
    """One classical fourth-order Runge-Kutta step."""
    k1 = dynamics(state)
    k2 = dynamics(shifted(state, k1, h/2))
    k3 = dynamics(shifted(state, k2, h/2))
    k4 = dynamics(shifted(state, k3, h))
    return tuple(x + h*(a + 2*b + 2*c + d)/6
                 for x, a, b, c, d in zip(state, k1, k2, k3, k4))


def trajectory(initial, duration, rate):
    """Return equally spaced states, including both endpoints."""
    if type(rate) is not int or rate <= 0 or type(duration) is not int or duration < 0:
        raise ValueError("Use a positive integer rate and nonnegative integer duration")
    if len(initial) != 4 or not all(isfinite(x) for x in initial):
        raise ValueError("Expected two angles and two rates, all finite")
    states = [tuple(initial)]
    for _ in range(duration*rate):
        states.append(step(states[-1], 1/rate))
    return states


def section(states):
    """Record (b mod 2*pi, v) when a crosses zero modulo 2*pi upwards.

    Interpolate within each step. Reject steps too large for a reliable
    single-crossing interpretation. This is a diagnostic at finite resolution.
    """
    points = []
    for p, q in zip(states, states[1:]):
        da = q[0] - p[0]
        if abs(da) >= pi:
            raise ValueError("Resolve the motion with a smaller step")
        target = 2*pi*(floor(p[0]/(2*pi)) + 1)
        if p[0] < target <= q[0]:
            weight = (target - p[0])/da
            _, b, u, v = (a + (z-a)*weight for a, z in zip(p, q))
            if u > 0:
                points.append((atan2(sin(b), cos(b)), v))
    return points


def compare(initial=RELEASE, duration=36, rate=240, perturbation=PERTURBATION):
    """Separate a physical perturbation from a step-size comparison."""
    other = (initial[0] + perturbation, *initial[1:])
    base = trajectory(initial, duration, rate)
    perturbed = trajectory(other, duration, rate)
    refined = trajectory(initial, duration, 2*rate)[::2]
    return base, [dist(tip(p), tip(q)) for p, q in zip(base, perturbed)], [
        dist(tip(p), tip(q)) for p, q in zip(base, refined)
    ]


def drift(states):
    e0 = energy(states[0])
    return max(abs(energy(x)-e0) for x in states)


def sample_rows(rate=240):
    states, separation, refinement = compare(rate=rate)
    rows = [dict(time=t, offset_distance=separation[t*rate],
                 refinement_distance=refinement[t*rate])
            for t in range(0, 37, 4)]
    return dict(initial=RELEASE, perturbation=PERTURBATION, steps_per_unit=rate,
                initial_energy=energy(RELEASE), max_abs_energy_error=drift(states),
                observations=rows)


def refinement_table():
    reference = trajectory(RELEASE, 4, 2560)[-1]
    rows = []
    for rate in (20, 40, 80, 160, 320):
        track = trajectory(RELEASE, 4, rate)
        rows.append(dict(rate=rate, state_error=dist(track[-1], reference),
                         max_abs_energy_error=drift(track)))
    return rows


def experiment():
    modes = [sqrt(2-sqrt(2)), sqrt(2+sqrt(2))]
    return dict(small_angle_frequencies=modes, reference_rate=2560,
                comparison=sample_rows(), convergence=refinement_table())


if __name__ == "__main__":
    import json
    print(json.dumps(experiment(), indent=2, allow_nan=False))
