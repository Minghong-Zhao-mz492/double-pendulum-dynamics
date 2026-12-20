"""Physical invariants and numerical diagnostics for the equal-link model."""
from math import cos, dist, pi, sin, sqrt
import unittest

from pendulum import (RELEASE, REST, compare, drift, dynamics, energy,
                      refinement_table, section, step, tip, trajectory)


class DynamicsChecks(unittest.TestCase):
    def test_equilibrium(self):
        self.assertEqual(step(REST, 0.01), REST)
        self.assertEqual(energy(REST), 0)
        self.assertEqual(tip(REST), (0, -2))

    def test_reflection_and_periodicity(self):
        q = (0.6, -1.3, -0.5, 0.1)
        mirrored = tuple(-x for x in q)
        self.assertEqual(energy(q), energy(mirrored))
        self.assertEqual(tuple(-x for x in dynamics(q)), dynamics(mirrored))
        shifted = (q[0]+2*pi, *q[1:])
        self.assertLess(dist(dynamics(q), dynamics(shifted)), 1e-12)
        self.assertLess(dist(tip(q), tip(shifted)), 1e-12)

    def test_both_linear_modes(self):
        for sign in (1, -1):
            ratio = sign * sqrt(2)
            squared_frequency = 2 - ratio
            angle = 1e-5
            _, _, a, b = dynamics((angle, ratio*angle, 0, 0))
            self.assertAlmostEqual(-a/angle, squared_frequency, delta=5e-9)
            self.assertAlmostEqual(-b/(ratio*angle), squared_frequency, delta=5e-9)

    def test_energy_derivative(self):
        for q in [(.8, .4, .1, -.3), (2, -.7, -1.3, .6), (-1.7, 1.1, -.3, 4)]:
            a, b, u, v = q
            c, s = cos(a-b), sin(a-b)
            gradient = (2*sin(a)-u*v*s, sin(b)+u*v*s, 2*u+v*c, v+u*c)
            self.assertAlmostEqual(sum(x*y for x, y in zip(gradient, dynamics(q))), 0)

    def test_convergence_and_drift(self):
        errors = [row["state_error"] for row in refinement_table()]
        for coarse, fine in zip(errors, errors[1:]):
            self.assertTrue(11 < coarse/fine < 20)
        self.assertLess(drift(trajectory(RELEASE, 12, 240)), 1e-7)

    def test_crossing_direction_wrap_and_endpoint(self):
        p = [(-.1, 2*pi, 1, 0), (0, 2*pi+.1, 1, 1), (.1, .2, 1, 2),
             (-.1, -.2, -1, 1)]
        hits = section(p)
        self.assertEqual(len(hits), 1)
        self.assertAlmostEqual(hits[0][0], .1)
        self.assertEqual(hits[0][1], 1)
        other = section([(2*pi-.1, .2, 1, .3), (2*pi+.1, .4, 1, .5)])
        self.assertLess(dist(other[0], (.3, .4)), 1e-12)

    def test_inputs(self):
        for args in [(REST, 1, 0), (REST, -1, 1), ((0, 1), 1, 1)]:
            with self.assertRaises(ValueError):
                trajectory(*args)
        with self.assertRaises(ValueError):
            section([REST, (4, 0, 1, 0)])

    def test_perturbation_and_refinement(self):
        base, sep, ref = compare(duration=4)
        self.assertEqual(len(base), 961)
        self.assertAlmostEqual(sep[0], 1e-5)
        self.assertEqual(ref[0], 0)
        self.assertLess(max(ref), 1e-7)


if __name__ == "__main__":
    unittest.main()
