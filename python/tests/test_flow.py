import unittest

import numpy as np
from numpy.testing import assert_allclose

from potential_flow import cylinder, flowfield, joukowski


class FlowTests(unittest.TestCase):
    def test_uniform(self):
        phi, psi, u, v = flowfield(2., 3., 2., 90.)
        assert_allclose([phi, psi, u, v], [6, -4, 0, 2], atol=1e-14)

    def test_flux_and_clockwise_circulation(self):
        t = np.arange(720)*np.pi/360
        x, y = np.cos(t), np.sin(t)
        _, _, u, v = flowfield(x, y, 0, 0, [[0, 0, -3]], [[0, 0, 5]])
        assert_allclose(2*np.pi*(u*x + v*y), -3)
        assert_allclose(2*np.pi*(u*y - v*x), 5)

    def test_superposition(self):
        x, y = np.array([.2, .6]), np.array([.3, -.7])
        a = flowfield(x, y, 1.2, 22, [[1, -.5, 2]])
        b = flowfield(x, y, 0, 0, [], [[0, 0, -3]], [[1, 2, 2, 25]])
        ab = flowfield(x, y, 1.2, 22, [[1, -.5, 2]], [[0, 0, -3]], [[1, 2, 2, 25]])
        assert_allclose(ab, np.add(a, b))

    def test_potential_and_streamfunction_gradients(self):
        def field(x, y):
            return flowfield(x, y, 1, 31, [[-.9, .2, 2], [.9, -.5, -3]],
                             [[.1, .5, -1.5]], [[.6, .8, 1.2, 65]])
        x, y, h = -.3, -.4, 1e-6
        _, _, u, v = field(x, y)
        dx = np.subtract(field(x+h, y), field(x-h, y))/(2*h)
        dy = np.subtract(field(x, y+h), field(x, y-h))/(2*h)
        assert_allclose([dx[0], dy[0], dy[1], -dx[1]], [u, v, u, v], atol=1e-9)

    def test_rankine_stagnation_points(self):
        a, Q, U = .8, 2., 1.5
        x = np.sqrt(a*a + Q*a/(np.pi*U))*np.array([-1, 1])
        _, _, u, v = flowfield(x, 0., U, 0, [[-a, 0, Q], [a, 0, -Q]])
        assert_allclose([u, v], 0, atol=1e-13)

    def test_cylinder_surface(self):
        U, R = 2.3, .6
        t = np.arange(720)*np.pi/360
        x, y = R*np.cos(t), R*np.sin(t)
        for Gamma in (0., -3., 5*np.pi*U*R):
            _, psi, u, v = cylinder(x, y, U, R, Gamma, alpha=17)
            assert_allclose(psi, psi[0], atol=1e-13)
            assert_allclose(x*u + y*v, 0, atol=1e-13)
            vt = -2*U*np.sin(t - np.deg2rad(17)) - Gamma/(2*np.pi*R)
            assert_allclose((-y*u + x*v)/R, vt, atol=1e-13)

    def test_pressure_integral(self):
        U, R = 1.8, .7
        t = np.arange(720)*np.pi/360
        for Gamma in (-4., 0., 4., 5*np.pi*U*R):
            for alpha in range(-180, 181, 30):
                _, _, u, v = cylinder(R*np.cos(t), R*np.sin(t), U, R, Gamma, alpha)
                cp = 1 - (u*u + v*v)/U**2
                angle = t - np.deg2rad(alpha)
                cl = -np.pi*np.mean(cp*np.sin(angle))
                cd = -np.pi*np.mean(cp*np.cos(angle))
                assert_allclose([cl, cd], [Gamma/(U*R), 0], rtol=0, atol=1e-13)

    def test_mask(self):
        for key, row in [('sources', [0, 0, 1]), ('vortices', [0, 0, 1]),
                         ('doublets', [0, 0, 1, 90])]:
            self.assertTrue(np.isnan(flowfield(0, 0, **{key: row})).all())
        self.assertTrue(np.isfinite(flowfield(0, 0, sources=[0, 0, 0])).all())
        self.assertTrue(np.isnan(cylinder(.2, 0)).all())

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            flowfield(0, 0, doublets=[0, 0, 1])
        with self.assertRaises(ValueError):
            cylinder(0, 0, R=0)
        with self.assertRaises(ValueError):
            joukowski(0, 1., 0, 0j)

    def test_joukowski(self):
        z0 = -.1 + .08j
        t = np.linspace(-np.pi, np.pi, 601)
        z = z0 + (1-z0)*np.exp(1j*t)
        Z, F, q, Gamma = joukowski(z, 1., 4., z0)
        assert_allclose(F.imag, 0, atol=2e-14)
        self.assertTrue(np.isfinite(q).all())
        self.assertAlmostEqual(Z[300].real, 2.)
        self.assertGreater(Gamma, 0)
        self.assertTrue(np.isnan(joukowski(z0, 1., 4., z0)[2]))
        _, _, qt, _ = joukowski(1., 1., 4., z0)
        _, _, near, _ = joukowski(1.+1e-9, 1., 4., z0)
        assert_allclose(qt, near, atol=1e-8)

    def test_mapped_velocity(self):
        z, dz = 1.7 + .6j, 1e-6
        Z, F, q, _ = joukowski(np.array([z-dz, z, z+dz]), 1.8, 5., -.12+.1j)
        assert_allclose((F[2]-F[0])/(Z[2]-Z[0]), q[1], atol=1e-9)
