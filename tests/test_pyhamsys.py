import dataclasses
import logging
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import pyhamsys
from pyhamsys import (
    ALL_METHODS,
    IMPLICIT_METHODS,
    IVP_METHODS,
    METHODS,
    HamSys,
    ImplicitSymplecticIntegrator,
    OdeSolution,
    Parameters,
    SymplecticIntegrator,
    adjust_step,
    antiderivative,
    cart2sph,
    check_symplecticity,
    chi_potential,
    chi_potential_star,
    compute_msd,
    estimate_order,
    field_envelope,
    format_duration,
    get_array_module,
    get_last_elements,
    make_array,
    make_numba_symplectic_stepper,
    make_separable_chi,
    make_verlet_corrector,
    padwrap,
    plot_energy_error,
    plot_invariants,
    plot_phase_space,
    plot_wavefunction,
    rotating,
    solve_ivp_symp,
    solve_ivp_symp_implicit,
    solve_ivp_sympext,
    sph2cart,
    to_numpy,
)
from pyhamsys.pyhamsys import CustomFormatter, clean_keywords, is_yoshida_format
from pyhamsys.utils import _msd_1d_fft
from unittest import mock

try:
    import sympy as sp

    HAS_SYMPY = True
except ImportError:
    HAS_SYMPY = False


class TestExportsAndValidation(unittest.TestCase):
    def test_public_exports(self):
        self.assertEqual(pyhamsys.__version__, "1.0")
        self.assertEqual(pyhamsys.__date__, "2026-12-30")
        self.assertIn('GL4', IMPLICIT_METHODS)
        self.assertIn('DOP853', IVP_METHODS)
        self.assertIs(pyhamsys.ImplicitSymplecticIntegrator, ImplicitSymplecticIntegrator)
        self.assertIs(pyhamsys.solve_ivp_symp_implicit, solve_ivp_symp_implicit)
        for name in (
            'METHODS', 'IVP_METHODS', 'ALL_METHODS', 'HamSys', 'OdeSolution',
            'Parameters', 'SymplecticIntegrator', 'adjust_step', 'antiderivative',
            'cart2sph', 'sph2cart', 'rotating', 'field_envelope', 'compute_msd',
            'chi_potential', 'chi_potential_star', 'solve_ivp_symp', 'solve_ivp_sympext',
        ):
            self.assertTrue(hasattr(pyhamsys, name), f"Missing export: {name}")

    def test_methods_has_no_placeholder(self):
        self.assertNotIn('Yo# with # any integer', METHODS)
        self.assertNotIn('Yo# with # any integer', ALL_METHODS)
        with self.assertRaises(ValueError):
            SymplecticIntegrator('Yo# with # any integer', 0.1)

    def test_yoshida_format_validation(self):
        for valid in ('Yo2', 'Yo4', 'Yo6', 'Yo8', 'Yo10'):
            self.assertTrue(is_yoshida_format(valid), f"Expected valid: {valid}")
        for invalid in ('Yo0', 'Yo1', 'Yo3', 'Yo5', 'Yo7', 'Yo', 'Yo-2', 'Yo# with # any integer', 'BM4'):
            self.assertFalse(is_yoshida_format(invalid), f"Expected invalid: {invalid}")
            if invalid not in METHODS:
                with self.assertRaises(ValueError):
                    SymplecticIntegrator(invalid, 0.1)

    def test_hamsys_ndof_validation(self):
        for bad_ndof in (0, 0.5, -1, -1.5, 1.25, 2.3):
            with self.assertRaises(ValueError):
                HamSys(ndof=bad_ndof)
        hs1 = HamSys(ndof=1)
        self.assertEqual(hs1._ndof, 1)
        self.assertFalse(hs1._time_dependent)
        hs15 = HamSys(ndof=1.5)
        self.assertEqual(hs15._ndof, 1)
        self.assertTrue(hs15._time_dependent)

    def test_parameters_independent_loggers_and_asdict(self):
        p_show = Parameters(display=True)
        p_hide = Parameters(display=False)
        self.assertEqual(p_show.logger.level, logging.INFO)
        self.assertEqual(p_hide.logger.level, logging.WARNING)
        d = dataclasses.asdict(p_show)
        self.assertNotIn('logger', d)
        self.assertEqual(d['solver'], 'BM4')

    def test_clean_keywords(self):
        kw = clean_keywords(
            {'events': 'ok', 'dense_output': True, 'atol': 1e-3, 'method': 'RK45', 'fun': None, 'unknown': 1}
        )
        self.assertEqual(kw, {'events': 'ok', 'dense_output': True})


class TestSymplecticIntegrator(unittest.TestCase):
    def test_all_methods_sum_to_step(self):
        step = 0.25
        for name in METHODS + ['Yo2', 'Yo4', 'Yo6', 'Yo8']:
            integ = SymplecticIntegrator(name, step)
            total = sum(h for h, _ in integ._sequence)
            self.assertAlmostEqual(total, step, places=12, msg=f"Failed sum for {name}")

    def test_convergence_orders_general_and_rkn(self):
        # Pendulum H = p^2/2 - cos(q), A = p^2/2, B = -cos(q)
        def chi_A_then_B(h, t, y):
            q, p = y[0], y[1]
            q = q + h * p
            p = p - h * np.sin(q)
            return np.array([q, p])

        def chi_star_A_then_B(h, t, y):
            q, p = y[0], y[1]
            p = p - h * np.sin(q)
            q = q + h * p
            return np.array([q, p])

        def chi_B_then_A(h, t, y):
            return chi_star_A_then_B(h, t, y)

        def chi_star_B_then_A(h, t, y):
            return chi_A_then_B(h, t, y)

        def energy(y):
            return y[1] ** 2 / 2 - np.cos(y[0])

        def measured_order(name, chi, chi_star, dt1, dt2):
            y0 = np.array([1.2, 0.7])
            e0 = energy(y0)
            s1 = solve_ivp_symp(chi, chi_star, (0.0, 2.0), y0, params=Parameters(step=dt1, solver=name, display=False))
            s2 = solve_ivp_symp(chi, chi_star, (0.0, 2.0), y0, params=Parameters(step=dt2, solver=name, display=False))
            err1 = abs(energy(s1.y[:, -1]) - e0)
            err2 = abs(energy(s2.y[:, -1]) - e0)
            return np.log2(err1 / err2)

        self.assertGreater(measured_order('Verlet', chi_A_then_B, chi_star_A_then_B, 0.1, 0.05), 1.9)
        self.assertGreater(measured_order('M2', chi_A_then_B, chi_star_A_then_B, 0.1, 0.05), 1.9)
        for name in ('FR', 'Yo4', 'M4', 'EFRL', 'PEFRL', 'BM4'):
            self.assertGreater(measured_order(name, chi_A_then_B, chi_star_A_then_B, 0.2, 0.1), 3.8, msg=name)
        for name in ('Yo6', 'Yos6', 'BM6', 'RKN6a'):
            self.assertGreater(measured_order(name, chi_A_then_B, chi_star_A_then_B, 0.5, 0.25), 5.5, msg=name)
        self.assertGreater(measured_order('RKN6b', chi_B_then_A, chi_star_B_then_A, 0.5, 0.25), 5.5)

    def test_aba_near_integrable_accuracy(self):
        eps = 1e-4

        def chi_A_then_B(h, t, y):
            q, p = y[0] + h * y[1], y[1]
            p = p - h * eps * np.sin(q)
            return np.array([q, p])

        def chi_star_A_then_B(h, t, y):
            p = y[1] - h * eps * np.sin(y[0])
            q = y[0] + h * p
            return np.array([q, p])

        y0 = np.array([1.2, 0.7])
        e0 = y0[1] ** 2 / 2 - eps * np.cos(y0[0])
        for name in ('ABA104', 'ABA864', 'ABA1064'):
            sol = solve_ivp_symp(
                chi_A_then_B, chi_star_A_then_B, (0.0, 2.0), y0,
                params=Parameters(step=0.5, solver=name, display=False),
            )
            err = abs((sol.y[1, -1] ** 2 / 2 - eps * np.cos(sol.y[0, -1])) - e0)
            self.assertLess(err, 1e-11, msg=f"{name} energy error too large: {err}")


class TestAdjustStepAndSymp(unittest.TestCase):
    def test_adjust_step_exact_multiples_not_inflated(self):
        nstep, step_ = adjust_step((0, 10), 0.1, np.linspace(0, 10, 11))
        self.assertEqual(nstep, 100)
        self.assertAlmostEqual(step_, 0.1)

        nstep2, step2 = adjust_step((0, 1), 0.001, np.linspace(0, 1, 1001))
        self.assertEqual(nstep2, 1000)
        self.assertAlmostEqual(step2, 0.001)

        nstep3, step3 = adjust_step((0, 0.3), 0.1)
        self.assertEqual(nstep3, 3)
        self.assertAlmostEqual(step3, 0.1)

    def test_adjust_step_validation(self):
        with self.assertRaises(ValueError):
            adjust_step((0, 1), -0.1)
        with self.assertRaises(ValueError):
            adjust_step((0, 1), np.inf)
        with self.assertRaises(ValueError):
            adjust_step((1, 1), 0.1)
        with self.assertRaises(ValueError):
            adjust_step((0, 1), 0.1, np.array([0.5]))
        with self.assertRaises(ValueError):
            adjust_step((0, 1), 0.1, np.array([0.5, 0.2]))
        with self.assertRaises(ValueError):
            adjust_step((1, 0), 0.1, np.array([0.2, 0.5]))
        with self.assertRaises(ValueError):
            adjust_step((0, 1), 0.1, np.array([-0.1, 0.5]))

    def test_backward_integration_and_reversibility(self):
        nstep, step_back = adjust_step((10, 0), 0.1, np.linspace(10, 0, 11))
        self.assertEqual(nstep, 100)
        self.assertAlmostEqual(step_back, -0.1)

        # Separable pendulum forward then backward recovers y0 to machine precision
        chi, chi_star = make_separable_chi(lambda p: p, lambda t, q: np.sin(q))
        y0 = np.array([1.2, 0.7])
        p_fwd = Parameters(step=0.1, solver='BM4', display=False)
        sol_f = solve_ivp_symp(chi, chi_star, (0.0, 2.0), y0, t_eval=np.linspace(0.0, 2.0, 11), params=p_fwd)
        sol_b = solve_ivp_symp(
            chi, chi_star, (2.0, 0.0), sol_f.y[:, -1], t_eval=np.linspace(2.0, 0.0, 11), params=p_fwd
        )
        self.assertLess(sol_b.step, 0)
        np.testing.assert_allclose(sol_b.y[:, -1], y0, atol=1e-12)

        # Extended phase space forward then backward (omega restraint and symmetric projection)
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
            hamiltonian=lambda t, y: y[1] ** 2 / 2 - np.cos(y[0]),
        )
        for kwargs in (dict(omega=10.0), dict(projection='symmetric', tol=1e-11)):
            params = Parameters(step=0.05, extension=True, check_energy=True, display=False, **kwargs)
            sf = hs.integrate(y0, np.linspace(0.0, 1.5, 16), params)
            sb = hs.integrate(sf.y[:, -1], np.linspace(1.5, 0.0, 16), params)
            np.testing.assert_allclose(sb.y[:, -1], y0, atol=1e-9)

    def test_set_separable_splitting_autonomous_and_time_dependent(self):
        # Time-dependent H = p^2/2 - cos(q - t) with automatic k tracking
        hs = HamSys(
            ndof=1.5,
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0] - t)),
        )
        hs.set_separable_splitting(
            dT_dp=lambda p: p,
            dV_dq=lambda t, q: np.sin(q - t),
            dV_dt=lambda t, q: -np.sin(q - t),
        )
        t_eval = np.linspace(0.0, 2.0, 21)
        sol = hs.integrate(
            np.array([1.2, 0.7]),
            t_eval,
            Parameters(step=0.05, solver='BM4', extension=False, check_energy=True, display=False),
        )
        self.assertEqual(sol.y.shape, (2, 21))
        self.assertTrue(hasattr(sol, 'k'))
        self.assertLess(sol.err, 1e-8)

        # Kick-drift order with RKN6b
        hs_kd = HamSys(ndof=1, hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])))
        hs_kd.set_separable_splitting(lambda p: p, lambda t, q: np.sin(q), order='kick-drift')
        sol_kd = hs_kd.integrate(
            np.array([1.2, 0.7]),
            np.linspace(0.0, 2.0, 11),
            Parameters(step=0.1, solver='RKN6b', extension=False, check_energy=True, display=False),
        )
        self.assertLess(sol_kd.err, 1e-11)

    def test_events_symplectic_and_ivp(self):
        # Harmonic oscillator q(t) = cos(t), p(t) = -sin(t):
        # q = 0 with direction = -1 occurs at t = pi/2, 5*pi/2
        def q_zero(t, y):
            return y[0]
        q_zero.direction = -1

        def q_zero_terminal(t, y):
            return y[0]
        q_zero_terminal.direction = -1
        q_zero_terminal.terminal = True

        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -y[0]]),
            hamiltonian=lambda t, y: 0.5 * (y[0] ** 2 + y[1] ** 2),
        )
        hs.set_separable_splitting(lambda p: p, lambda t, q: q)
        y0 = np.array([1.0, 0.0])
        t_eval = np.linspace(0.0, 9.0, 91)

        for params in (
            Parameters(step=0.05, solver='BM4', extension=False, display=False),
            Parameters(step=0.05, solver='BM4', extension=True, omega=10.0, display=False),
            Parameters(solver='DOP853', tol=1e-10, display=False),
        ):
            sol = hs.integrate(y0, t_eval, params, events=q_zero)
            np.testing.assert_allclose(sol.t_events[0], [np.pi / 2, 5 * np.pi / 2], atol=1e-6)
            np.testing.assert_allclose(sol.y_events[0][:, 0], [0.0, 0.0], atol=1e-6)
            np.testing.assert_allclose(sol.y_events[0][:, 1], [-1.0, -1.0], atol=1e-5)

            sol_term = hs.integrate(y0, t_eval, params, events=q_zero_terminal)
            self.assertEqual(len(sol_term.t_events[0]), 1)
            self.assertAlmostEqual(sol_term.t_events[0][0], np.pi / 2, places=6)
            self.assertLess(sol_term.t[-1], 2.0)

    def test_solve_ivp_symp_integer_inputs_and_dense_t_eval(self):
        def chi(h, t, y):
            q = y[0] + h * y[1]
            p = y[1] - h * q
            return np.array([q, p])

        def chi_star(h, t, y):
            p = y[1] - h * y[0]
            q = y[0] + h * p
            return np.array([q, p])

        # Integer y0 and non-uniform t_eval with points closer than step_
        t_eval = np.array([0.0, 0.01, 0.02, 0.5, 1.0])
        sol = solve_ivp_symp(
            chi, chi_star, (0, 1), np.asarray([3, 0]), t_eval=t_eval, params=Parameters(step=0.1, display=False)
        )
        self.assertEqual(sol.y.shape, (2, 5))
        self.assertFalse(np.any(np.isnan(sol.y)))
        self.assertEqual(sol.t.dtype, np.float64)

        # List y0 and integer t_eval
        sol2 = solve_ivp_symp(
            chi, chi_star, (0, 2), [1, 0], t_eval=np.array([0, 1, 2]), params=Parameters(step=0.1, display=False)
        )
        self.assertEqual(sol2.t.dtype, np.float64)
        self.assertAlmostEqual(sol2.y[0, -1], np.cos(2.0), places=5)

    def test_chi_potential_nonautonomous_fourth_order(self):
        # H(q, p, t) = p^2/2 - cos(q - t)
        def dvdx(t, x):
            return np.sin(x - t)

        def dvdt(t, x):
            return -np.sin(x - t)

        def chi(h, t, y):
            _, x, p, k = chi_potential(h, t, y[0], y[1], y[2], dvdx=dvdx, dvdt=dvdt)
            return np.array([x, p, k])

        def chi_star(h, t, y):
            _, x, p, k = chi_potential_star(h, t, y[0], y[1], y[2], dvdx=dvdx, dvdt=dvdt)
            return np.array([x, p, k])

        # Ensure input arrays are not mutated in place
        x_in, p_in = np.array([1.0]), np.array([0.5])
        chi_potential(0.1, 0.1, x_in, p_in, dvdx=dvdx)
        chi_potential_star(0.1, 0.0, x_in, p_in, dvdx=dvdx)
        self.assertEqual(x_in[0], 1.0)
        self.assertEqual(p_in[0], 0.5)

        def total_energy(t, y):
            return y[1] ** 2 / 2 - np.cos(y[0] - t) + y[2]

        y0 = np.array([1.2, 0.7, 0.0])
        e0 = total_energy(0.0, y0)
        s1 = solve_ivp_symp(chi, chi_star, (0.0, 2.0), y0, params=Parameters(step=0.2, solver='BM4', display=False))
        s2 = solve_ivp_symp(chi, chi_star, (0.0, 2.0), y0, params=Parameters(step=0.1, solver='BM4', display=False))
        err1 = abs(total_energy(s1.t[-1], s1.y[:, -1]) - e0)
        err2 = abs(total_energy(s2.t[-1], s2.y[:, -1]) - e0)
        order = np.log2(err1 / err2)
        self.assertGreater(order, 3.8)
        self.assertLess(err2, 1e-7)


class TestExtendedSympAndHamSys(unittest.TestCase):
    def _make_nonautonomous_hs(self, return_1d_scalars=False):
        eps = 0.027

        def y_dot(t, y):
            x, p = np.split(y, 2)
            return np.concatenate((p, eps * (np.sin(x - t) + np.sin(x))), axis=None)

        def k_dot(t, y):
            x = np.split(y, 2)[0]
            val = -eps * np.sum(np.sin(x - t))
            return np.array([val]) if return_1d_scalars else val

        def hamiltonian(t, y):
            x, p = np.split(y, 2)
            val = np.sum(p ** 2 / 2 + eps * (np.cos(x - t) + np.cos(x)))
            return np.array([val]) if return_1d_scalars else val

        return HamSys(ndof=1.5, y_dot=y_dot, k_dot=k_dot, hamiltonian=hamiltonian)

    def test_projection_modes_respected(self):
        hs = self._make_nonautonomous_hs()
        y0 = np.array([1.2, 0.5])
        t_eval = np.linspace(0, 2 * np.pi, 11)

        # Default: omega=None, projection=None -> midpoint
        sol_mid = hs.integrate(y0, t_eval, Parameters(step=0.1, extension=True, check_energy=True, display=False))
        self.assertEqual(sol_mid.projection, 'midpoint')
        self.assertLess(sol_mid.err, 1e-5)

        # Explicit symmetric projection (was previously ignored!)
        sol_sym = hs.integrate(
            y0, t_eval,
            Parameters(step=0.1, extension=True, check_energy=True, projection='symmetric', tol=1e-10, display=False),
        )
        self.assertEqual(sol_sym.projection, 'symmetric')
        self.assertLess(sol_sym.err, 1e-7)

        # Restraint omega without projection -> none
        sol_omega = hs.integrate(
            y0, t_eval,
            Parameters(step=0.05, extension=True, check_energy=True, omega=10.0, display=False),
        )
        self.assertEqual(sol_omega.projection, 'none')
        self.assertLess(sol_omega.err, 1e-4)

        # Explicit midpoint with omega
        sol_both = hs.integrate(
            y0, t_eval,
            Parameters(step=0.1, extension=True, omega=5.0, projection='midpoint', display=False),
        )
        self.assertEqual(sol_both.projection, 'midpoint')

        # Invalid projection raises ValueError
        with self.assertRaises(ValueError):
            hs.integrate(y0, t_eval, Parameters(step=0.1, extension=True, projection='invalid', display=False))

    def test_energy_check_with_1d_scalar_outputs_and_ivp(self):
        hs = self._make_nonautonomous_hs(return_1d_scalars=True)
        y0 = np.array([1.2, 0.5])
        t_eval = np.linspace(0, 2 * np.pi, 21)

        sol_ext = hs.integrate(y0, t_eval, Parameters(step=0.1, extension=True, check_energy=True, display=False))
        self.assertIsNotNone(sol_ext.err)
        self.assertLess(sol_ext.err, 1e-5)

        sol_ivp = hs.integrate(y0, t_eval, Parameters(solver='DOP853', tol=1e-10, check_energy=True, display=False))
        self.assertIsNotNone(sol_ivp.err)
        self.assertLess(sol_ivp.err, 1e-8)

    def test_complex_psi_system_all_modes(self):
        # 1D harmonic oscillator in psi = (q + i p) / sqrt(2): i dpsi/dt = omega0 * psi
        omega0 = 1.5
        hs = HamSys(
            ndof=2,
            btype='psi',
            y_dot=lambda t, psi: -1j * omega0 * psi,
            hamiltonian=lambda t, psi: omega0 * np.sum(np.abs(psi) ** 2).real,
        )
        # Real initial condition (as in Example2.py)
        psi0 = np.array([1.0, 0.5], dtype=np.float64)
        t_eval = np.linspace(0, 2.0, 11)

        for kwargs in (
            dict(projection='midpoint'),
            dict(projection='symmetric', tol=1e-10),
            dict(omega=10.0),
        ):
            sol = hs.integrate(
                psi0, t_eval, Parameters(step=0.05, extension=True, check_energy=True, display=False, **kwargs)
            )
            expected = psi0 * np.exp(-1j * omega0 * sol.t[-1])
            np.testing.assert_allclose(sol.y[:, -1], expected, atol=1e-5)
            self.assertLess(sol.err, 1e-5)

    def test_solve_ivp_sympext_dense_t_eval(self):
        hs = self._make_nonautonomous_hs()
        y0 = np.array([1.0, 0.2])
        t_eval = np.array([0.0, 0.005, 0.01, 0.5, 1.0])
        sol = solve_ivp_sympext(hs, (0.0, 1.0), y0, Parameters(step=0.1, display=False), t_eval=t_eval)
        self.assertEqual(sol.y.shape, (2, 5))
        self.assertFalse(np.any(np.isnan(sol.y)))

    def test_create_function_scalar_vs_vector_and_dissipation_and_command(self):
        hs = HamSys(ndof=1.5)
        scalar_out = hs._create_function(
            0.5, np.array([1.0, 2.0]), lambda q, p, t: p ** 2 / 2 - np.cos(q - t), scalar=True
        )
        vec_out = hs._create_function(0.5, np.array([1.0, 2.0]), lambda q, p, t: [p, -np.sin(q - t)], scalar=False)
        self.assertTrue(np.isscalar(scalar_out))
        self.assertEqual(vec_out.shape, (2,))

        # Vectorized helper broadcasts over N trajectories
        vec_y = hs._create_vectorized_function(
            0.5, np.array([0.1, 0.2, 0.3, 1.0, 2.0, 3.0]), lambda q, p, t: (p, -np.sin(q - t)), sum_scalar=False
        )
        vec_h = hs._create_vectorized_function(
            0.5, np.array([0.1, 0.2, 0.3, 1.0, 2.0, 3.0]), lambda q, p, t: p ** 2 / 2 - np.cos(q - t), sum_scalar=True
        )
        self.assertEqual(vec_y.shape, (6,))
        self.assertTrue(np.isscalar(vec_h))

        # Dissipation + command callback in solve_ivp_sympext
        hs2 = self._make_nonautonomous_hs()
        visited = []
        sol = hs2.integrate(
            np.array([1.0, 0.5]),
            np.linspace(0, 1.0, 6),
            Parameters(step=0.1, extension=True, omega=5.0, diss=0.5, check_energy=True, display=False),
            command=lambda t, y: visited.append(t),
        )
        self.assertEqual(len(visited), 11)
        self.assertEqual(sol.projection, 'none')
        self.assertTrue(np.isfinite(sol.err))

        # Validation errors in HamSys.integrate
        hs_empty = HamSys(ndof=1)
        with self.assertRaises(ValueError):
            hs_empty.integrate([1.0, 0.0], [0.0, 1.0], Parameters(solver='NotASolver', display=False))
        with self.assertRaises(ValueError):
            hs_empty.integrate([1.0, 0.0], [0.0, 1.0], Parameters(solver='RK45', display=False))
        with self.assertRaises(ValueError):
            hs_empty.integrate([1.0, 0.0], [0.0, 1.0], Parameters(step=0.1, extension=False, display=False))
        hs_no_ham = HamSys(ndof=1, y_dot=lambda t, y: np.array([y[1], -y[0]]))
        with self.assertRaises(ValueError):
            hs_no_ham.integrate([1.0, 0.0], [0.0, 1.0], Parameters(solver='RK45', check_energy=True, display=False))

    def test_symmetric_projection_broyden_fallback(self):
        # Nonlinear pendulum with large step so _fast_mu (max_iter=2) falls back to broyden1
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
            hamiltonian=lambda t, y: y[1] ** 2 / 2 - np.cos(y[0]),
        )
        sol = hs.integrate(
            np.array([1.5, 0.8]),
            np.linspace(0.0, 2.0, 11),
            Parameters(
                step=0.2, extension=True, projection='symmetric', max_iter=2, tol=1e-10,
                check_energy=True, display=False,
            ),
        )
        self.assertEqual(sol.projection, 'symmetric')
        self.assertLess(sol.err, 1e-6)

    @unittest.skipUnless(HAS_SYMPY, "sympy not installed")
    def test_compute_vector_field_time_dependent(self):
        hs = HamSys(ndof=1.5)
        hs.compute_vector_field(lambda q, p, t: p ** 2 / 2 - sp.cos(q - t))
        self.assertTrue(hasattr(hs, 'k_dot'))
        self.assertTrue(np.isscalar(hs.hamiltonian(0.0, np.array([1.0, 0.5]))))
        self.assertTrue(np.isscalar(hs.k_dot(0.0, np.array([1.0, 0.5]))))
        sol = hs.integrate(
            np.array([1.0, 0.5]),
            np.linspace(0, 2.0, 21),
            Parameters(step=0.05, extension=True, check_energy=True, projection='symmetric', display=False),
        )
        self.assertLess(sol.err, 1e-6)


class TestLyapunovAndSaveData(unittest.TestCase):
    def test_compute_lyapunov_axis_and_normalization(self):
        # Two uncoupled 1-DOF linear saddles:
        # Traj 0: q0' = 1*q0, p0' = -1*p0  -> exact Lyapunov exponents [-1, +1]
        # Traj 1: q1' = 2*q1, p1' = -2*p1  -> exact Lyapunov exponents [-2, +2]
        rates = np.array([1.0, 2.0])

        def y_dot_lyap(t, z):
            n = 2
            q, p = z[:n], z[n:2 * n]
            Q = z[2 * n:].reshape(2, 2, n)
            dq = rates * q
            dp = -rates * p
            dQ = np.empty_like(Q)
            dQ[0, :, :] = rates * Q[0, :, :]
            dQ[1, :, :] = -rates * Q[1, :, :]
            return np.concatenate((dq, dp, dQ.ravel()))

        hs = HamSys(ndof=2, y_dot_lyap=y_dot_lyap)
        z0 = np.array([0.1, 0.1, 0.1, 0.1])
        params = Parameters(solver='DOP853', tol=1e-10, display=False)

        # tf is NOT a multiple of reortho_dt (2.7 / 1.0 -> 2 steps -> t = 2.0)
        lyap = hs.compute_lyapunov(tf=2.7, z0=z0, reortho_dt=1.0, params=params)
        self.assertEqual(lyap.shape, (2, 2))
        np.testing.assert_allclose(lyap[:, 0], [-1.0, 1.0], atol=1e-6)
        np.testing.assert_allclose(lyap[:, 1], [-2.0, 2.0], atol=1e-6)

        # Validation errors
        with self.assertRaises(ValueError):
            hs.compute_lyapunov(tf=2.0, z0=z0, reortho_dt=1.0, params=Parameters(solver='BM4', display=False))
        with self.assertRaises(ValueError):
            hs.compute_lyapunov(tf=2.0, z0=np.array([0.1, 0.2, 0.3]), reortho_dt=1.0, params=params)
        with self.assertRaises(ValueError):
            hs.compute_lyapunov(tf=0.5, z0=z0, reortho_dt=1.0, params=params)
        with self.assertRaises(ValueError):
            HamSys(ndof=1).compute_lyapunov(tf=2.0, z0=[0.1, 0.1], reortho_dt=1.0, params=params)

    def test_compute_lyapunov_coupled_multidof_and_symplectic(self):
        # Coupled 2-DOF linear Hamiltonian matrix with known eigenvalues [-3, -1, +1, +3]
        A = np.diag([1.0, 3.0, -1.0, -3.0])
        # Similarity transform by an orthogonal matrix so modes are genuinely coupled
        theta = 0.4
        U = np.array([
            [np.cos(theta), -np.sin(theta), 0.0, 0.0],
            [np.sin(theta), np.cos(theta), 0.0, 0.0],
            [0.0, 0.0, np.cos(theta), -np.sin(theta)],
            [0.0, 0.0, np.sin(theta), np.cos(theta)],
        ])
        J = U @ A @ U.T

        def y_dot_lyap_coupled(t, z):
            y = z[:4]
            Q = z[4:].reshape((4, 4))
            return np.concatenate((J @ y, (J @ Q).ravel()))

        hs = HamSys(ndof=2, y_dot_lyap=y_dot_lyap_coupled)
        # Integrate at fixed point (origin) long enough for O(1/tf) QR basis alignment transient to decay
        lyap = hs.compute_lyapunov(
            tf=200.0, z0=np.zeros(4), reortho_dt=1.0,
            params=Parameters(solver='DOP853', tol=1e-10, display=False), coupled=True,
        )
        self.assertEqual(lyap.shape, (4,))
        np.testing.assert_allclose(lyap, [-3.0, -1.0, 1.0, 3.0], atol=1e-2)
        # Hamiltonian symplectic symmetry: sum of exponents is 0 to solver precision
        self.assertAlmostEqual(float(np.sum(lyap)), 0.0, places=8)

        # Symplectic tangent propagation for 1-DOF saddle q'=q, p'=-p
        def chi_lyap(h, t, z):
            out = z.copy()
            # Exact flow for diagonal linear saddle (splits trivially into q-flow and p-flow)
            out[0] *= np.exp(h)
            out[1] *= np.exp(-h)
            Q = out[2:].reshape((2, 2))
            Q[0, :] *= np.exp(h)
            Q[1, :] *= np.exp(-h)
            out[2:] = Q.ravel()
            return out

        hs_symp = HamSys(ndof=1, chi_lyap=chi_lyap, chi_lyap_star=chi_lyap)
        lyap_s = hs_symp.compute_lyapunov(
            tf=3.0, z0=np.array([0.1, 0.1]), reortho_dt=1.0,
            params=Parameters(solver='BM4', step=0.1, display=False), coupled=True,
        )
        np.testing.assert_allclose(lyap_s, [-1.0, 1.0], atol=1e-10)

    def test_save_data_with_params_mat_and_npz(self):
        hs = HamSys(ndof=1)
        params = Parameters(step=0.1, solver='BM4', display=False)
        with tempfile.TemporaryDirectory() as tmpdir:
            base = Path(tmpdir) / 'test_out'
            mat_path = hs.save_data(params=params, filename=str(base), energy=np.array([1.0, 2.0]))
            self.assertEqual(mat_path.suffix, '.mat')
            loaded = loadmat(mat_path)
            self.assertIn('metadata', loaded)
            self.assertIn('params', loaded)
            self.assertIn('results', loaded)

            npz_path = hs.save_data(
                params=params, filename=str(Path(tmpdir) / 'test_out.npz'), energy=np.array([1.0, 2.0])
            )
            self.assertEqual(npz_path.suffix, '.npz')
            with np.load(npz_path) as data:
                self.assertIn('metadata__ndof', data)
                self.assertIn('params__solver', data)
                np.testing.assert_array_equal(data['results__energy'], np.array([1.0, 2.0]))


class TestUtilities(unittest.TestCase):
    def test_antiderivative_even_and_odd(self):
        for n in (64, 127, 256):
            x = np.linspace(0, 2 * np.pi, n, endpoint=False)
            f = np.cos(x) + 2.0 * np.cos(3 * x)
            expected = np.sin(x) + (2.0 / 3.0) * np.sin(3 * x)
            got = antiderivative(f)
            self.assertEqual(got.shape, f.shape)
            np.testing.assert_allclose(got, expected, atol=1e-12)

        # 2D along axis=0
        x = np.linspace(0, 2 * np.pi, 65, endpoint=False)
        f2d = np.column_stack([np.cos(x), np.sin(x)])
        got2d = antiderivative(f2d, axis=0)
        self.assertEqual(got2d.shape, f2d.shape)
        np.testing.assert_allclose(got2d[:, 0], np.sin(x), atol=1e-12)
        np.testing.assert_allclose(got2d[:, 1], -np.cos(x), atol=1e-12)

        # Mismatched N raises ValueError
        with self.assertRaises(ValueError):
            antiderivative(np.cos(x), N=100)

    def test_compute_msd_nonzero_t0(self):
        # Ballistic motion: x(t) = 2*t, y(t) = 0 -> MSD(dt) = 4 * dt^2
        t0_zero = np.linspace(0.0, 10.0, 101)
        t0_shift = t0_zero + 50.0
        x = (2.0 * t0_zero)[None, :]
        y = np.zeros_like(x)
        sol0 = OdeSolution(t=t0_zero, y=np.vstack([x, y]))
        sol1 = OdeSolution(t=t0_shift, y=np.vstack([x, y]))

        diff0, interp0 = compute_msd(sol0)
        diff1, interp1 = compute_msd(sol1)
        np.testing.assert_allclose(diff0, diff1, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(interp0, interp1, rtol=1e-6, atol=1e-8)
        self.assertAlmostEqual(interp0[0], 2.0, places=4)
        self.assertAlmostEqual(interp0[1], 2.0, places=4)

        # Verify FFT MSD matches exact O(n^2) formula on random multi-trajectory data
        rng = np.random.default_rng(42)
        arr = np.cumsum(rng.standard_normal((5, 80)), axis=-1)
        fft_msd = _msd_1d_fft(arr).mean(axis=0)
        naive_msd = np.array([
            ((arr[:, k:] - arr[:, :-k if k else None]) ** 2).mean() for k in range(arr.shape[1])
        ])
        np.testing.assert_allclose(fft_msd, naive_msd, rtol=1e-12, atol=1e-12)

    def test_cart2sph_sph2cart_and_rotating_2d_3d(self):
        # 2D
        s2 = np.array([1.2, -0.7, 0.5, 1.3])
        np.testing.assert_allclose(sph2cart(cart2sph(s2, dim=2), dim=2), s2, atol=1e-14)
        r2_cart = rotating(s2, 0.4, type='cartesian', dim=2)
        r2_sph = sph2cart(rotating(cart2sph(s2, dim=2), 0.4, type='spherical', dim=2), dim=2)
        np.testing.assert_allclose(r2_cart, r2_sph, atol=1e-13)

        # 3D (previously crashed for type='spherical', dim=3!)
        s3 = np.array([1.3, -0.7, 2.1, -0.4, 1.5, 0.8])
        np.testing.assert_allclose(sph2cart(cart2sph(s3, dim=3), dim=3), s3, atol=1e-14)
        r3_cart = rotating(s3, 0.6, type='cartesian', dim=3)
        r3_sph = sph2cart(rotating(cart2sph(s3, dim=3), 0.6, type='spherical', dim=3), dim=3)
        np.testing.assert_allclose(r3_cart, r3_sph, atol=1e-13)

        # Invalid dim / type
        with self.assertRaises(ValueError):
            cart2sph(s2, dim=4)
        with self.assertRaises(ValueError):
            sph2cart(s2, dim=1)
        with self.assertRaises(ValueError):
            rotating(s2, 0.5, type='cylindrical', dim=2)
        with self.assertRaises(ValueError):
            rotating(s2, 0.5, dim=4)

    def test_field_envelope(self):
        t = np.array([-1.0, 0.0, 0.5, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0])
        te_au = np.array([1.0, 2.0, 1.0])
        env_s = field_envelope(t, te_au, 'sinus')
        np.testing.assert_allclose(env_s, [0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0, 0.0], atol=1e-12)

        env_t = field_envelope(t, te_au, 'trapez')
        np.testing.assert_allclose(env_t, [0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0, 0.0], atol=1e-12)

        env_c = field_envelope(t, te_au, 'const')
        self.assertEqual(env_c.shape, t.shape)
        np.testing.assert_allclose(env_c, np.ones_like(t))
        self.assertEqual(field_envelope(1.5, te_au, 'const'), 1.0)

        # Zero ramp durations should not raise RuntimeWarning or produce NaN
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            env_zero = field_envelope(t, np.array([0.0, 2.0, 0.0]), 'sinus')
            env_zero_t = field_envelope(t, np.array([0.0, 2.0, 0.0]), 'trapez')
            self.assertEqual(len(w), 0)
            self.assertFalse(np.any(np.isnan(env_zero)))
            self.assertFalse(np.any(np.isnan(env_zero_t)))

        with self.assertRaises(ValueError):
            field_envelope(1.0, te_au, 'unknown')

    def test_array_helpers(self):
        v = np.array([[1, 2, 3], [4, 5, 6]])
        np.testing.assert_array_equal(padwrap(v), np.array([[1, 2, 3, 1], [4, 5, 6, 4]]))
        np.testing.assert_array_equal(make_array([1, 2, 3], (1, 3), squeeze=True), np.array([1, 2, 3]))
        np.testing.assert_array_equal(make_array([1, 2, 3], (1, 3), squeeze=False), np.array([[1, 2, 3]]))
        np.testing.assert_array_equal(get_last_elements(v, axis=0), np.array([[4, 5, 6]]))
        self.assertEqual(get_last_elements(v, axis=1).shape, (2, 1))
        np.testing.assert_array_equal(get_last_elements(v, axis=1), np.array([[3], [6]]))

    def test_cart2sph_and_sph2cart_singularity_guards(self):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            s_origin_2d = cart2sph(np.array([0.0, 0.0, 1.0, 2.0]), dim=2)
            self.assertTrue(len(w) >= 1)
            self.assertTrue(np.isnan(s_origin_2d[2]))

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            s_pole_3d = cart2sph(np.array([0.0, 0.0, 1.0, 1.0, 0.0, 0.5]), dim=3)
            self.assertTrue(len(w) >= 1)
            self.assertTrue(np.isfinite(s_pole_3d[3]))
            self.assertTrue(np.isnan(s_pole_3d[4]))

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            c_origin_2d = sph2cart(np.array([0.0, 0.5, 1.0, 1.0]), dim=2)
            self.assertTrue(len(w) >= 1)
            self.assertTrue(np.isnan(c_origin_2d[2]))

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            c_pole_3d = sph2cart(np.array([1.0, 0.0, 0.5, 1.0, 0.2, 0.3]), dim=3)
            self.assertTrue(len(w) >= 1)
            self.assertTrue(np.isnan(c_pole_3d[3]))
            self.assertTrue(np.isfinite(c_pole_3d[5]))


class TestImplicitCustomCorrectorAndDiagnostics(unittest.TestCase):
    def test_implicit_gauss_legendre_orders_and_quadratic_invariants(self):
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
        )
        y0 = np.array([1.2, 0.7])
        for name, expected_ord in (('IM2', 2.0), ('GL4', 4.0), ('GL6', 6.0)):
            def _err(h, _name=name):
                sol = hs.integrate(
                    y0, np.linspace(0.0, 2.0, 6),
                    Parameters(step=h, solver=_name, tol=1e-13, check_energy=True, display=False),
                )
                return float(sol.err)

            _, mean_ord = estimate_order(_err, [0.4, 0.2])
            self.assertGreater(mean_ord, expected_ord - 0.2, msg=f"{name} order={mean_ord}")

        # Exact conservation of quadratic invariant (harmonic oscillator energy + complex psi norm)
        hs_ho = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -y[0]]),
            hamiltonian=lambda t, y: 0.5 * (y[0] ** 2 + y[1] ** 2),
        )
        sol_gl4 = hs_ho.integrate(
            np.array([1.0, 0.5]), np.linspace(0.0, 10.0, 51),
            Parameters(step=0.2, solver='GL4', tol=1e-13, check_energy=True, display=False),
        )
        self.assertLess(sol_gl4.err, 1e-12)

        # Complex btype='psi' with GL4 + backward integration + time-dependent check_energy
        hs_psi = HamSys(
            ndof=1,
            btype='psi',
            y_dot=lambda t, psi: -1j * 1.5 * psi,
            hamiltonian=lambda t, psi: float(1.5 * np.sum(np.abs(psi) ** 2)),
            invariants={'norm': lambda t, psi: float(np.sum(np.abs(psi) ** 2))},
        )
        sol_p = hs_psi.integrate(
            np.array([1.0 + 0.2j]), np.linspace(0.0, 2.0, 21),
            Parameters(step=0.1, solver='GL4', tol=1e-13, check_energy=True, display=False),
        )
        self.assertLess(sol_p.err, 1e-12)
        self.assertLess(sol_p.invariants_err['norm'], 1e-12)

        sol_p_back = hs_psi.integrate(
            sol_p.y[:, -1], np.linspace(2.0, 0.0, 21),
            Parameters(step=0.1, solver='GL4', tol=1e-13, display=False),
        )
        np.testing.assert_allclose(sol_p_back.y[:, -1], np.array([1.0 + 0.2j]), atol=1e-11)

        # Non-autonomous implicit solver with k_dot
        hs_na = HamSys(
            ndof=1.5,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0] - t)]),
            k_dot=lambda t, y: float(np.sin(y[0] - t)),
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0] - t)),
        )
        sol_na = hs_na.integrate(
            np.array([1.0, 0.5]), np.linspace(0.0, 2.0, 21),
            Parameters(step=0.1, solver='GL4', tol=1e-13, check_energy=True, display=False),
        )
        self.assertLess(sol_na.err, 1e-7)

    def test_custom_from_coefficients_and_verlet_corrector(self):
        with self.assertRaises(ValueError):
            SymplecticIntegrator.from_coefficients([0.3, 0.3], 0.1)

        custom_verlet = SymplecticIntegrator.from_coefficients([0.5], 0.1, name='my_verlet')
        eps = 1e-4
        hs = HamSys(
            ndof=1,
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - eps * np.cos(y[0])),
        )
        hs.set_separable_splitting(lambda p: p, lambda t, q: eps * np.sin(q))

        y0 = np.array([1.2, 0.7])
        t_eval = np.linspace(0.0, 4.0, 21)
        sol_unproc = hs.integrate(
            y0, t_eval, Parameters(step=0.2, solver=custom_verlet, check_energy=True, display=False)
        )

        proc, proc_inv = make_verlet_corrector(lambda p: p, lambda t, q: eps * np.sin(q))
        proc_verlet = SymplecticIntegrator('Verlet', 0.2, processor=proc, processor_inv=proc_inv)
        sol_proc = hs.integrate(y0, t_eval, Parameters(step=0.2, solver=proc_verlet, check_energy=True, display=False))
        # Wisdom-Holman corrector improves near-integrable Verlet by >100x
        self.assertLess(sol_proc.err, sol_unproc.err / 100.0)

        # Custom integrator serializes cleanly in save_data
        with tempfile.TemporaryDirectory() as tmpdir:
            p = hs.save_data(
                params=Parameters(step=0.2, solver=custom_verlet, display=False),
                filename=str(Path(tmpdir) / 'c.npz'),
                err=sol_unproc.err,
            )
            self.assertTrue(p.exists())

    def test_check_symplecticity_and_estimate_order(self):
        chi, chi_star = make_separable_chi(lambda p: p, lambda t, q: np.sin(q))
        integ = SymplecticIntegrator('BM4', 0.1)
        symp_err = check_symplecticity(
            lambda h, t, y: integ._integrate_onestep(t, y, chi, chi_star)[1], 0.0, [1.2, 0.7], 0.1
        )
        self.assertLess(symp_err, 1e-8)

        # Non-symplectic explicit Euler map fails symplecticity check
        euler_err = check_symplecticity(
            lambda h, t, y: np.array([y[0] + h * y[1], y[1] - h * np.sin(y[0])]), 0.0, [1.2, 0.7], 0.1
        )
        self.assertGreater(euler_err, 1e-3)

        # Complex btype='psi' symplectic rotation exp(-i*h)*psi
        psi_err = check_symplecticity(lambda h, t, psi: np.exp(-1j * h) * psi, 0.0, [1.0 + 0.5j], 0.2, btype='psi')
        self.assertLess(psi_err, 1e-8)

        orders, mean_ord = estimate_order(lambda h: 3.5 * h ** 4, [0.4, 0.2, 0.1])
        np.testing.assert_allclose(orders, [4.0, 4.0], atol=1e-12)
        self.assertAlmostEqual(mean_ord, 4.0, places=12)

    def test_invariants_exact_t_eval_and_streaming_mode(self):
        # 2D isotropic harmonic oscillator: angular momentum Lz = x*py - y*px is conserved
        hs = HamSys(
            ndof=2,
            y_dot=lambda t, y: np.array([y[2], y[3], -y[0], -y[1]]),
            hamiltonian=lambda t, y: 0.5 * float(np.sum(y ** 2)),
            invariants={'Lz': lambda t, y: float(y[0] * y[3] - y[1] * y[2])},
        )
        hs.set_separable_splitting(lambda p: p, lambda t, q: q)
        y0 = np.array([1.0, 0.2, 0.0, 1.3])

        # Non-uniform t_eval with exact_t_eval=True across all 3 symplectic solvers
        t_nonunif = np.array([0.0, 0.123456, 0.789012, 1.5])
        for params in (
            Parameters(step=0.1, solver='BM4', extension=False, check_energy=True, display=False),
            Parameters(step=0.1, solver='BM4', extension=True, omega=10.0, check_energy=True, display=False),
            Parameters(step=0.1, solver='GL4', tol=1e-13, check_energy=True, display=False),
        ):
            sol = hs.integrate(y0, t_nonunif, params, exact_t_eval=True)
            np.testing.assert_allclose(sol.t, t_nonunif, atol=1e-15)
            # Exact analytic solution for x(t) = x0 cos(t) + px0 sin(t)
            expected_x = y0[0] * np.cos(t_nonunif) + y0[2] * np.sin(t_nonunif)
            np.testing.assert_allclose(sol.y[0], expected_x, atol=1e-5)
            self.assertLess(sol.invariants_err['Lz'], 1e-6)

        # Streaming mode (store_trajectory=False): stores only endpoints while tracking events, err, invariants
        def x_cross(t, y):
            return y[0]
        x_cross.direction = -1

        for params in (
            Parameters(step=0.05, solver='BM4', extension=False, check_energy=True, display=False),
            Parameters(step=0.05, solver='BM4', extension=True, omega=10.0, check_energy=True, display=False),
            Parameters(step=0.05, solver='GL4', tol=1e-12, check_energy=True, display=False),
        ):
            sol_stream = hs.integrate(y0, np.linspace(0.0, 4.0, 401), params, events=x_cross, store_trajectory=False)
            self.assertEqual(sol_stream.y.shape, (4, 2))
            self.assertEqual(len(sol_stream.t), 2)
            self.assertAlmostEqual(sol_stream.t_events[0][0], np.pi / 2, places=5)
            self.assertLess(sol_stream.err, 1e-4)
            self.assertLess(sol_stream.invariants_err['Lz'], 1e-5)

    def test_vectorized_events_and_multi_terminal_ordering(self):
        # 3 independent harmonic oscillators with frequencies w = [1, 2, 3]
        w = np.array([1.0, 2.0, 3.0])
        hs = HamSys(ndof=3)
        hs.set_separable_splitting(lambda p: p, lambda t, q: (w ** 2) * q)
        y0 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])

        def vec_q_zero(t, y):
            return y[:3]
        vec_q_zero.direction = -1

        sol = hs.integrate(
            y0, np.linspace(0.0, 2.0, 21),
            Parameters(step=0.05, solver='BM4', extension=False, display=False),
            events=vec_q_zero,
        )
        # First negative-going crossing of cos(w_k * t) is at pi / (2 * w_k)
        self.assertEqual(len(sol.t_events[0]), 3)
        for k in range(3):
            self.assertAlmostEqual(sol.t_events[0][k][0], np.pi / (2.0 * w[k]), places=5)

        # Multi-event terminal ordering: late event listed BEFORE early event in the same step
        # Constant velocity q(t) = t on [0, 1] with step=1.0 -> crosses 0.8 (late) and 0.3 (early) in same step
        hs_lin = HamSys(ndof=1, y_dot=lambda t, y: np.array([1.0, 0.0]))
        hs_lin.set_separable_splitting(lambda p: np.ones_like(p), lambda t, q: np.zeros_like(q))

        def ev_late(t, y):
            return y[0] - 0.8
        ev_late.terminal = True

        def ev_early(t, y):
            return y[0] - 0.3
        ev_early.terminal = True

        sol_ord = hs_lin.integrate(
            np.array([0.0, 1.0]), np.array([0.0, 1.0]),
            Parameters(step=1.0, solver='Verlet', extension=False, display=False),
            events=[ev_late, ev_early],
        )
        # ev_early (at 0.3) must fire and suppress ev_late (at 0.8)
        self.assertEqual(len(sol_ord.t_events[0]), 0)
        self.assertEqual(len(sol_ord.t_events[1]), 1)
        self.assertAlmostEqual(sol_ord.t_events[1][0], 0.3, places=10)

    def test_psi_helpers_and_backend_functional_path(self):
        hs_psi = HamSys(ndof=1, btype='psi')
        y_dot_val = hs_psi._create_psi_function(0.0, np.array([1.0 + 2.0j]), lambda p, pc, t: -1j * p, scalar=False)
        h_val = hs_psi._create_psi_function(0.0, np.array([1.0 + 2.0j]), lambda p, pc, t: p * pc, scalar=True)
        np.testing.assert_allclose(y_dot_val, np.array([2.0 - 1.0j]))
        self.assertAlmostEqual(h_val, 5.0)

        vec_ydot = hs_psi._create_psi_vectorized_function(
            0.0, np.array([1.0 + 0j, 0.0 + 1.0j]), lambda p, pc, t: -1j * p, sum_scalar=False
        )
        np.testing.assert_allclose(vec_ydot, np.array([-1j, 1.0 + 0j]))

        # Backend helpers
        self.assertIs(get_array_module(np.array([1.0])), np)
        self.assertIs(get_array_module(backend='numpy'), np)
        with self.assertRaises(ValueError):
            get_array_module(backend='unknown_backend')
        np.testing.assert_array_equal(to_numpy([1, 2, 3]), np.array([1, 2, 3]))

        # Verify immutable/functional array path in solve_ivp_sympext matches mutable NumPy path
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
        )
        y0 = np.array([1.2, 0.7])
        t_eval = np.linspace(0.0, 1.0, 11)
        params = Parameters(step=0.1, extension=True, omega=10.0, diss=0.2, check_energy=True, display=False)
        sol_mut = hs.integrate(y0, t_eval, params)
        with mock.patch('pyhamsys.solvers.is_immutable_array', return_value=True):
            sol_imm = hs.integrate(y0, t_eval, params)
        np.testing.assert_allclose(sol_imm.y, sol_mut.y, atol=1e-13)
        self.assertAlmostEqual(sol_imm.err, sol_mut.err, places=13)

    @unittest.skipUnless(HAS_SYMPY, "sympy not installed")
    def test_compute_vector_field_psi_symbolic(self):
        hs = HamSys(ndof=1, btype='psi')
        hs.compute_vector_field(lambda psi, psic, t: 1.5 * psi * psic)
        sol = hs.integrate(
            np.array([1.0 + 0.0j]),
            np.linspace(0.0, 2.0, 21),
            Parameters(step=0.05, solver='GL4', tol=1e-13, check_energy=True, display=False),
        )
        np.testing.assert_allclose(sol.y[0, -1], np.exp(-1j * 3.0), atol=1e-6)
        self.assertLess(sol.err, 1e-12)


class TestDisplaySpeedEnsembleAndPlotting(unittest.TestCase):
    def test_format_duration_and_tty_safe_formatter(self):
        self.assertIn('us', format_duration(2.5e-4))
        self.assertIn('ms', format_duration(0.045))
        self.assertIn('s', format_duration(3.25))
        self.assertIn('m', format_duration(125.0))
        self.assertIn('h', format_duration(3725.0))

        fmt = CustomFormatter()
        rec = logging.LogRecord('pyhamsys', logging.INFO, '', 0, 'hello', (), None)
        with mock.patch.dict('os.environ', {'NO_COLOR': '1'}):
            rendered = fmt.format(rec)
            self.assertNotIn('\033[', rendered)
            self.assertIn('hello', rendered)

    def test_repr_summary_and_progress_bar(self):
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
            hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
            invariants={'dummy': lambda t, y: 1.0},
        )
        self.assertIn("HamSys(ndof=1", repr(hs))
        self.assertIn("y_dot", repr(hs))
        self.assertIn("dummy", repr(hs))

        import io

        buf = io.StringIO()
        with mock.patch('sys.stderr', buf):
            sol = hs.integrate(
                np.array([1.2, 0.5]),
                np.linspace(0.0, 1.0, 11),
                Parameters(step=0.1, extension=True, check_energy=True, progress=True, display=False),
            )
        self.assertIn('100.0%', buf.getvalue())
        summary = str(sol)
        self.assertIn('OdeSolution(', summary)
        self.assertIn('energy_err', summary)
        self.assertIn('invariants', summary)
        self.assertIn('timing', summary)
        self.assertTrue(hasattr(sol, 'wall_time'))

    def test_implicit_simplified_newton_lu_on_stiff_system(self):
        # Fast harmonic oscillator omega = 20 with large step h = 0.2 -> h * omega = 4 > 1
        # Fixed-point iteration diverges/fails, exercising simplified Newton-LU path!
        w = 20.0
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([w * y[1], -w * y[0]]),
            hamiltonian=lambda t, y: 0.5 * w * (y[0] ** 2 + y[1] ** 2),
        )
        sol = hs.integrate(
            np.array([1.0, 0.0]),
            np.linspace(0.0, 2.0, 11),
            Parameters(step=0.2, solver='GL6', tol=1e-12, check_energy=True, display=False),
        )
        self.assertLess(sol.err, 1e-12)

    def test_integrate_ensemble_and_numba_guard(self):
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -y[0]]),
            hamiltonian=lambda t, y: 0.5 * (y[0] ** 2 + y[1] ** 2),
        )
        hs.set_separable_splitting(lambda p: p, lambda t, q: q)
        ics = [np.array([float(k), 0.0]) for k in (1.0, 2.0, 3.0)]
        t_eval = np.linspace(0.0, 1.0, 11)
        params = Parameters(step=0.05, solver='BM4', check_energy=True, display=False)

        sols_seq = hs.integrate_ensemble(ics, t_eval, params, max_workers=1)
        sols_thr = hs.integrate_ensemble(ics, t_eval, params, max_workers=2, executor='thread')
        self.assertEqual(len(sols_seq), 3)
        self.assertEqual(len(sols_thr), 3)
        for s1, s2 in zip(sols_seq, sols_thr):
            np.testing.assert_allclose(s1.y, s2.y, atol=1e-14)
            self.assertLess(s1.err, 1e-6)

        with self.assertRaises(ValueError):
            hs.integrate_ensemble(ics, t_eval, params, executor='invalid')

        # Numba guard (unless numba is installed)
        try:
            import numba  # noqa: F401
        except ImportError:
            with self.assertRaises(ImportError):
                make_numba_symplectic_stepper(SymplecticIntegrator('BM4', 0.1), lambda h, t, y: y, lambda h, t, y: y)

    def test_plotting_helpers_with_mock_matplotlib(self):
        hs = HamSys(
            ndof=1,
            y_dot=lambda t, y: np.array([y[1], -y[0]]),
            hamiltonian=lambda t, y: 0.5 * (y[0] ** 2 + y[1] ** 2),
            invariants={'H': lambda t, y: 0.5 * (y[0] ** 2 + y[1] ** 2)},
        )
        sol = hs.integrate(
            np.array([1.0, 0.0]),
            np.linspace(0.0, 2.0, 21),
            Parameters(step=0.1, solver='GL4', check_energy=True, display=False),
        )
        fake_fig = mock.MagicMock()
        fake_ax = mock.MagicMock()
        fake_ax.figure = fake_fig
        fake_plt = mock.MagicMock()
        fake_plt.subplots.return_value = (fake_fig, fake_ax)

        with mock.patch('pyhamsys.plotting._import_pyplot', return_value=fake_plt):
            fig, ax = plot_phase_space(sol, mod=2 * np.pi)
            self.assertIs(fig, fake_fig)
            self.assertIs(ax, fake_ax)
            self.assertTrue(fake_ax.plot.called)

            plot_energy_error(sol, hs, log=True)
            self.assertTrue(fake_ax.semilogy.called)

            plot_invariants(sol, hs, log=False)
            self.assertTrue(fake_ax.legend.called)

            sol_psi = OdeSolution(t=np.linspace(0, 1, 5), y=np.ones((8, 5), dtype=np.complex128))
            plot_wavefunction(sol_psi, np.linspace(-1, 1, 8), mode='heatmap')
            self.assertTrue(fake_ax.pcolormesh.called)
            plot_wavefunction(sol_psi, np.linspace(-1, 1, 8), mode='snapshots')
            with self.assertRaises(ValueError):
                plot_wavefunction(sol_psi, np.linspace(-1, 1, 8), mode='invalid')


if __name__ == '__main__':
    unittest.main()
