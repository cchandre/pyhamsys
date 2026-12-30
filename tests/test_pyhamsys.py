import dataclasses
import logging
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock
import warnings
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import pyhamsys
from pyhamsys import (
    ALL_METHODS,
    BACKENDS,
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
    available_backends,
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
    make_jax_symp_solver,
    make_jax_sympext_solver,
    make_numba_separable_stepper,
    make_numba_symplectic_stepper,
    make_numba_sympext_stepper,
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


def _picklable_dT_dp(p):
    return p


def _picklable_dV_dq(t, q):
    return np.sin(q)


def _picklable_pend_ydot(t, y):
    return np.array([y[1], -np.sin(y[0])])


def _picklable_pend_ham(t, y):
    return 0.5 * y[1] ** 2 - np.cos(y[0])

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

    def test_merged_separable_matches_unmerged_and_reduces_evals(self):
        eps = 0.25
        for order in ('drift-kick', 'kick-drift'):
            calls_merged = [0]
            calls_unmerged = [0]

            def dT_dp(p):
                return p

            def dV_dq_m(t, q):
                calls_merged[0] += 1
                return -eps * (np.sin(q - t) + np.sin(q))

            def dV_dq_u(t, q):
                calls_unmerged[0] += 1
                return -eps * (np.sin(q - t) + np.sin(q))

            def dV_dt(t, q):
                return eps * float(np.sum(np.sin(q - t)))

            chi_m, chi_star_m = make_separable_chi(dT_dp, dV_dq_m, dV_dt=dV_dt, order=order)
            chi_u, chi_star_u = make_separable_chi(dT_dp, dV_dq_u, dV_dt=dV_dt, order=order)
            y0 = np.array([0.4, 1.1, 0.2, -0.3, 0.0])
            t_eval = np.linspace(0.0, 1.0, 11)
            params = Parameters(step=0.05, solver='BM4', display=False)

            sol_m = solve_ivp_symp(chi_m, chi_star_m, (0.0, 1.0), y0, t_eval=t_eval, params=params)
            # Wrap chi_u so merged path is bypassed and unmerged chi/chi_star sequence runs
            sol_u = solve_ivp_symp(
                lambda h, t, y: chi_u(h, t, y),
                lambda h, t, y: chi_star_u(h, t, y),
                (0.0, 1.0),
                y0,
                t_eval=t_eval,
                params=params,
            )
            np.testing.assert_allclose(sol_m.y, sol_u.y, atol=1e-13)
            self.assertLess(calls_merged[0], int(0.6 * calls_unmerged[0]))

    def test_merged_extended_matches_unmerged_and_reduces_evals(self):
        eps = 0.05
        # Autonomous system (both y1 and y2 adjacent updates merge)
        calls_auto_m = [0]
        calls_auto_u = [0]

        def ydot_auto_m(t, y):
            calls_auto_m[0] += 1
            return np.array([y[1], -np.sin(y[0])])

        def ydot_auto_u(t, y):
            calls_auto_u[0] += 1
            return np.array([y[1], -np.sin(y[0])])

        hs_auto_m = HamSys(ndof=1, y_dot=ydot_auto_m, hamiltonian=lambda t, y: 0.5 * y[1] ** 2 - np.cos(y[0]))
        hs_auto_u = HamSys(ndof=1, y_dot=ydot_auto_u, hamiltonian=lambda t, y: 0.5 * y[1] ** 2 - np.cos(y[0]))
        t_eval = np.linspace(0.0, 2.0, 21)
        y0 = np.array([0.8, 0.3])
        sol_am = hs_auto_m.integrate(
            y0, t_eval, Parameters(step=0.05, solver='BM4', extension=True, projection='midpoint', display=False)
        )
        # omega=0.0 produces identical mathematical flow (cos(0)=1, sin(0)=0) via unmerged path
        sol_au = hs_auto_u.integrate(
            y0, t_eval, Parameters(step=0.05, solver='BM4', extension=True, omega=0.0, projection='midpoint',
                                   display=False)
        )
        np.testing.assert_allclose(sol_am.y, sol_au.y, atol=1e-13)
        self.assertLess(calls_auto_m[0], int(0.6 * calls_auto_u[0]))

        # Non-autonomous system with symmetric projection (warm-started _refine_mu + merged stages)
        calls_na_m = [0]
        calls_na_u = [0]

        def ydot_na_m(t, y):
            calls_na_m[0] += 1
            return np.array([y[1], eps * (np.sin(y[0] - t) + np.sin(y[0]))])

        def ydot_na_u(t, y):
            calls_na_u[0] += 1
            return np.array([y[1], eps * (np.sin(y[0] - t) + np.sin(y[0]))])

        def kdot_na(t, y):
            return -eps * np.sin(y[0] - t)

        def ham_na(t, y):
            return 0.5 * y[1] ** 2 + eps * (np.cos(y[0] - t) + np.cos(y[0]))

        hs_na_m = HamSys(ndof=1.5, y_dot=ydot_na_m, k_dot=kdot_na, hamiltonian=ham_na)
        hs_na_u = HamSys(ndof=1.5, y_dot=ydot_na_u, k_dot=kdot_na, hamiltonian=ham_na)
        sol_nm = hs_na_m.integrate(
            y0, t_eval,
            Parameters(step=0.05, solver='BM4', extension=True, projection='symmetric', check_energy=True,
                       display=False),
        )
        sol_nu = hs_na_u.integrate(
            y0, t_eval,
            Parameters(step=0.05, solver='BM4', extension=True, omega=0.0, projection='symmetric', check_energy=True,
                       display=False),
        )
        np.testing.assert_allclose(sol_nm.y, sol_nu.y, atol=1e-10)
        self.assertLess(sol_nm.err, 1e-9)
        self.assertLess(calls_na_m[0], int(0.8 * calls_na_u[0]))

    def test_yk_dot_combined_hook_across_solvers(self):
        eps = 0.05

        def y_dot(t, y):
            return np.array([y[1], eps * (np.sin(y[0] - t) + np.sin(y[0]))])

        def k_dot(t, y):
            return -eps * np.sin(y[0] - t)

        def yk_dot(t, y):
            s = np.sin(y[0] - t)
            return np.array([y[1], eps * (s + np.sin(y[0]))]), -eps * float(s)

        def ham(t, y):
            return 0.5 * y[1] ** 2 + eps * (np.cos(y[0] - t) + np.cos(y[0]))

        hs_sep = HamSys(ndof=1.5, y_dot=y_dot, k_dot=k_dot, hamiltonian=ham)
        hs_comb = HamSys(ndof=1.5, y_dot=y_dot, yk_dot=yk_dot, hamiltonian=ham)
        self.assertIn('yk_dot', repr(hs_comb))

        y0 = np.array([0.7, 0.25])
        t_eval = np.linspace(0.0, 2.0, 21)
        for p in (
            Parameters(
                step=0.05, solver='BM4', extension=True, projection='midpoint', check_energy=True, display=False
            ),
            Parameters(
                step=0.05, solver='BM4', extension=True, projection='symmetric', check_energy=True, display=False
            ),
            Parameters(step=0.1, solver='GL6', check_energy=True, tol=1e-13, display=False),
            Parameters(step=0.1, solver='DOP853', check_energy=True, tol=1e-11, display=False),
        ):
            s1 = hs_sep.integrate(y0, t_eval, p)
            s2 = hs_comb.integrate(y0, t_eval, p)
            np.testing.assert_allclose(s1.y, s2.y, atol=1e-13)
            np.testing.assert_allclose(s1.k, s2.k, atol=1e-13)
            self.assertAlmostEqual(float(s1.err), float(s2.err), places=12)

    def test_gl_collocation_extrapolation_and_rhs_reduction(self):
        for name in ('IM2', 'GL4', 'GL6'):
            integ = ImplicitSymplecticIntegrator(name, 0.1)
            # Verify Lagrange extrapolation matrix E is exact for polynomials up to degree s - 1
            for deg in range(integ.nstages):
                vals_prev = integ.c ** deg
                vals_next_expected = (1.0 + integ.c) ** deg
                np.testing.assert_allclose(integ.E @ vals_prev, vals_next_expected, atol=1e-13)

        # Verify warm-started GL6 matches cold-started GL6 and uses fewer RHS evaluations
        calls_warm = [0]
        calls_cold = [0]

        def ydot_warm(t, y):
            calls_warm[0] += 1
            return np.array([y[1], -np.sin(y[0])])

        def ydot_cold(t, y):
            calls_cold[0] += 1
            return np.array([y[1], -np.sin(y[0])])

        y0 = np.array([1.0, 0.2])
        t_eval = np.linspace(0.0, 4.0, 41)
        params = Parameters(step=0.1, solver='GL6', tol=1e-13, display=False)
        sol_warm = solve_ivp_symp_implicit(ydot_warm, (0.0, 4.0), y0, params=params, t_eval=t_eval)

        integ = ImplicitSymplecticIntegrator('GL6', 0.1, tol=1e-13)
        y_curr = y0.copy()
        t_curr = 0.0
        for _ in range(40):
            t_curr, y_curr = integ._integrate_onestep(t_curr, y_curr, ydot_cold)

        np.testing.assert_allclose(sol_warm.y[:, -1], y_curr, atol=1e-12)
        self.assertLess(calls_warm[0], calls_cold[0])


def _make_fake_numba():
    def _njit(fn=None, **kwargs):
        def _wrap(func):
            def _wrapped(*args, **kw):
                return func(*args, **kw)
            _wrapped._is_numba_dispatcher = True
            return _wrapped
        return _wrap(fn) if fn is not None else _wrap

    return SimpleNamespace(njit=_njit)


def _make_fake_jax():
    def _jit(fn):
        return fn

    def _fori_loop(lower, upper, body_fun, init_val):
        val = init_val
        for i in range(int(lower), int(upper)):
            val = body_fun(i, val)
        return val

    def _while_loop(cond_fun, body_fun, init_val):
        val = init_val
        while bool(cond_fun(val)):
            val = body_fun(val)
        return val

    def _scan(f, init, xs):
        carry = init
        ys = []
        for x in xs:
            carry, y = f(carry, x)
            ys.append(y)
        if not ys:
            return carry, np.empty((0,))
        if isinstance(ys[0], tuple):
            n_fields = len(ys[0])
            stacked = tuple(np.stack([item[k] for item in ys], axis=0) for k in range(n_fields))
            return carry, stacked
        return carry, np.stack(ys, axis=0)

    def _vmap(fn, in_axes=(None, 0)):
        def _vmapped(*args):
            n_batch = None
            for arg, ax in zip(args, in_axes):
                if ax is not None:
                    n_batch = len(arg)
                    break
            assert n_batch is not None
            outs = []
            for b in range(n_batch):
                call_args = [arg if ax is None else arg[b] for arg, ax in zip(args, in_axes)]
                outs.append(fn(*call_args))
            if isinstance(outs[0], tuple):
                return tuple(np.stack([o[k] for o in outs], axis=0) for k in range(len(outs[0])))
            return np.stack(outs, axis=0)
        return _vmapped

    lax = SimpleNamespace(fori_loop=_fori_loop, while_loop=_while_loop, scan=_scan)
    cfg = SimpleNamespace(jax_enable_x64=True)
    jax = SimpleNamespace(jit=_jit, vmap=_vmap, lax=lax, config=cfg)
    return jax, np, lax


class _FakeCuPyArray(np.ndarray):
    def get(self):
        return np.asarray(self).copy()


_FakeCuPyArray.__module__ = 'cupy._core.core'


def _make_fake_cupy():
    def _wrap(arr):
        if isinstance(arr, np.ndarray):
            return arr.view(_FakeCuPyArray)
        return arr

    cp = SimpleNamespace(
        float64=np.float64,
        complex128=np.complex128,
        asarray=lambda a, dtype=None: _wrap(np.asarray(a, dtype=dtype)),
        zeros=lambda shape, dtype=np.float64: _wrap(np.zeros(shape, dtype=dtype)),
        empty=lambda shape, dtype=np.float64: _wrap(np.empty(shape, dtype=dtype)),
        tile=lambda a, reps: _wrap(np.tile(np.asarray(a), reps)),
        concatenate=lambda seq, axis=0: _wrap(np.concatenate([np.asarray(x) for x in seq], axis=axis)),
        reshape=lambda a, shape: _wrap(np.reshape(np.asarray(a), shape)),
        result_type=np.result_type,
        linalg=SimpleNamespace(norm=lambda x: np.linalg.norm(np.asarray(x))),
    )
    return cp


class TestAccelerationBackends(unittest.TestCase):
    def test_backend_validation_and_missing_optional_imports(self):
        self.assertEqual(BACKENDS, ('numpy', 'numba', 'jax', 'cupy'))
        avail = available_backends()
        self.assertTrue(avail['numpy'])
        for key in ('numba', 'jax', 'cupy'):
            self.assertIn(key, avail)
            self.assertIsInstance(avail[key], bool)

        with self.assertRaises(ValueError):
            Parameters(step=0.1, backend='unknown')

        hs = HamSys(ndof=1, y_dot=_picklable_pend_ydot, hamiltonian=_picklable_pend_ham)
        hs.set_separable_splitting(_picklable_dT_dp, _picklable_dV_dq)
        y0 = np.array([0.8, 0.2])
        t_eval = np.linspace(0.0, 0.5, 6)

        with mock.patch('pyhamsys.accelerate.importlib.import_module', side_effect=ImportError('missing')):
            for bname in ('numba', 'jax', 'cupy'):
                with self.assertRaises(ImportError):
                    hs.integrate(y0, t_eval, Parameters(step=0.1, solver='BM4', backend=bname, display=False))
                with self.assertRaises(ImportError):
                    hs.integrate(
                        y0, t_eval, Parameters(step=0.1, solver='BM4', extension=True, backend=bname, display=False)
                    )

    def test_numba_backend_separable_general_and_extended(self):
        fake_nb = _make_fake_numba()
        eps = 0.05
        y0 = np.array([0.7, 0.25])
        t_eval = np.linspace(0.0, 1.5, 16)

        def dT_dp(p):
            return p

        def dV_dq(t, q):
            return -eps * (np.sin(q - t) + np.sin(q))

        def dV_dt(t, q):
            return eps * float(np.sum(np.sin(q - t)))

        def y_dot(t, y):
            return np.array([y[1], eps * (np.sin(y[0] - t) + np.sin(y[0]))])

        def k_dot(t, y):
            return -eps * float(np.sin(y[0] - t))

        def yk_dot(t, y):
            s = np.sin(y[0] - t)
            return np.array([y[1], eps * (s + np.sin(y[0]))]), -eps * float(s)

        def ham(t, y):
            return 0.5 * y[1] ** 2 + eps * (np.cos(y[0] - t) + np.cos(y[0]))

        with (
            mock.patch('pyhamsys.accelerate._import_numba', return_value=fake_nb),
            mock.patch('pyhamsys.solvers._import_numba', return_value=fake_nb),
        ):
            # 1) Separable drift-kick and kick-drift (non-autonomous with k)
            for order in ('drift-kick', 'kick-drift'):
                hs_sep = HamSys(ndof=1.5, hamiltonian=ham)
                hs_sep.set_separable_splitting(dT_dp, dV_dq, dV_dt=dV_dt, order=order)
                s_np = hs_sep.integrate(
                    y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, display=False)
                )
                s_nb = hs_sep.integrate(
                    y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, backend='numba', display=False)
                )
                np.testing.assert_allclose(s_nb.y, s_np.y, atol=1e-13)
                np.testing.assert_allclose(s_nb.k, s_np.k, atol=1e-13)

            # 2) Direct standalone Numba factories
            integ = SymplecticIntegrator('BM4', 0.05)
            sep_stepper = make_numba_separable_stepper(integ, dT_dp, dV_dq, dV_dt=dV_dt)
            y_end = sep_stepper(0.0, np.array([0.7, 0.25, 0.0]), 10)
            self.assertEqual(y_end.shape, (3,))

            ext_stepper = make_numba_sympext_stepper(integ, _picklable_pend_ydot, 2, projection='midpoint')
            ye_end, dist = ext_stepper(0.0, np.tile(y0, 2), 10)
            self.assertEqual(ye_end.shape, (4,))
            self.assertGreaterEqual(dist, 0.0)

            # 3) Extended phase space (midpoint, symmetric, omega, diss, yk_dot, streaming)
            hs_ext = HamSys(ndof=1.5, y_dot=y_dot, k_dot=k_dot, yk_dot=yk_dot, hamiltonian=ham)
            for p_kwargs in (
                dict(projection='midpoint', check_energy=True),
                dict(projection='symmetric', check_energy=True),
                dict(omega=10.0, check_energy=True),
                dict(omega=10.0, diss=0.5, check_energy=False),
            ):
                p_np = Parameters(step=0.05, solver='BM4', extension=True, display=False, **p_kwargs)
                p_nb = Parameters(step=0.05, solver='BM4', extension=True, backend='numba', display=False, **p_kwargs)
                s_np = hs_ext.integrate(y0, t_eval, p_np)
                s_nb = hs_ext.integrate(y0, t_eval, p_nb)
                np.testing.assert_allclose(s_nb.y, s_np.y, atol=1e-11)
                if p_kwargs.get('check_energy'):
                    np.testing.assert_allclose(s_nb.k, s_np.k, atol=1e-11)

            # 4) Streaming mode (store_trajectory=False)
            s_stream = hs_ext.integrate(
                y0, t_eval,
                Parameters(
                    step=0.05, solver='BM4', extension=True, projection='midpoint',
                    check_energy=True, backend='numba', display=False,
                ),
                store_trajectory=False,
            )
            self.assertEqual(s_stream.y.shape, (2, 2))
            self.assertLess(s_stream.err, 1e-8)

    def test_jax_backend_scan_fori_and_vmap_ensemble(self):
        fake_jax, fake_jnp, fake_lax = _make_fake_jax()
        eps = 0.05
        y0 = np.array([0.7, 0.25])
        t_eval = np.linspace(0.0, 1.5, 16)

        def dT_dp(p):
            return p

        def dV_dq(t, q):
            return -eps * (np.sin(q - t) + np.sin(q))

        def dV_dt(t, q):
            return eps * np.sum(np.sin(q - t))

        def y_dot(t, y):
            return np.array([y[1], eps * (np.sin(y[0] - t) + np.sin(y[0]))])

        def yk_dot(t, y):
            s = np.sin(y[0] - t)
            return np.array([y[1], eps * (s + np.sin(y[0]))]), -eps * s

        def ham(t, y):
            return 0.5 * y[1] ** 2 + eps * (np.cos(y[0] - t) + np.cos(y[0]))

        with (
            mock.patch('pyhamsys.accelerate._import_jax', return_value=(fake_jax, fake_jnp, fake_lax)),
            mock.patch('pyhamsys.solvers._import_jax', return_value=(fake_jax, fake_jnp, fake_lax)),
            mock.patch('pyhamsys.hamsys._import_jax', return_value=(fake_jax, fake_jnp, fake_lax)),
        ):
            # 1) Separable drift-kick & kick-drift via jax.lax.scan
            hs_sep = HamSys(ndof=1.5, hamiltonian=ham)
            hs_sep.set_separable_splitting(dT_dp, dV_dq, dV_dt=dV_dt, order='drift-kick')
            s_np = hs_sep.integrate(y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, display=False))
            s_jx = hs_sep.integrate(
                y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, backend='jax', display=False)
            )
            np.testing.assert_allclose(s_jx.y, s_np.y, atol=1e-13)
            np.testing.assert_allclose(s_jx.k, s_np.k, atol=1e-13)

            # 2) Direct standalone JAX factories
            integ = SymplecticIntegrator('BM4', 0.05)
            eval_idx = np.arange(0, 11, dtype=np.intp)
            j_symp = make_jax_symp_solver(integ, hs_sep.chi, hs_sep.chi_star, eval_idx, 10)
            tj, yj = j_symp(0.0, np.array([0.7, 0.25, 0.0]))
            self.assertEqual(yj.shape, (3, 11))
            self.assertEqual(tj.shape, (11,))

            # 3) Extended phase space (midpoint, symmetric, omega, streaming)
            hs_ext = HamSys(ndof=1.5, y_dot=y_dot, yk_dot=yk_dot, hamiltonian=ham)
            j_ext = make_jax_sympext_solver(integ, hs_ext, 2, eval_idx, 10, check_energy=True)
            tje, yje, dj = j_ext(0.0, np.array([0.7, 0.25, 0.7, 0.25, 0.0]))
            self.assertEqual(yje.shape, (5, 11))
            self.assertEqual(tje.shape, (11,))
            self.assertGreaterEqual(float(dj), 0.0)

            for p_kwargs in (
                dict(projection='midpoint', check_energy=True),
                dict(projection='symmetric', check_energy=True),
                dict(omega=10.0, check_energy=True),
            ):
                p_np = Parameters(step=0.05, solver='BM4', extension=True, display=False, **p_kwargs)
                p_jx = Parameters(step=0.05, solver='BM4', extension=True, backend='jax', display=False, **p_kwargs)
                s_np = hs_ext.integrate(y0, t_eval, p_np)
                s_jx = hs_ext.integrate(y0, t_eval, p_jx)
                np.testing.assert_allclose(s_jx.y, s_np.y, atol=1e-10)
                np.testing.assert_allclose(s_jx.k, s_np.k, atol=1e-10)

            # Streaming mode with JAX fori_loop
            s_stream = hs_sep.integrate(
                y0, t_eval,
                Parameters(step=0.05, solver='BM4', check_energy=True, backend='jax', display=False),
                store_trajectory=False,
            )
            self.assertEqual(s_stream.y.shape, (2, 2))
            self.assertLess(s_stream.err, 1e-8)

            # 4) Fused jax.vmap ensemble for both separable and extended solvers
            ics = [np.array([0.5 + 0.2 * k, 0.1 * k]) for k in range(4)]
            sols_sep_np = hs_sep.integrate_ensemble(
                ics, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, display=False), max_workers=1
            )
            sols_sep_jx = hs_sep.integrate_ensemble(
                ics, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, backend='jax', display=False)
            )
            self.assertEqual(len(sols_sep_jx), 4)
            for s1, s2 in zip(sols_sep_np, sols_sep_jx):
                np.testing.assert_allclose(s2.y, s1.y, atol=1e-13)
                np.testing.assert_allclose(s2.k, s1.k, atol=1e-13)

            sols_ext_np = hs_ext.integrate_ensemble(
                ics, t_eval,
                Parameters(step=0.05, solver='BM4', extension=True, projection='midpoint', check_energy=True,
                           display=False),
                max_workers=1,
            )
            sols_ext_jx = hs_ext.integrate_ensemble(
                ics, t_eval,
                Parameters(step=0.05, solver='BM4', extension=True, projection='midpoint', check_energy=True,
                           backend='jax', display=False),
            )
            self.assertEqual(len(sols_ext_jx), 4)
            for s1, s2 in zip(sols_ext_np, sols_ext_jx):
                np.testing.assert_allclose(s2.y, s1.y, atol=1e-12)
                np.testing.assert_allclose(s2.k, s1.k, atol=1e-12)

    def test_cupy_backend_gpu_transfer_and_equivalence(self):
        fake_cp = _make_fake_cupy()
        hs = HamSys(ndof=1, y_dot=_picklable_pend_ydot, hamiltonian=_picklable_pend_ham)
        hs.set_separable_splitting(_picklable_dT_dp, _picklable_dV_dq)
        y0 = np.array([0.8, 0.2])
        t_eval = np.linspace(0.0, 1.0, 11)

        with (
            mock.patch('pyhamsys.solvers._import_cupy', return_value=fake_cp),
            mock.patch('pyhamsys.backend.importlib.import_module', return_value=fake_cp),
        ):
            s_sep_np = hs.integrate(y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, display=False))
            s_sep_cp = hs.integrate(
                y0, t_eval, Parameters(step=0.05, solver='BM4', check_energy=True, backend='cupy', display=False)
            )
            np.testing.assert_allclose(s_sep_cp.y, s_sep_np.y, atol=1e-13)

            s_ext_np = hs.integrate(
                y0, t_eval, Parameters(step=0.05, solver='BM4', extension=True, check_energy=True, display=False)
            )
            s_ext_cp = hs.integrate(
                y0, t_eval,
                Parameters(step=0.05, solver='BM4', extension=True, check_energy=True, backend='cupy', display=False),
            )
            np.testing.assert_allclose(s_ext_cp.y, s_ext_np.y, atol=1e-13)

    def test_integrate_ensemble_process_pool_picklable(self):
        hs = HamSys(ndof=1, y_dot=_picklable_pend_ydot, hamiltonian=_picklable_pend_ham)
        hs.set_separable_splitting(_picklable_dT_dp, _picklable_dV_dq)
        ics = [np.array([0.4 + 0.2 * k, 0.1 * k]) for k in range(4)]
        t_eval = np.linspace(0.0, 1.0, 11)

        for ext in (False, True):
            p = Parameters(step=0.05, solver='BM4', extension=ext, check_energy=True, display=False)
            sols_seq = hs.integrate_ensemble(ics, t_eval, p, max_workers=1)
            sols_proc = hs.integrate_ensemble(ics, t_eval, p, max_workers=2, executor='process', chunksize=2)
            self.assertEqual(len(sols_proc), 4)
            for s1, s2 in zip(sols_seq, sols_proc):
                np.testing.assert_allclose(s2.y, s1.y, atol=1e-14)
                self.assertAlmostEqual(float(s2.err), float(s1.err), places=13)


if __name__ == '__main__':
    unittest.main()
