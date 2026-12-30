"""Benchmark suite comparing symplectic splitting, extended, and implicit integrators."""

import time
import numpy as np

from pyhamsys import HamSys, Parameters, SymplecticIntegrator, make_verlet_corrector


def benchmark_pendulum():
    """Compare integrators on the nonlinear pendulum H(q, p) = p^2/2 - cos(q)."""
    hs = HamSys(
        ndof=1,
        y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
        hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
    )
    hs.set_separable_splitting(dT_dp=lambda p: p, dV_dq=lambda t, q: np.sin(q))

    y0 = np.array([2.2, 0.4])
    t_eval = np.linspace(0.0, 50.0, 501)
    step = 0.1

    proc, proc_inv = make_verlet_corrector(lambda p: p, lambda t, q: np.sin(q))
    configs = [
        ("Verlet (split)", Parameters(step=step, solver='Verlet', extension=False, check_energy=True, display=False)),
        (
            "Verlet + WH corrector",
            Parameters(
                step=step,
                solver=SymplecticIntegrator('Verlet', step, processor=proc, processor_inv=proc_inv),
                extension=False,
                check_energy=True,
                display=False,
            ),
        ),
        ("BM4 (split)", Parameters(step=step, solver='BM4', extension=False, check_energy=True, display=False)),
        ("BM6 (split)", Parameters(step=step, solver='BM6', extension=False, check_energy=True, display=False)),
        ("RKN6a (split)", Parameters(step=step, solver='RKN6a', extension=False, check_energy=True, display=False)),
        (
            "BM4 ext (midpoint)",
            Parameters(
                step=step, solver='BM4', extension=True, projection='midpoint',
                check_energy=True, display=False,
            ),
        ),
        (
            "BM4 ext (symmetric)",
            Parameters(
                step=step, solver='BM4', extension=True, projection='symmetric',
                tol=1e-11, check_energy=True, display=False,
            ),
        ),
        (
            "BM4 ext (omega=20)",
            Parameters(step=step, solver='BM4', extension=True, omega=20.0, check_energy=True, display=False),
        ),
        ("IM2 (implicit)", Parameters(step=step, solver='IM2', tol=1e-12, check_energy=True, display=False)),
        ("GL4 (implicit)", Parameters(step=step, solver='GL4', tol=1e-12, check_energy=True, display=False)),
        ("GL6 (implicit)", Parameters(step=step, solver='GL6', tol=1e-12, check_energy=True, display=False)),
    ]

    print(f"Pendulum benchmark (T={t_eval[-1]}, h={step})")
    print(f"{'Method':<24} {'Max |dH|':>12} {'Wall (ms)':>12}")
    print("-" * 50)
    for label, params in configs:
        t0 = time.perf_counter()
        sol = hs.integrate(y0, t_eval, params)
        dt_ms = 1e3 * (time.perf_counter() - t0)
        print(f"{label:<24} {sol.err:12.3e} {dt_ms:12.2f}")


def benchmark_henon_heiles():
    """Compare integrators on the 2-DOF Hénon-Heiles Hamiltonian."""
    def y_dot(t, y):
        q1, q2, p1, p2 = y
        return np.array([p1, p2, -q1 - 2 * q1 * q2, -q2 - q1 ** 2 + q2 ** 2])

    def hamiltonian(t, y):
        q1, q2, p1, p2 = y
        return 0.5 * (p1 ** 2 + p2 ** 2 + q1 ** 2 + q2 ** 2) + q1 ** 2 * q2 - q2 ** 3 / 3.0

    hs = HamSys(ndof=2, y_dot=y_dot, hamiltonian=hamiltonian)
    hs.set_separable_splitting(
        dT_dp=lambda p: p,
        dV_dq=lambda t, q: np.array([q[0] + 2 * q[0] * q[1], q[1] + q[0] ** 2 - q[1] ** 2]),
    )
    y0 = np.array([0.0, 0.2, 0.3, 0.1])
    t_eval = np.linspace(0.0, 50.0, 501)
    step = 0.05

    print(f"\nHénon-Heiles 2-DOF benchmark (T={t_eval[-1]}, h={step})")
    print(f"{'Method':<24} {'Max |dH|':>12} {'Wall (ms)':>12}")
    print("-" * 50)
    for label, params in (
        ("BM4 (split)", Parameters(step=step, solver='BM4', extension=False, check_energy=True, display=False)),
        ("RKN6a (split)", Parameters(step=step, solver='RKN6a', extension=False, check_energy=True, display=False)),
        (
            "BM4 ext (symmetric)",
            Parameters(
                step=step, solver='BM4', extension=True, projection='symmetric',
                tol=1e-11, check_energy=True, display=False,
            ),
        ),
        ("GL4 (implicit)", Parameters(step=step, solver='GL4', tol=1e-12, check_energy=True, display=False)),
        ("GL6 (implicit)", Parameters(step=step, solver='GL6', tol=1e-12, check_energy=True, display=False)),
    ):
        t0 = time.perf_counter()
        sol = hs.integrate(y0, t_eval, params)
        dt_ms = 1e3 * (time.perf_counter() - t0)
        print(f"{label:<24} {sol.err:12.3e} {dt_ms:12.2f}")


if __name__ == '__main__':
    benchmark_pendulum()
    benchmark_henon_heiles()
