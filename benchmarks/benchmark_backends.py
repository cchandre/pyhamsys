"""
Compare `pyhamsys` execution speed across all installed backends and parallel modes:

- `backend='numpy'` (sequential, vectorized N-trajectory, ThreadPool, ProcessPool)
- `backend='numba'` (if `numba` is installed — reports both JIT compile + steady-state runtime)
- `backend='jax'`   (if `jax` is installed — reports both XLA compile + steady-state + `jax.vmap`)
- `backend='cupy'`  (if `cupy` is installed — GPU execution)

Run from the repository root:
    PYTHONPATH=src python benchmarks/benchmark_backends.py
"""

import os
import time

import numpy as np

from pyhamsys import HamSys, Parameters, available_backends

EPS = 0.027


# Top-level picklable callbacks (required for ProcessPoolExecutor on macOS/Windows)
def dT_dp(p):
    return p


def dV_dq(t, q):
    return -EPS * (np.sin(q - t) + np.sin(q))


def dV_dt(t, q):
    return EPS * float(np.sum(np.sin(q - t)))


def y_dot_1dof(t, y):
    return np.array([y[1], EPS * (np.sin(y[0] - t) + np.sin(y[0]))])


def yk_dot_1dof(t, y):
    s = np.sin(y[0] - t)
    return np.array([y[1], EPS * (s + np.sin(y[0]))]), -EPS * float(s)


def ham_1dof(t, y):
    return 0.5 * y[1] ** 2 + EPS * (np.cos(y[0] - t) + np.cos(y[0]))


def y_dot_vec(t, y):
    n = len(y) // 2
    x, p = y[:n], y[n:]
    return np.concatenate((p, EPS * (np.sin(x - t) + np.sin(x))))


def yk_dot_vec(t, y):
    n = len(y) // 2
    x, p = y[:n], y[n:]
    s = np.sin(x - t)
    return np.concatenate((p, EPS * (s + np.sin(x)))), -EPS * float(np.sum(s))


def ham_vec(t, y):
    n = len(y) // 2
    x, p = y[:n], y[n:]
    return float(np.sum(0.5 * p ** 2 + EPS * (np.cos(x - t) + np.cos(x))))


def _bench_single(hs, y0, t_eval, params, warmup=False):
    compile_ms = None
    if warmup:
        t_w0 = time.perf_counter()
        hs.integrate(y0, t_eval, params)
        compile_ms = (time.perf_counter() - t_w0) * 1000.0
    t0 = time.perf_counter()
    sol = hs.integrate(y0, t_eval, params)
    run_ms = (time.perf_counter() - t0) * 1000.0
    return run_ms, compile_ms, float(sol.err)


def benchmark_low_dof(avail):
    print("\n=== Workload 1: 1-DOF Non-Autonomous Two-Wave (10,000 steps, BM4) ===")
    step = 2.0 * np.pi / 50.0
    t_eval = 2.0 * np.pi * np.arange(201)  # 200 periods * 50 steps = 10,000 steps
    y0 = np.array([0.8, 0.25])

    hs_sep = HamSys(ndof=1.5, hamiltonian=ham_1dof)
    hs_sep.set_separable_splitting(dT_dp, dV_dq, dV_dt=dV_dt)
    hs_ext = HamSys(ndof=1.5, y_dot=y_dot_1dof, yk_dot=yk_dot_1dof, hamiltonian=ham_1dof)

    print(f"{'Mode / Backend':38s} {'Run (ms)':>10s} {'1st+JIT':>10s} {'Speedup':>9s} {'Max |dH|':>11s}")
    print("-" * 82)

    base_sep, _, err_sep = _bench_single(
        hs_sep, y0, t_eval, Parameters(step=step, solver='BM4', check_energy=True, backend='numpy', display=False)
    )
    print(f"{'Separable  | numpy':38s} {base_sep:10.1f} {'—':>10s} {'1.00x':>9s} {err_sep:11.2e}")

    for bname in ('numba', 'jax', 'cupy'):
        if not avail[bname]:
            print(f"{f'Separable  | {bname}':38s} {'(not installed)':>32s}")
            continue
        p = Parameters(step=step, solver='BM4', check_energy=True, backend=bname, display=False)
        if bname == 'jax':
            import jax
            import jax.numpy as jnp

            jax.config.update("jax_enable_x64", True)
            hs_j = HamSys(ndof=1.5, hamiltonian=ham_1dof)
            hs_j.set_separable_splitting(
                lambda p_v: p_v,
                lambda t_v, q_v: -EPS * (jnp.sin(q_v - t_v) + jnp.sin(q_v)),
                dV_dt=lambda t_v, q_v: EPS * jnp.sum(jnp.sin(q_v - t_v)),
            )
            ms, c_ms, err = _bench_single(hs_j, y0, t_eval, p, warmup=True)
        else:
            ms, c_ms, err = _bench_single(hs_sep, y0, t_eval, p, warmup=(bname == 'numba'))
        c_str = f"{c_ms:8.1f}ms" if c_ms is not None else "—"
        print(f"{f'Separable  | {bname}':38s} {ms:10.1f} {c_str:>10s} {base_sep / ms:8.2f}x {err:11.2e}")

    base_ext, _, err_ext = _bench_single(
        hs_ext,
        y0,
        t_eval,
        Parameters(
            step=step, solver='BM4', extension=True, projection='midpoint',
            check_energy=True, backend='numpy', display=False,
        ),
    )
    print(f"{'Extended   | numpy (midpoint)':38s} {base_ext:10.1f} {'—':>10s} {'1.00x':>9s} {err_ext:11.2e}")

    for bname in ('numba', 'jax', 'cupy'):
        if not avail[bname]:
            print(f"{f'Extended   | {bname} (midpoint)':38s} {'(not installed)':>32s}")
            continue
        p = Parameters(
            step=step, solver='BM4', extension=True, projection='midpoint',
            check_energy=True, backend=bname, display=False,
        )
        if bname == 'jax':
            import jax.numpy as jnp

            def _yd_j(t_v, y_v):
                return jnp.array([y_v[1], EPS * (jnp.sin(y_v[0] - t_v) + jnp.sin(y_v[0]))])

            def _yk_j(t_v, y_v):
                s = jnp.sin(y_v[0] - t_v)
                return jnp.array([y_v[1], EPS * (s + jnp.sin(y_v[0]))]), -EPS * s

            hs_ej = HamSys(ndof=1.5, y_dot=_yd_j, yk_dot=_yk_j, hamiltonian=ham_1dof)
            ms, c_ms, err = _bench_single(hs_ej, y0, t_eval, p, warmup=True)
        else:
            ms, c_ms, err = _bench_single(hs_ext, y0, t_eval, p, warmup=(bname == 'numba'))
        c_str = f"{c_ms:8.1f}ms" if c_ms is not None else "—"
        print(f"{f'Extended   | {bname} (midpoint)':38s} {ms:10.1f} {c_str:>10s} {base_ext / ms:8.2f}x {err:11.2e}")


def benchmark_ensemble(avail):
    n_traj = 64
    step = 2.0 * np.pi / 50.0
    t_eval = 2.0 * np.pi * np.arange(51)  # 50 periods * 50 steps = 2,500 steps per traj (160k traj-steps)
    rng = np.random.default_rng(42)
    ics = [np.array([2.0 * np.pi * rng.random(), rng.random()]) for _ in range(n_traj)]
    y0_vec = np.concatenate(([ic[0] for ic in ics], [ic[1] for ic in ics]))

    print(f"\n=== Workload 2: {n_traj}-Trajectory Ensemble (2,500 steps/traj = {n_traj * 2500:,} traj-steps, BM4) ===")
    print(f"{'Execution Strategy':42s} {'Wall (ms)':>10s} {'Speedup':>9s} {'Max |dH|':>11s}")
    print("-" * 76)

    hs_1 = HamSys(ndof=1.5, y_dot=y_dot_1dof, yk_dot=yk_dot_1dof, hamiltonian=ham_1dof)
    hs_1.set_separable_splitting(dT_dp, dV_dq, dV_dt=dV_dt)
    p_sep = Parameters(step=step, solver='BM4', check_energy=True, backend='numpy', display=False)
    p_ext = Parameters(
        step=step, solver='BM4', extension=True, projection='midpoint',
        check_energy=True, backend='numpy', display=False,
    )

    # 1) Sequential separable ensemble
    t0 = time.perf_counter()
    sols_seq = hs_1.integrate_ensemble(ics, t_eval, p_sep, max_workers=1)
    ms_seq_sep = (time.perf_counter() - t0) * 1000.0
    err_seq_sep = max(float(s.err) for s in sols_seq)
    print(f"{'Separable | sequential (1 core)':42s} {ms_seq_sep:10.1f} {'1.00x':>9s} {err_seq_sep:11.2e}")

    # 2) ThreadPool separable ensemble
    t0 = time.perf_counter()
    sols_thr = hs_1.integrate_ensemble(ics, t_eval, p_sep, max_workers=4, executor='thread')
    ms_thr_sep = (time.perf_counter() - t0) * 1000.0
    print(
        f"{'Separable | ThreadPool (4 threads)':42s} {ms_thr_sep:10.1f} "
        f"{ms_seq_sep / ms_thr_sep:8.2f}x {max(float(s.err) for s in sols_thr):11.2e}"
    )

    # 3) ProcessPool separable ensemble (2, 4, max cores)
    ncpu = os.cpu_count() or 2
    for workers in sorted({w for w in (2, 4, min(8, ncpu)) if w <= ncpu}):
        t0 = time.perf_counter()
        sols_mp = hs_1.integrate_ensemble(
            ics, t_eval, p_sep, max_workers=workers, executor='process', chunksize=max(1, n_traj // (workers * 2))
        )
        ms_mp = (time.perf_counter() - t0) * 1000.0
        print(
            f"{f'Separable | ProcessPool ({workers} cores)':42s} {ms_mp:10.1f} "
            f"{ms_seq_sep / ms_mp:8.2f}x {max(float(s.err) for s in sols_mp):11.2e}"
        )

    # 4) Vectorized single-call N-DOF separable NumPy
    hs_vec = HamSys(ndof=n_traj + 0.5, y_dot=y_dot_vec, yk_dot=yk_dot_vec, hamiltonian=ham_vec)
    hs_vec.set_separable_splitting(dT_dp, dV_dq, dV_dt=dV_dt)
    t0 = time.perf_counter()
    sol_vec = hs_vec.integrate(y0_vec, t_eval, p_sep)
    ms_vec_sep = (time.perf_counter() - t0) * 1000.0
    print(
        f"{'Separable | vectorized NumPy (1 call)':42s} {ms_vec_sep:10.1f} "
        f"{ms_seq_sep / ms_vec_sep:8.2f}x {float(sol_vec.err):11.2e}"
    )

    # 5) Extended phase space: sequential vs ProcessPool vs vectorized NumPy
    t0 = time.perf_counter()
    sols_ext_seq = hs_1.integrate_ensemble(ics, t_eval, p_ext, max_workers=1)
    ms_ext_seq = (time.perf_counter() - t0) * 1000.0
    print(
        f"{'Extended  | sequential (1 core)':42s} {ms_ext_seq:10.1f} "
        f"{'1.00x':>9s} {max(float(s.err) for s in sols_ext_seq):11.2e}"
    )

    for workers in sorted({w for w in (4, min(8, ncpu)) if w <= ncpu}):
        t0 = time.perf_counter()
        sols_ext_mp = hs_1.integrate_ensemble(
            ics, t_eval, p_ext, max_workers=workers, executor='process', chunksize=max(1, n_traj // (workers * 2))
        )
        ms_ext_mp = (time.perf_counter() - t0) * 1000.0
        print(
            f"{f'Extended  | ProcessPool ({workers} cores)':42s} {ms_ext_mp:10.1f} "
            f"{ms_ext_seq / ms_ext_mp:8.2f}x {max(float(s.err) for s in sols_ext_mp):11.2e}"
        )

    t0 = time.perf_counter()
    sol_ext_vec = hs_vec.integrate(y0_vec, t_eval, p_ext)
    ms_ext_vec = (time.perf_counter() - t0) * 1000.0
    print(
        f"{'Extended  | vectorized NumPy (1 call)':42s} {ms_ext_vec:10.1f} "
        f"{ms_ext_seq / ms_ext_vec:8.2f}x {float(sol_ext_vec.err):11.2e}"
    )

    if avail['jax']:
        import jax.numpy as jnp

        hs_j = HamSys(ndof=1.5, hamiltonian=ham_1dof)
        hs_j.set_separable_splitting(
            lambda p_v: p_v,
            lambda t_v, q_v: -EPS * (jnp.sin(q_v - t_v) + jnp.sin(q_v)),
            dV_dt=lambda t_v, q_v: EPS * jnp.sum(jnp.sin(q_v - t_v)),
        )
        p_j = Parameters(step=step, solver='BM4', check_energy=True, backend='jax', display=False)
        hs_j.integrate_ensemble(ics, t_eval, p_j)  # warmup
        t0 = time.perf_counter()
        sols_j = hs_j.integrate_ensemble(ics, t_eval, p_j)
        ms_j = (time.perf_counter() - t0) * 1000.0
        print(
            f"{'Separable | JAX vmap (steady-state)':42s} {ms_j:10.1f} "
            f"{ms_seq_sep / ms_j:8.2f}x {max(float(s.err) for s in sols_j):11.2e}"
        )
    else:
        print(f"{'Separable | JAX vmap':42s} {'(jax not installed)':>28s}")

    if avail['cupy']:
        p_cp = Parameters(step=step, solver='BM4', check_energy=True, backend='cupy', display=False)
        t0 = time.perf_counter()
        sol_cp = hs_vec.integrate(y0_vec, t_eval, p_cp)
        ms_cp = (time.perf_counter() - t0) * 1000.0
        print(
            f"{'Separable | CuPy GPU (vectorized)':42s} {ms_cp:10.1f} "
            f"{ms_seq_sep / ms_cp:8.2f}x {float(sol_cp.err):11.2e}"
        )
    else:
        print(f"{'Separable | CuPy GPU':42s} {'(cupy not installed)':>28s}")


if __name__ == '__main__':
    avail = available_backends()
    print("Detected backends:", avail, f"| CPUs: {os.cpu_count()}")
    benchmark_low_dof(avail)
    benchmark_ensemble(avail)
