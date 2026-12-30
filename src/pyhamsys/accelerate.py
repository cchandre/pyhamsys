#
# BSD 2-Clause License
#
# Copyright (c) 2023, Cristel Chandre
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""
Optional compiled, parallel, and GPU acceleration drivers for `pyhamsys`:

- **Numba (`backend='numba'`)**: compiles explicit splitting (merged separable or
  general `chi`/`chi_star`) and extended phase-space time-stepping loops via
  `@numba.njit`, removing Python dispatch overhead for long low-DOF runs.
- **JAX (`backend='jax'`)**: compiles time loops with `jax.jit` + `jax.lax.scan`
  / `jax.lax.fori_loop` (and `jax.vmap` for ensembles) into fused XLA kernels
  on CPU, GPU, or TPU.
- **CuPy (`backend='cupy'`)**: transfers state vectors to GPU memory and runs
  all vectorized splitting/extended stages on GPU.
"""

from collections.abc import Callable
import importlib
from typing import Any

import numpy as np
from numpy.typing import NDArray

from .integrators import SymplecticIntegrator

BACKENDS: tuple[str, ...] = ('numpy', 'numba', 'jax', 'cupy')


def available_backends() -> dict[str, bool]:
    """
    Return a mapping of optional acceleration backends to whether they are
    importable in the current Python environment.
    """
    status: dict[str, bool] = {'numpy': True}
    for name in ('numba', 'jax', 'cupy'):
        try:
            importlib.import_module(name)
            status[name] = True
        except ImportError:
            status[name] = False
    return status


def _import_numba() -> Any:
    try:
        return importlib.import_module('numba')
    except ImportError as exc:
        raise ImportError(
            "Optional package 'numba' is required for backend='numba'. "
            "Install it with `pip install numba` (or `pip install pyhamsys[numba]`)."
        ) from exc


def _import_jax() -> tuple[Any, Any, Any]:
    try:
        jax = importlib.import_module('jax')
        jnp = importlib.import_module('jax.numpy')
        lax = importlib.import_module('jax.lax')
        return jax, jnp, lax
    except ImportError as exc:
        raise ImportError(
            "Optional package 'jax' is required for backend='jax'. "
            "Install it with `pip install jax jaxlib` (or `pip install pyhamsys[jax]`)."
        ) from exc


def _import_cupy() -> Any:
    try:
        return importlib.import_module('cupy')
    except ImportError as exc:
        raise ImportError(
            "Optional package 'cupy' is required for backend='cupy'. "
            "Install a CUDA-matched CuPy wheel (see https://cupy.dev)."
        ) from exc


def _ensure_njit(fn: Callable, njit_dec: Callable) -> Callable:
    """Return `fn` if already a Numba dispatcher, otherwise compile with `@njit`."""
    if hasattr(fn, 'signatures') or getattr(fn, '_is_numba_dispatcher', False):
        return fn
    return njit_dec(fn)


# ---------------------------------------------------------------------------
# Numba @njit compiled steppers & trajectory drivers
# ---------------------------------------------------------------------------


def make_numba_separable_stepper(
    integrator: SymplecticIntegrator,
    dT_dp: Callable,
    dV_dq: Callable,
    dV_dt: Callable | None = None,
    order: str = 'drift-kick',
) -> Callable:
    """
    Compile a merged-stage separable symplectic stepper using Numba `@njit`.

    Unlike the unmerged `make_numba_symplectic_stepper`, adjacent drift/kick
    sub-flows are fused into `integrator._merged_pairs` (2x fewer force calls).

    Args:
        integrator : SymplecticIntegrator
            Configured symplectic splitting integrator.
        dT_dp : callable
            Gradient dT/dp(p) (Numba-compatible or already `@njit`-compiled).
        dV_dq : callable
            Gradient dV/dq(t, q) (Numba-compatible or already `@njit`-compiled).
        dV_dt : callable, optional
            Time derivative dV/dt(t, q) when tracking energy variable `k`.
        order : {'drift-kick', 'kick-drift'}, optional
            Splitting order. Default is `'drift-kick'`.

    Returns:
        callable
            Compiled `stepper(t0, y0, nsteps) -> y_final`.
    """
    if order not in ('drift-kick', 'kick-drift'):
        raise ValueError("`order` must be 'drift-kick' or 'kick-drift'.")
    nb = _import_numba()
    njit = nb.njit

    dT_fn = _ensure_njit(dT_dp, njit)
    dV_fn = _ensure_njit(dV_dq, njit)
    h_first = float(integrator._merged_first)
    pairs = np.array(integrator._merged_pairs, dtype=np.float64)
    n_pairs = len(pairs)

    if dV_dt is not None:
        dVt_fn = _ensure_njit(dV_dt, njit)
        if order == 'drift-kick':
            @njit
            def _stepper_dk_k(t0: float, y0: NDArray[np.float64], nsteps: int) -> NDArray[np.float64]:
                t = t0
                y = y0.copy()
                half = (len(y) - 1) // 2
                q = y[:half]
                p = y[half:2 * half]
                for _ in range(nsteps):
                    q += h_first * dT_fn(p)
                    t += h_first
                    for j in range(n_pairs):
                        hb = pairs[j, 0]
                        ha = pairs[j, 1]
                        p -= hb * dV_fn(t, q)
                        y[-1] -= hb * dVt_fn(t, q)
                        q += ha * dT_fn(p)
                        t += ha
                return y

            return _stepper_dk_k

        @njit
        def _stepper_kd_k(t0: float, y0: NDArray[np.float64], nsteps: int) -> NDArray[np.float64]:
            t = t0
            y = y0.copy()
            half = (len(y) - 1) // 2
            q = y[:half]
            p = y[half:2 * half]
            for _ in range(nsteps):
                p -= h_first * dV_fn(t, q)
                y[-1] -= h_first * dVt_fn(t, q)
                for j in range(n_pairs):
                    ha = pairs[j, 0]
                    hb = pairs[j, 1]
                    q += ha * dT_fn(p)
                    t += ha
                    p -= hb * dV_fn(t, q)
                    y[-1] -= hb * dVt_fn(t, q)
            return y

        return _stepper_kd_k

    if order == 'drift-kick':
        @njit
        def _stepper_dk(t0: float, y0: NDArray[np.float64], nsteps: int) -> NDArray[np.float64]:
            t = t0
            y = y0.copy()
            half = len(y) // 2
            q = y[:half]
            p = y[half:2 * half]
            for _ in range(nsteps):
                q += h_first * dT_fn(p)
                t += h_first
                for j in range(n_pairs):
                    hb = pairs[j, 0]
                    ha = pairs[j, 1]
                    p -= hb * dV_fn(t, q)
                    q += ha * dT_fn(p)
                    t += ha
            return y

        return _stepper_dk

    @njit
    def _stepper_kd(t0: float, y0: NDArray[np.float64], nsteps: int) -> NDArray[np.float64]:
        t = t0
        y = y0.copy()
        half = len(y) // 2
        q = y[:half]
        p = y[half:2 * half]
        for _ in range(nsteps):
            p -= h_first * dV_fn(t, q)
            for j in range(n_pairs):
                ha = pairs[j, 0]
                hb = pairs[j, 1]
                q += ha * dT_fn(p)
                t += ha
                p -= hb * dV_fn(t, q)
        return y

    return _stepper_kd


def _make_numba_general_stepper(
    integrator: SymplecticIntegrator,
    chi: Callable,
    chi_star: Callable,
) -> Callable:
    nb = _import_numba()
    njit = nb.njit
    chi_fn = _ensure_njit(chi, njit)
    chi_star_fn = _ensure_njit(chi_star, njit)
    hs_arr = np.array([h for h, _ in integrator._sequence], dtype=np.float64)
    st_arr = np.array([st for _, st in integrator._sequence], dtype=np.bool_)
    n_stages = len(hs_arr)

    @njit
    def _stepper(t0: float, y0: NDArray, nsteps: int) -> NDArray:
        t = t0
        y = y0.copy()
        for _ in range(nsteps):
            for k in range(n_stages):
                h = hs_arr[k]
                if st_arr[k]:
                    y = chi_fn(h, t + h, y)
                else:
                    y = chi_star_fn(h, t, y)
                t += h
        return y

    return _stepper


def _make_numba_onestep_ext(
    integrator: SymplecticIntegrator,
    y_dot: Callable,
    k_dot: Callable | None,
    yk_dot: Callable | None,
    m: int,
    btype: str,
    is_time_dependent: bool,
    check_energy: bool,
    omega: float | None,
    diss: float | None,
) -> Callable:
    """Build a `@njit`-compiled single extended-phase-space step `onestep(t, y) -> y`."""
    nb = _import_numba()
    njit = nb.njit
    yd_fn = _ensure_njit(y_dot, njit)
    two_m = 2 * m
    half_m = m // 2

    use_yk = bool(check_energy and yk_dot is not None)
    use_k = bool(check_energy and not use_yk)
    yk_fn = _ensure_njit(yk_dot, njit) if use_yk and yk_dot is not None else None
    kd_fn = _ensure_njit(k_dot, njit) if use_k and k_dot is not None else None

    if omega is None and diss is None:
        if not is_time_dependent:
            h_first = float(integrator._merged_first)
            pairs = np.array(integrator._merged_pairs, dtype=np.float64)
            n_pairs = len(pairs)

            @njit
            def _onestep_auto(t: float, y: NDArray) -> NDArray:
                y[m:two_m] += h_first * yd_fn(t, y[:m])
                t += h_first
                for j in range(n_pairs):
                    hb = pairs[j, 0]
                    ha = pairs[j, 1]
                    y[:m] += hb * yd_fn(t, y[m:two_m])
                    y[m:two_m] += ha * yd_fn(t, y[:m])
                    t += ha
                return y

            return _onestep_auto

        seq_h = np.array([h for h, _ in integrator._sequence], dtype=np.float64)
        n_pairs_na = len(seq_h) // 2

        if use_yk and yk_fn is not None:
            @njit
            def _onestep_na_yk(t: float, y: NDArray) -> NDArray:
                for j in range(n_pairs_na):
                    h0 = seq_h[2 * j]
                    h1 = seq_h[2 * j + 1]
                    t_mid = t + h0
                    dy1, dk1 = yk_fn(t_mid, y[:m])
                    y[m:two_m] += h0 * dy1
                    y[-1] += h0 * dk1
                    h_sum = h0 + h1
                    dy2, dk2 = yk_fn(t_mid, y[m:two_m])
                    y[:m] += h_sum * dy2
                    y[-1] += h_sum * dk2
                    dy1b, dk1b = yk_fn(t_mid, y[:m])
                    y[m:two_m] += h1 * dy1b
                    y[-1] += h1 * dk1b
                    t = t_mid + h1
                return y

            return _onestep_na_yk

        if use_k and kd_fn is not None:
            @njit
            def _onestep_na_k(t: float, y: NDArray) -> NDArray:
                for j in range(n_pairs_na):
                    h0 = seq_h[2 * j]
                    h1 = seq_h[2 * j + 1]
                    t_mid = t + h0
                    y[m:two_m] += h0 * yd_fn(t_mid, y[:m])
                    y[-1] += h0 * kd_fn(t_mid, y[:m])
                    h_sum = h0 + h1
                    y[:m] += h_sum * yd_fn(t_mid, y[m:two_m])
                    y[-1] += h_sum * kd_fn(t_mid, y[m:two_m])
                    y[m:two_m] += h1 * yd_fn(t_mid, y[:m])
                    y[-1] += h1 * kd_fn(t_mid, y[:m])
                    t = t_mid + h1
                return y

            return _onestep_na_k

        @njit
        def _onestep_na_nocheck(t: float, y: NDArray) -> NDArray:
            for j in range(n_pairs_na):
                h0 = seq_h[2 * j]
                h1 = seq_h[2 * j + 1]
                t_mid = t + h0
                y[m:two_m] += h0 * yd_fn(t_mid, y[:m])
                y[:m] += (h0 + h1) * yd_fn(t_mid, y[m:two_m])
                y[m:two_m] += h1 * yd_fn(t_mid, y[:m])
                t = t_mid + h1
            return y

        return _onestep_na_nocheck

    # General extended step with omega coupling and/or dissipation
    hs_arr = np.array([h for h, _ in integrator._sequence], dtype=np.float64)
    st_arr = np.array([st for _, st in integrator._sequence], dtype=np.bool_)
    n_stages = len(hs_arr)
    has_omega_pq = bool(omega is not None and btype == 'pq')
    has_omega_psi = bool(omega is not None and btype == 'psi')
    has_diss = diss is not None
    c_arr = np.array(
        [np.cos(2.0 * omega * h) if has_omega_pq and omega is not None else 1.0 for h in hs_arr], dtype=np.float64
    )
    s_arr = np.array(
        [np.sin(2.0 * omega * h) if has_omega_pq and omega is not None else 0.0 for h in hs_arr], dtype=np.float64
    )
    e_arr = np.array(
        [np.exp(2j * omega * h) if has_omega_psi and omega is not None else 1.0 + 0.0j for h in hs_arr],
        dtype=np.complex128,
    )
    up_arr = np.array(
        [0.5 * (1.0 + np.exp(-h * diss)) if has_diss and diss is not None else 1.0 for h in hs_arr], dtype=np.float64
    )
    um_arr = np.array(
        [0.5 * (1.0 - np.exp(-h * diss)) if has_diss and diss is not None else 0.0 for h in hs_arr], dtype=np.float64
    )

    @njit
    def _apply_cd(idx: int, y: NDArray) -> NDArray:
        if has_omega_pq:
            cv = c_arr[idx]
            sv = s_arr[idx]
            for i in range(half_m):
                q1 = y[i]
                p1 = y[half_m + i]
                q2 = y[m + i]
                p2 = y[m + half_m + i]
                sq = 0.5 * (q1 + q2)
                sp = 0.5 * (p1 + p2)
                dq = 0.5 * (q1 - q2)
                dp = 0.5 * (p1 - p2)
                dq_n = cv * dq - sv * dp
                dp_n = sv * dq + cv * dp
                y[i] = sq + dq_n
                y[half_m + i] = sp + dp_n
                y[m + i] = sq - dq_n
                y[m + half_m + i] = sp - dp_n
        elif has_omega_psi:
            ev = e_arr[idx]
            for i in range(m):
                z1 = y[i]
                z2 = y[m + i]
                sz = 0.5 * (z1 + z2)
                dz = ev * (0.5 * (z1 - z2))
                y[i] = sz + dz
                y[m + i] = sz - dz
        if has_diss:
            up = up_arr[idx]
            um = um_arr[idx]
            for i in range(m):
                z1 = y[i]
                z2 = y[m + i]
                y[i] = up * z1 + um * z2
                y[m + i] = um * z1 + up * z2
        return y

    @njit
    def _apply_dc(idx: int, y: NDArray) -> NDArray:
        if has_diss:
            up = up_arr[idx]
            um = um_arr[idx]
            for i in range(m):
                z1 = y[i]
                z2 = y[m + i]
                y[i] = up * z1 + um * z2
                y[m + i] = um * z1 + up * z2
        if has_omega_pq:
            cv = c_arr[idx]
            sv = s_arr[idx]
            for i in range(half_m):
                q1 = y[i]
                p1 = y[half_m + i]
                q2 = y[m + i]
                p2 = y[m + half_m + i]
                sq = 0.5 * (q1 + q2)
                sp = 0.5 * (p1 + p2)
                dq = 0.5 * (q1 - q2)
                dp = 0.5 * (p1 - p2)
                dq_n = cv * dq - sv * dp
                dp_n = sv * dq + cv * dp
                y[i] = sq + dq_n
                y[half_m + i] = sp + dp_n
                y[m + i] = sq - dq_n
                y[m + half_m + i] = sp - dp_n
        elif has_omega_psi:
            ev = e_arr[idx]
            for i in range(m):
                z1 = y[i]
                z2 = y[m + i]
                sz = 0.5 * (z1 + z2)
                dz = ev * (0.5 * (z1 - z2))
                y[i] = sz + dz
                y[m + i] = sz - dz
        return y

    if use_yk and yk_fn is not None:
        @njit
        def _onestep_gen_yk(t: float, y: NDArray) -> NDArray:
            for k in range(n_stages):
                h = hs_arr[k]
                if st_arr[k]:
                    tc = t + h
                    dy1, dk1 = yk_fn(tc, y[:m])
                    y[m:two_m] += h * dy1
                    y[-1] += h * dk1
                    dy2, dk2 = yk_fn(tc, y[m:two_m])
                    y[:m] += h * dy2
                    y[-1] += h * dk2
                    y = _apply_cd(k, y)
                else:
                    y = _apply_dc(k, y)
                    dy2, dk2 = yk_fn(t, y[m:two_m])
                    y[:m] += h * dy2
                    y[-1] += h * dk2
                    dy1, dk1 = yk_fn(t, y[:m])
                    y[m:two_m] += h * dy1
                    y[-1] += h * dk1
                t += h
            return y

        return _onestep_gen_yk

    if use_k and kd_fn is not None:
        @njit
        def _onestep_gen_k(t: float, y: NDArray) -> NDArray:
            for k in range(n_stages):
                h = hs_arr[k]
                if st_arr[k]:
                    tc = t + h
                    y[m:two_m] += h * yd_fn(tc, y[:m])
                    y[-1] += h * kd_fn(tc, y[:m])
                    y[:m] += h * yd_fn(tc, y[m:two_m])
                    y[-1] += h * kd_fn(tc, y[m:two_m])
                    y = _apply_cd(k, y)
                else:
                    y = _apply_dc(k, y)
                    y[:m] += h * yd_fn(t, y[m:two_m])
                    y[-1] += h * kd_fn(t, y[m:two_m])
                    y[m:two_m] += h * yd_fn(t, y[:m])
                    y[-1] += h * kd_fn(t, y[:m])
                t += h
            return y

        return _onestep_gen_k

    @njit
    def _onestep_gen(t: float, y: NDArray) -> NDArray:
        for k in range(n_stages):
            h = hs_arr[k]
            if st_arr[k]:
                tc = t + h
                y[m:two_m] += h * yd_fn(tc, y[:m])
                y[:m] += h * yd_fn(tc, y[m:two_m])
                y = _apply_cd(k, y)
            else:
                y = _apply_dc(k, y)
                y[:m] += h * yd_fn(t, y[m:two_m])
                y[m:two_m] += h * yd_fn(t, y[:m])
            t += h
        return y

    return _onestep_gen


def make_numba_sympext_stepper(
    integrator: SymplecticIntegrator,
    y_dot: Callable,
    m: int,
    k_dot: Callable | None = None,
    yk_dot: Callable | None = None,
    btype: str = 'pq',
    is_time_dependent: bool = False,
    check_energy: bool = False,
    omega: float | None = None,
    diss: float | None = None,
    projection: str | None = 'midpoint',
    tol: float = 1e-8,
    max_iter: int = 100,
) -> Callable:
    """
    Compile an extended phase-space symplectic multi-step loop using Numba `@njit`.

    Returns:
        callable
            Compiled `stepper(t0, y_ext0, nsteps) -> (y_ext_final, max_proj_dist)`.
    """
    nb = _import_numba()
    njit = nb.njit
    step_val = float(integrator.step)
    two_m = 2 * m

    onestep_full = _make_numba_onestep_ext(
        integrator, y_dot, k_dot, yk_dot, m, btype, is_time_dependent, check_energy, omega, diss
    )

    if projection == 'symmetric':
        onestep_nocheck = _make_numba_onestep_ext(
            integrator, y_dot, None, None, m, btype, is_time_dependent, False, omega, diss
        )

        @njit
        def _stepper_sym(t0: float, y0: NDArray, nsteps: int) -> tuple[NDArray, float]:
            t = t0
            y = y0.copy()
            max_dist = 0.0
            mu_prev = np.zeros(m, dtype=y.dtype)
            mu_prev2 = np.zeros(m, dtype=y.dtype)
            has_prev = False
            has_prev2 = False
            for _ in range(nsteps):
                if not has_prev:
                    mu = np.zeros(m, dtype=y.dtype)
                elif not has_prev2:
                    mu = mu_prev.copy()
                else:
                    mu = 2.0 * mu_prev - mu_prev2
                converged = False
                for _it in range(max_iter):
                    y_pert = y[:two_m].copy()
                    y_pert[:m] += mu
                    y_pert[m:two_m] -= mu
                    y_next = onestep_nocheck(t, y_pert)
                    res = y_next[:m] - y_next[m:two_m] + 2.0 * mu
                    rn = float(np.linalg.norm(res))
                    mu = mu - 0.25 * res
                    if rn < tol:
                        converged = True
                        break
                if converged:
                    mu_prev2 = mu_prev
                    mu_prev = mu.copy()
                    has_prev2 = has_prev
                    has_prev = True
                    y[:m] += mu
                    y[m:two_m] -= mu
                y = onestep_full(t, y)
                if converged:
                    y[:m] += mu
                    y[m:two_m] -= mu
                    dist = float(np.linalg.norm(mu))
                else:
                    dist = float(np.linalg.norm(y[:m] - y[m:two_m]))
                    avg = 0.5 * (y[:m] + y[m:two_m])
                    y[:m] = avg
                    y[m:two_m] = avg
                if dist > max_dist:
                    max_dist = dist
                t += step_val
            return y, max_dist

        return _stepper_sym

    if projection == 'midpoint':
        @njit
        def _stepper_mid(t0: float, y0: NDArray, nsteps: int) -> tuple[NDArray, float]:
            t = t0
            y = y0.copy()
            max_dist = 0.0
            for _ in range(nsteps):
                y = onestep_full(t, y)
                dist = float(np.linalg.norm(y[:m] - y[m:two_m]))
                if dist > max_dist:
                    max_dist = dist
                avg = 0.5 * (y[:m] + y[m:two_m])
                y[:m] = avg
                y[m:two_m] = avg
                t += step_val
            return y, max_dist

        return _stepper_mid

    @njit
    def _stepper_none(t0: float, y0: NDArray, nsteps: int) -> tuple[NDArray, float]:
        t = t0
        y = y0.copy()
        max_dist = 0.0
        for _ in range(nsteps):
            y = onestep_full(t, y)
            dist = float(np.linalg.norm(y[:m] - y[m:two_m]))
            if dist > max_dist:
                max_dist = dist
            t += step_val
        return y, max_dist

    return _stepper_none


def run_numba_symp(
    integrator: SymplecticIntegrator,
    chi: Callable,
    chi_star: Callable,
    t0: float,
    y0: NDArray,
    nstep: int,
    eval_indices: NDArray[np.intp],
    store_trajectory: bool,
) -> tuple[NDArray[np.float64], NDArray]:
    """Run an explicit symplectic trajectory using a compiled Numba stepper."""
    sep_spec = getattr(chi, '_separable_spec', None)
    use_merged_sep = sep_spec is not None and getattr(chi_star, '_separable_partner', None) is chi
    if use_merged_sep and sep_spec is not None:
        dT_dp, dV_dq, dV_dt, sep_order = sep_spec
        stepper = make_numba_separable_stepper(integrator, dT_dp, dV_dq, dV_dt=dV_dt, order=sep_order)
    else:
        stepper = _make_numba_general_stepper(integrator, chi, chi_star)

    step_ = float(integrator.step)
    if not store_trajectory:
        y_final = stepper(t0, y0, nstep)
        t_stream: NDArray[np.float64] = np.array([t0, t0 + nstep * step_], dtype=np.float64)
        y_stream: NDArray[Any] = np.stack((y0.copy(), y_final), axis=-1)
        return t_stream, y_stream

    n_eval = len(eval_indices)
    t_out: NDArray[np.float64] = np.empty(n_eval, dtype=np.float64)
    y_out: NDArray[Any] = np.empty(y0.shape + (n_eval,), dtype=y0.dtype)
    y_curr = y0.copy()
    prev_idx = 0
    for c in range(n_eval):
        target_idx = int(eval_indices[c])
        n_chunk = target_idx - prev_idx
        if n_chunk > 0:
            y_curr = stepper(t0 + prev_idx * step_, y_curr, n_chunk)
            prev_idx = target_idx
        t_out[c] = t0 + prev_idx * step_
        y_out[..., c] = y_curr
    return t_out, y_out


def run_numba_sympext(
    integrator: SymplecticIntegrator,
    hs: Any,
    t0: float,
    y_ext0: NDArray,
    m: int,
    nstep: int,
    eval_indices: NDArray[np.intp],
    check_energy: bool,
    omega: float | None,
    diss: float | None,
    projection: str | None,
    tol: float,
    max_iter: int,
    store_trajectory: bool,
) -> tuple[NDArray[np.float64], NDArray, float]:
    """Run an extended phase-space trajectory using a compiled Numba stepper."""
    stepper = make_numba_sympext_stepper(
        integrator=integrator,
        y_dot=hs.y_dot,
        m=m,
        k_dot=getattr(hs, 'k_dot', None),
        yk_dot=getattr(hs, 'yk_dot', None) if hasattr(hs, 'yk_dot') and callable(hs.yk_dot) else None,
        btype=hs.btype,
        is_time_dependent=hs._time_dependent,
        check_energy=check_energy,
        omega=omega,
        diss=diss,
        projection=projection,
        tol=tol,
        max_iter=max_iter,
    )
    step_ = float(integrator.step)
    if not store_trajectory:
        y_final, max_dist = stepper(t0, y_ext0, nstep)
        t_stream: NDArray[np.float64] = np.array([t0, t0 + nstep * step_], dtype=np.float64)
        y_stream: NDArray[Any] = np.stack((y_ext0.copy(), y_final), axis=-1)
        return t_stream, y_stream, float(max_dist)

    n_eval = len(eval_indices)
    t_out: NDArray[np.float64] = np.empty(n_eval, dtype=np.float64)
    y_out: NDArray[Any] = np.empty((y_ext0.size, n_eval), dtype=y_ext0.dtype)
    y_curr = y_ext0.copy()
    prev_idx = 0
    max_dist = 0.0
    for c in range(n_eval):
        target_idx = int(eval_indices[c])
        n_chunk = target_idx - prev_idx
        if n_chunk > 0:
            y_curr, chunk_dist = stepper(t0 + prev_idx * step_, y_curr, n_chunk)
            if chunk_dist > max_dist:
                max_dist = float(chunk_dist)
            prev_idx = target_idx
        t_out[c] = t0 + prev_idx * step_
        y_out[:, c] = y_curr
    return t_out, y_out, max_dist


# ---------------------------------------------------------------------------
# JAX (jax.jit + jax.lax.scan / jax.lax.fori_loop / jax.vmap) drivers
# ---------------------------------------------------------------------------


def _build_jax_symp_step(
    integrator: SymplecticIntegrator,
    chi: Callable,
    chi_star: Callable,
    jnp: Any,
) -> Callable:
    """Build a pure functional single-step function `(t, y) -> (t_next, y_next)` for JAX."""
    sep_spec = getattr(chi, '_separable_spec', None)
    use_merged_sep = sep_spec is not None and getattr(chi_star, '_separable_partner', None) is chi
    if use_merged_sep and sep_spec is not None:
        dT_dp, dV_dq, dV_dt, order = sep_spec
        h_first = float(integrator._merged_first)
        pairs = integrator._merged_pairs

        def _sep_step(t: Any, y: Any) -> tuple[Any, Any]:
            n_total = y.shape[0]
            has_k = (n_total % 2 == 1)
            half = (n_total - 1) // 2 if has_k else n_total // 2
            q = y[:half]
            p = y[half:2 * half]
            k = y[-1] if has_k else None
            if order == 'drift-kick':
                q = q + h_first * jnp.asarray(dT_dp(p))
                t = t + h_first
                for hb, ha in pairs:
                    p = p - hb * jnp.asarray(dV_dq(t, q))
                    if has_k and dV_dt is not None:
                        k = k - hb * jnp.reshape(jnp.asarray(dV_dt(t, q)), ())
                    q = q + ha * jnp.asarray(dT_dp(p))
                    t = t + ha
            else:
                p = p - h_first * jnp.asarray(dV_dq(t, q))
                if has_k and dV_dt is not None:
                    k = k - h_first * jnp.reshape(jnp.asarray(dV_dt(t, q)), ())
                for ha, hb in pairs:
                    q = q + ha * jnp.asarray(dT_dp(p))
                    t = t + ha
                    p = p - hb * jnp.asarray(dV_dq(t, q))
                    if has_k and dV_dt is not None:
                        k = k - hb * jnp.reshape(jnp.asarray(dV_dt(t, q)), ())
            if has_k:
                return t, jnp.concatenate((q, p, jnp.reshape(k, (1,))))
            return t, jnp.concatenate((q, p))

        return _sep_step

    seq = integrator._sequence

    def _gen_step(t: Any, y: Any) -> tuple[Any, Any]:
        for h, st in seq:
            y = chi(h, t + h, y) if st else chi_star(h, t, y)
            t = t + h
        return t, y

    return _gen_step


def make_jax_symp_solver(
    integrator: SymplecticIntegrator,
    chi: Callable,
    chi_star: Callable,
    eval_indices: NDArray[np.intp],
    nstep: int,
    store_trajectory: bool = True,
) -> Callable:
    """
    Compile an explicit symplectic trajectory driver with `jax.jit` + `jax.lax.scan`
    and `jax.lax.fori_loop` (requires optional `jax` package).

    Returns:
        callable
            JIT-compiled `solver(t0, y0) -> (t_out, y_out)` where `y_out` has shape
            `y0.shape + (n_eval,)` (or `y0.shape + (2,)` when `store_trajectory=False`).
    """
    jax, jnp, lax = _import_jax()
    step_fn = _build_jax_symp_step(integrator, chi, chi_star, jnp)

    if not store_trajectory:
        @jax.jit
        def _solve_stream(t0: Any, y0: Any) -> tuple[Any, Any]:
            def _body(_i: Any, carry: tuple[Any, Any]) -> tuple[Any, Any]:
                return step_fn(carry[0], carry[1])

            t_f, y_f = lax.fori_loop(0, int(nstep), _body, (jnp.asarray(t0), y0))
            return jnp.stack((jnp.asarray(t0), t_f)), jnp.stack((y0, y_f), axis=-1)

        return _solve_stream

    idx0 = int(eval_indices[0])
    gaps = jnp.asarray(np.diff(eval_indices), dtype=jnp.int32)

    @jax.jit
    def _solve_scan(t0: Any, y0: Any) -> tuple[Any, Any]:
        def _body(_i: Any, carry: tuple[Any, Any]) -> tuple[Any, Any]:
            return step_fn(carry[0], carry[1])

        carry0 = lax.fori_loop(0, idx0, _body, (jnp.asarray(t0), y0))

        def _scan_chunk(carry: tuple[Any, Any], n_sub: Any) -> tuple[tuple[Any, Any], tuple[Any, Any]]:
            carry_next = lax.fori_loop(0, n_sub, _body, carry)
            return carry_next, carry_next

        _, (ts_tail, ys_tail) = lax.scan(_scan_chunk, carry0, gaps)
        t_out = jnp.concatenate((jnp.reshape(carry0[0], (1,)), ts_tail))
        y_seq = jnp.concatenate((jnp.expand_dims(carry0[1], axis=0), ys_tail), axis=0)
        y_out = jnp.moveaxis(y_seq, 0, -1)
        return t_out, y_out

    return _solve_scan


def make_jax_sympext_solver(
    integrator: SymplecticIntegrator,
    hs: Any,
    m: int,
    eval_indices: NDArray[np.intp],
    nstep: int,
    check_energy: bool = False,
    omega: float | None = None,
    diss: float | None = None,
    projection: str | None = 'midpoint',
    tol: float = 1e-8,
    max_iter: int = 100,
    store_trajectory: bool = True,
) -> Callable:
    """
    Compile an extended phase-space symplectic trajectory driver with `jax.jit` +
    `jax.lax.scan` (supports `omega`, `diss`, `'midpoint'`, and `'symmetric'` projection).

    Returns:
        callable
            JIT-compiled `solver(t0, y_ext0) -> (t_out, y_ext_out, max_proj_dist)`.
    """
    jax, jnp, lax = _import_jax()
    two_m = 2 * m
    half_m = m // 2
    seq = integrator._sequence
    btype = hs.btype
    y_dot_fn = hs.y_dot
    k_dot_fn = getattr(hs, 'k_dot', None)
    yk_dot_fn = getattr(hs, 'yk_dot', None) if hasattr(hs, 'yk_dot') and callable(hs.yk_dot) else None
    custom_coupling = hasattr(hs, 'coupling') and callable(hs.coupling)

    def _eval_rhs(t_val: Any, state: Any, check: bool) -> tuple[Any, Any]:
        if check:
            if yk_dot_fn is not None:
                dy, dk = yk_dot_fn(t_val, state)
                return jnp.asarray(dy), jnp.reshape(jnp.asarray(dk), (1,))
            assert k_dot_fn is not None
            return jnp.asarray(y_dot_fn(t_val, state)), jnp.reshape(jnp.asarray(k_dot_fn(t_val, state)), (1,))
        return jnp.asarray(y_dot_fn(t_val, state)), None

    stage_factors = []
    for h_s, _ in seq:
        if omega is not None and not custom_coupling:
            if btype == 'pq':
                ang = 2.0 * omega * h_s
                c_v, s_v, e_v = float(np.cos(ang)), float(np.sin(ang)), 1.0 + 0.0j
            elif btype == 'psi':
                c_v, s_v, e_v = 1.0, 0.0, complex(np.exp(2j * omega * h_s))
            else:
                c_v, s_v, e_v = 1.0, 0.0, 1.0 + 0.0j
        else:
            c_v, s_v, e_v = 1.0, 0.0, 1.0 + 0.0j
        if diss is not None:
            u = float(np.exp(-h_s * diss))
            up_v, um_v = 0.5 * (1.0 + u), 0.5 * (1.0 - u)
        else:
            up_v, um_v = 1.0, 0.0
        stage_factors.append((c_v, s_v, e_v, up_v, um_v))

    def _apply_coupling(idx: int, h_s: float, buf: Any) -> Any:
        if omega is None:
            return buf
        if custom_coupling:
            coupled = jnp.asarray(hs.coupling(h_s, buf[:two_m], omega)).ravel()
            return jnp.concatenate((coupled, buf[two_m:])) if buf.shape[0] > two_m else coupled
        c_v, s_v, e_v, _, _ = stage_factors[idx]
        if btype == 'pq':
            q1, p1 = buf[:half_m], buf[half_m:m]
            q2, p2 = buf[m:m + half_m], buf[m + half_m:two_m]
            sq, sp = 0.5 * (q1 + q2), 0.5 * (p1 + p2)
            dq, dp = 0.5 * (q1 - q2), 0.5 * (p1 - p2)
            dq_n = c_v * dq - s_v * dp
            dp_n = s_v * dq + c_v * dp
            parts = [sq + dq_n, sp + dp_n, sq - dq_n, sp - dp_n]
            if buf.shape[0] > two_m:
                parts.append(buf[two_m:])
            return jnp.concatenate(parts)
        if btype == 'psi':
            z1, z2 = buf[:m], buf[m:two_m]
            sz = 0.5 * (z1 + z2)
            dz = e_v * (0.5 * (z1 - z2))
            parts_p = [sz + dz, sz - dz]
            if buf.shape[0] > two_m:
                parts_p.append(buf[two_m:])
            return jnp.concatenate(parts_p)
        return buf

    def _apply_diss(idx: int, buf: Any) -> Any:
        if diss is None:
            return buf
        _, _, _, up_v, um_v = stage_factors[idx]
        z1, z2 = buf[:m], buf[m:two_m]
        parts = [up_v * z1 + um_v * z2, um_v * z1 + up_v * z2]
        if buf.shape[0] > two_m:
            parts.append(buf[two_m:])
        return jnp.concatenate(parts)

    def _onestep_raw(t_s: Any, y_s: Any, check: bool) -> tuple[Any, Any]:
        if omega is None and diss is None:
            if not hs._time_dependent:
                y1, y2 = y_s[:m], y_s[m:two_m]
                y2 = y2 + integrator._merged_first * _eval_rhs(t_s, y1, False)[0]
                t_s = t_s + integrator._merged_first
                for hb, ha in integrator._merged_pairs:
                    y1 = y1 + hb * _eval_rhs(t_s, y2, False)[0]
                    y2 = y2 + ha * _eval_rhs(t_s, y1, False)[0]
                    t_s = t_s + ha
                return t_s, jnp.concatenate((y1, y2))

            y1, y2 = y_s[:m], y_s[m:two_m]
            k_p = y_s[two_m:] if check else None
            for j in range(0, len(seq), 2):
                h0 = seq[j][0]
                h1 = seq[j + 1][0]
                t_mid = t_s + h0
                dy1, dk1 = _eval_rhs(t_mid, y1, check)
                y2 = y2 + h0 * dy1
                h_sum = h0 + h1
                dy2, dk2 = _eval_rhs(t_mid, y2, check)
                y1 = y1 + h_sum * dy2
                dy1b, dk1b = _eval_rhs(t_mid, y1, check)
                y2 = y2 + h1 * dy1b
                if check and k_p is not None:
                    k_p = k_p + h0 * dk1 + h_sum * dk2 + h1 * dk1b
                t_s = t_mid + h1
            if check and k_p is not None:
                return t_s, jnp.concatenate((y1, y2, k_p))
            return t_s, jnp.concatenate((y1, y2))

        for idx, (h_s, st) in enumerate(seq):
            if st:
                tc = t_s + h_s
                y1, y2 = y_s[:m], y_s[m:two_m]
                dy1, dk1 = _eval_rhs(tc, y1, check)
                y2 = y2 + h_s * dy1
                dy2, dk2 = _eval_rhs(tc, y2, check)
                y1 = y1 + h_s * dy2
                if check:
                    k_p = y_s[two_m:] + h_s * dk1 + h_s * dk2
                    y_s = jnp.concatenate((y1, y2, k_p))
                else:
                    y_s = jnp.concatenate((y1, y2))
                y_s = _apply_coupling(idx, h_s, y_s)
                y_s = _apply_diss(idx, y_s)
            else:
                y_s = _apply_diss(idx, y_s)
                y_s = _apply_coupling(idx, h_s, y_s)
                y1, y2 = y_s[:m], y_s[m:two_m]
                dy2, dk2 = _eval_rhs(t_s, y2, check)
                y1 = y1 + h_s * dy2
                dy1, dk1 = _eval_rhs(t_s, y1, check)
                y2 = y2 + h_s * dy1
                if check:
                    k_p = y_s[two_m:] + h_s * dk2 + h_s * dk1
                    y_s = jnp.concatenate((y1, y2, k_p))
                else:
                    y_s = jnp.concatenate((y1, y2))
            t_s = t_s + h_s
        return t_s, y_s

    def _step_ext(carry: tuple[Any, Any, Any, Any, Any]) -> tuple[Any, Any, Any, Any, Any]:
        t_c, y_c, max_d, mu_p1, mu_p2 = carry
        if projection == 'symmetric':
            mu0 = 2.0 * mu_p1 - mu_p2

            def _cond(st: tuple[Any, Any, Any]) -> Any:
                it_i, _mu, rn = st
                return (it_i < max_iter) & (rn >= tol)

            def _body(st: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
                it_i, mu_v, _rn = st
                y_pert = jnp.concatenate((y_c[:m] + mu_v, y_c[m:two_m] - mu_v))
                _, y_n = _onestep_raw(t_c, y_pert, False)
                res = y_n[:m] - y_n[m:two_m] + 2.0 * mu_v
                rn_new = jnp.linalg.norm(res)
                return it_i + 1, mu_v - 0.25 * res, rn_new

            _, mu_sol, _ = lax.while_loop(_cond, _body, (0, mu0, jnp.asarray(np.inf)))
            parts_pre = [y_c[:m] + mu_sol, y_c[m:two_m] - mu_sol]
            if check_energy:
                parts_pre.append(y_c[two_m:])
            y_pre = jnp.concatenate(parts_pre)
            t_next, y_next = _onestep_raw(t_c, y_pre, check_energy)
            parts_post = [y_next[:m] + mu_sol, y_next[m:two_m] - mu_sol]
            if check_energy:
                parts_post.append(y_next[two_m:])
            y_next = jnp.concatenate(parts_post)
            dist = jnp.linalg.norm(mu_sol)
            return t_next, y_next, jnp.maximum(max_d, dist), mu_sol, mu_p1

        t_next, y_next = _onestep_raw(t_c, y_c, check_energy)
        dist = jnp.linalg.norm(y_next[:m] - y_next[m:two_m])
        if projection == 'midpoint':
            avg = 0.5 * (y_next[:m] + y_next[m:two_m])
            parts_m = [avg, avg]
            if check_energy:
                parts_m.append(y_next[two_m:])
            y_next = jnp.concatenate(parts_m)
        return t_next, y_next, jnp.maximum(max_d, dist), mu_p1, mu_p2

    if not store_trajectory:
        @jax.jit
        def _solve_ext_stream(t0: Any, y_ext0: Any) -> tuple[Any, Any, Any]:
            z_mu = jnp.zeros(m, dtype=y_ext0.dtype)
            init_c = (jnp.asarray(t0), y_ext0, jnp.asarray(0.0), z_mu, z_mu)
            final_c = lax.fori_loop(0, int(nstep), lambda _i, c: _step_ext(c), init_c)
            return jnp.stack((jnp.asarray(t0), final_c[0])), jnp.stack((y_ext0, final_c[1]), axis=-1), final_c[2]

        return _solve_ext_stream

    idx0 = int(eval_indices[0])
    gaps = jnp.asarray(np.diff(eval_indices), dtype=jnp.int32)

    @jax.jit
    def _solve_ext_scan(t0: Any, y_ext0: Any) -> tuple[Any, Any, Any]:
        z_mu = jnp.zeros(m, dtype=y_ext0.dtype)
        init_c = (jnp.asarray(t0), y_ext0, jnp.asarray(0.0), z_mu, z_mu)
        carry0 = lax.fori_loop(0, idx0, lambda _i, c: _step_ext(c), init_c)

        def _scan_chunk(carry: Any, n_sub: Any) -> tuple[Any, tuple[Any, Any]]:
            c_next = lax.fori_loop(0, n_sub, lambda _i, c: _step_ext(c), carry)
            return c_next, (c_next[0], c_next[1])

        final_c, (ts_tail, ys_tail) = lax.scan(_scan_chunk, carry0, gaps)
        t_out = jnp.concatenate((jnp.reshape(carry0[0], (1,)), ts_tail))
        y_seq = jnp.concatenate((jnp.expand_dims(carry0[1], axis=0), ys_tail), axis=0)
        y_out = jnp.moveaxis(y_seq, 0, -1)
        return t_out, y_out, final_c[2]

    return _solve_ext_scan
