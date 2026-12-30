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

from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import asdict, replace
from datetime import datetime
from functools import partial
import logging
from pathlib import Path
import time
from typing import Any, cast

import numpy as xp
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import solve_ivp
from scipy.io import savemat

from .accelerate import _import_jax, make_jax_symp_solver, make_jax_sympext_solver
from .backend import to_numpy
from .integrators import (
    ALL_METHODS,
    IMPLICIT_METHODS,
    IVP_METHODS,
    METHODS,
    ImplicitSymplecticIntegrator,
    SymplecticIntegrator,
    is_yoshida_format,
    make_separable_chi,
)
from .solvers import (
    OdeSolution,
    Parameters,
    _build_explicit_integrator,
    _DisplayLogger,
    _match_eval_indices,
    _ProgressBar,
    adjust_step,
    clean_keywords,
    format_duration,
    solve_ivp_symp,
    solve_ivp_symp_implicit,
    solve_ivp_sympext,
)


def _normalize_invariants(
    invariants: Mapping[str, Callable] | Sequence[Callable] | None
) -> dict[str, Callable]:
    if invariants is None:
        return {}
    if isinstance(invariants, Mapping):
        return dict(invariants)
    out: dict[str, Callable] = {}
    for idx, fn in enumerate(invariants):
        name = getattr(fn, '__name__', f'inv_{idx}')
        if name == '<lambda>' or name in out:
            name = f'inv_{idx}'
        out[name] = fn
    return out


def _strip_k_from_y_events(y_events):
    stripped = []
    for ye in y_events:
        if isinstance(ye, list):
            stripped.append([arr[:, :-1] if arr.size else arr[:, :-1] for arr in ye])
        else:
            stripped.append(ye[:, :-1] if ye.size else ye[:, :-1])
    return stripped


def _ensemble_worker(payload: tuple) -> OdeSolution:
    """Top-level picklable worker for `ProcessPoolExecutor` in `HamSys.integrate_ensemble`."""
    hs_obj, z0_i, t_eval, sub_params, events, exact_t_eval, store_trajectory, kwargs = payload
    return hs_obj.integrate(
        z0_i,
        t_eval,
        sub_params,
        events=events,
        exact_t_eval=exact_t_eval,
        store_trajectory=store_trajectory,
        **kwargs,
    )


class HamSys:
    y_dot: Callable
    k_dot: Callable
    yk_dot: Callable
    hamiltonian: Callable
    chi: Callable
    chi_star: Callable
    y_dot_lyap: Callable
    chi_lyap: Callable
    chi_lyap_star: Callable
    coupling: Callable

    def __init__(
        self,
        ndof: float = 1,
        btype: str = 'pq',
        invariants: Mapping[str, Callable] | Sequence[Callable] | None = None,
        **kwargs: Callable | None,
    ) -> None:
        if ndof < 1 or (ndof * 2) % 1 != 0:
            raise ValueError('Number of degrees of freedom should be a positive integer or half-integer (>= 1).')
        self._ndof = int(ndof)
        self._time_dependent = (ndof % 1 == 0.5)
        self.btype = btype
        self._ysplit = 4 if btype == 'pq' else 2
        self._complex = (btype == 'psi')
        self._separable_tracks_k = False
        self.invariants: dict[str, Callable] = _normalize_invariants(invariants)
        for key, value in kwargs.items():
            if value is not None:
                setattr(self, key, value)

    def __repr__(self) -> str:
        ndof_val = self._ndof + 0.5 if self._time_dependent else self._ndof
        hook_names = ('y_dot', 'k_dot', 'yk_dot', 'hamiltonian', 'chi', 'chi_star', 'y_dot_lyap', 'coupling')
        hooks = [h for h in hook_names if hasattr(self, h)]
        inv_s = f", invariants={list(self.invariants.keys())}" if self.invariants else ""
        return f"HamSys(ndof={ndof_val}, btype='{self.btype}', hooks={hooks}{inv_s})"

    def _split(self, y: xp.ndarray, n: int, check_energy: bool = False):
        base = y[:-1] if check_energy else y
        if n == 2:
            half = len(base) // 2
            ys = [base[:half], base[half:]]
        else:
            ys = xp.split(base, n)
        if check_energy:
            ys.append(y[-1])
        return ys

    def _create_function(
        self, t: float, y: xp.ndarray, eqn: Callable, scalar: bool = False
    ) -> float | xp.ndarray:
        half = len(y) // 2
        q, p = y[:half], y[half:]
        res = eqn(*q, *p, t)
        if scalar:
            return xp.asarray(res).item()
        return xp.asarray(res, dtype=xp.float64).ravel()

    def _create_vectorized_function(
        self, t: float, y: xp.ndarray, eqn: Callable, sum_scalar: bool = False
    ) -> float | xp.ndarray:
        half = len(y) // 2
        q, p = y[:half], y[half:]
        res = eqn(q, p, t)
        if sum_scalar:
            return float(xp.sum(xp.asarray(res, dtype=xp.float64)))
        dq, dp = res
        dq_arr = xp.broadcast_to(xp.asarray(dq, dtype=xp.float64), q.shape)
        dp_arr = xp.broadcast_to(xp.asarray(dp, dtype=xp.float64), p.shape)
        return xp.concatenate((dq_arr, dp_arr))

    def _create_psi_function(
        self, t: float, y: xp.ndarray, eqn: Callable, scalar: bool = False
    ) -> float | complex | xp.ndarray:
        psi = xp.asarray(y, dtype=xp.complex128)
        psic = xp.conj(psi)
        res = eqn(*psi, *psic, t)
        if scalar:
            val = xp.asarray(res).item()
            return float(val.real) if isinstance(val, complex) and abs(val.imag) < 1e-14 else val
        return xp.asarray(res, dtype=xp.complex128).flatten()

    def _create_psi_vectorized_function(
        self, t: float, y: xp.ndarray, eqn: Callable, sum_scalar: bool = False
    ) -> float | complex | xp.ndarray:
        psi = xp.asarray(y, dtype=xp.complex128)
        psic = xp.conj(psi)
        res = eqn(psi, psic, t)
        if sum_scalar:
            val = xp.sum(xp.asarray(res)).item()
            return float(val.real) if isinstance(val, complex) and abs(val.imag) < 1e-14 else val
        return xp.broadcast_to(xp.asarray(res, dtype=xp.complex128), psi.shape).copy()

    def _rectify_sol(self, sol: OdeSolution, check_energy: bool = False) -> OdeSolution:
        if not check_energy:
            return sol
        if self._time_dependent:
            sol.y, sol.k = sol.y[:-1, :], sol.y[-1, :]
        if not hasattr(self, 'hamiltonian'):
            raise ValueError("In order to check energy, the attribute 'hamiltonian' must be provided.")
        sol.err = self._compute_energy(sol)
        return sol

    def set_separable_splitting(
        self,
        dT_dp: Callable,
        dV_dq: Callable,
        dV_dt: Callable | None = None,
        order: str = 'drift-kick',
    ) -> None:
        """
        Configure `self.chi` and `self.chi_star` for a separable Hamiltonian
        H(q, p, t) = T(p) + V(q, t) so `integrate(..., extension=False)` can be
        used without writing custom splitting wrappers.
        """
        self.chi, self.chi_star = make_separable_chi(dT_dp, dV_dq, dV_dt=dV_dt, order=order)
        self._separable_tracks_k = dV_dt is not None

    def compute_vector_field(
        self,
        hamiltonian: Callable,
        output: bool = False,
        check_energy: bool = True,
        compute_jacobian: bool = False,
        vectorized: bool = False,
    ) -> None:
        """
        Derives the vector field (equations of motion) from a symbolic Hamiltonian.

        Supports both real canonical variables (`btype='pq'`, with `hamiltonian(*q, *p, t)`)
        and complex canonical variables (`btype='psi'`, with `hamiltonian(*psi, *psi_conj, t)`
        via Wirtinger derivatives `dpsi/dt = -i dH/d(psi*)`).
        """
        if self.btype not in ('pq', 'psi'):
            raise ValueError("Vector-field computation is only implemented for 'pq' and 'psi' variables.")
        import sympy as sp

        t = sp.Symbol('t')
        if self.btype == 'psi':
            if vectorized:
                psi_sym, psic_sym = sp.symbols('psi psic')
                args = (psi_sym, psic_sym, t)
                h_expr = hamiltonian(psi_sym, psic_sym, t)
                dpsi_expr = -sp.I * sp.diff(h_expr, psic_sym)
                if output:
                    print(f'y_dot : {dpsi_expr}')
                func_h = sp.lambdify(args, h_expr, modules='numpy', cse=True)
                self.hamiltonian = partial(self._create_psi_vectorized_function, eqn=func_h, sum_scalar=True)
                func_y = sp.lambdify(args, dpsi_expr, modules='numpy', cse=True)
                self.y_dot = partial(self._create_psi_vectorized_function, eqn=func_y, sum_scalar=False)
                if self._time_dependent and check_energy:
                    eqn_t = -sp.diff(h_expr, t)
                    if output and eqn_t != 0:
                        print(f'k_dot : {eqn_t}')
                    func_t = sp.lambdify(args, eqn_t, modules='numpy', cse=True)
                    self.k_dot = partial(self._create_psi_vectorized_function, eqn=func_t, sum_scalar=True)
                    func_yk_psi_v = sp.lambdify(args, (dpsi_expr, eqn_t), modules='numpy', cse=True)

                    def _yk_dot_psi_vec(t_val: float, y_val: xp.ndarray):
                        psi_v = xp.asarray(y_val, dtype=xp.complex128)
                        dpsi_v, dk_v = func_yk_psi_v(psi_v, xp.conj(psi_v), t_val)
                        dy_out = xp.broadcast_to(xp.asarray(dpsi_v, dtype=xp.complex128), psi_v.shape).copy()
                        dk_sum = xp.sum(xp.asarray(dk_v)).item()
                        if isinstance(dk_sum, complex) and abs(dk_sum.imag) < 1e-14:
                            dk_sum = float(dk_sum.real)
                        return dy_out, dk_sum

                    self.yk_dot = _yk_dot_psi_vec
                return

            psi = sp.symbols(f'psi0:{self._ndof}')
            psic = sp.symbols(f'psic0:{self._ndof}')
            args = (*psi, *psic, t)
            h_expr = hamiltonian(*args)
            eqn = sp.Matrix([-sp.I * sp.diff(h_expr, c) for c in psic])
            if output:
                print(f'y_dot : {list(eqn)}')
            func_h = sp.lambdify(args, h_expr, modules='numpy', cse=True)
            self.hamiltonian = partial(self._create_psi_function, eqn=func_h, scalar=True)
            func_y = sp.lambdify(args, eqn, modules='numpy', cse=True)
            self.y_dot = partial(self._create_psi_function, eqn=func_y, scalar=False)
            if self._time_dependent and check_energy:
                eqn_t = -sp.diff(h_expr, t)
                if output and eqn_t != 0:
                    print(f'k_dot : {eqn_t}')
                func_t = sp.lambdify(args, eqn_t, modules='numpy', cse=True)
                self.k_dot = partial(self._create_psi_function, eqn=func_t, scalar=True)
                func_yk_psi = sp.lambdify(args, (eqn, eqn_t), modules='numpy', cse=True)

                def _yk_dot_psi_std(t_val: float, y_val: xp.ndarray):
                    psi_v = xp.asarray(y_val, dtype=xp.complex128)
                    dy_v, dk_v = func_yk_psi(*psi_v, *xp.conj(psi_v), t_val)
                    dk_item = xp.asarray(dk_v).item()
                    if isinstance(dk_item, complex) and abs(dk_item.imag) < 1e-14:
                        dk_item = float(dk_item.real)
                    return xp.asarray(dy_v, dtype=xp.complex128).ravel(), dk_item

                self.yk_dot = _yk_dot_psi_std
            return

        if vectorized:
            q_sym, p_sym = sp.symbols('q p')
            args = (q_sym, p_sym, t)
            h_expr = hamiltonian(q_sym, p_sym, t)
            dq_expr = sp.diff(h_expr, p_sym)
            dp_expr = -sp.diff(h_expr, q_sym)
            if output:
                print(f'y_dot : [{dq_expr}, {dp_expr}]')
            func_h = sp.lambdify(args, h_expr, modules='numpy', cse=True)
            self.hamiltonian = partial(self._create_vectorized_function, eqn=func_h, sum_scalar=True)
            func_y = sp.lambdify(args, (dq_expr, dp_expr), modules='numpy', cse=True)
            self.y_dot = partial(self._create_vectorized_function, eqn=func_y, sum_scalar=False)
            eqn_t = -sp.diff(h_expr, t)
            if self._time_dependent and check_energy:
                if output and eqn_t != 0:
                    print(f'k_dot : {eqn_t}')
                func_t = sp.lambdify(args, eqn_t, modules='numpy', cse=True)
                self.k_dot = partial(self._create_vectorized_function, eqn=func_t, sum_scalar=True)
                func_yk_vec = sp.lambdify(args, (dq_expr, dp_expr, eqn_t), modules='numpy', cse=True)

                def _yk_dot_pq_vec(t_val: float, y_val: xp.ndarray):
                    half = len(y_val) // 2
                    q_v, p_v = y_val[:half], y_val[half:]
                    dq_v, dp_v, dk_v = func_yk_vec(q_v, p_v, t_val)
                    dq_arr = xp.broadcast_to(xp.asarray(dq_v, dtype=xp.float64), q_v.shape)
                    dp_arr = xp.broadcast_to(xp.asarray(dp_v, dtype=xp.float64), p_v.shape)
                    return xp.concatenate((dq_arr, dp_arr)), float(xp.sum(xp.asarray(dk_v, dtype=xp.float64)))

                self.yk_dot = _yk_dot_pq_vec
            if sp.simplify(sp.diff(h_expr, q_sym, p_sym)) == 0 and sp.diff(dq_expr, t) == 0:
                dT_dp_fn = sp.lambdify((p_sym,), dq_expr, modules='numpy', cse=True)
                dV_dq_fn = sp.lambdify((t, q_sym), sp.diff(h_expr, q_sym), modules='numpy', cse=True)
                dV_dt_fn: Callable | None = None
                if self._time_dependent and check_energy:
                    dV_dt_raw = sp.lambdify((t, q_sym), sp.diff(h_expr, t), modules='numpy', cse=True)

                    def _dV_dt_vec(t_val, q_val):
                        return float(xp.sum(xp.asarray(dV_dt_raw(t_val, q_val), dtype=xp.float64)))

                    dV_dt_fn = _dV_dt_vec
                self.set_separable_splitting(
                    lambda p_val: xp.broadcast_to(xp.asarray(dT_dp_fn(p_val), dtype=xp.float64), p_val.shape),
                    lambda t_val, q_val: xp.broadcast_to(
                        xp.asarray(dV_dq_fn(t_val, q_val), dtype=xp.float64), q_val.shape
                    ),
                    dV_dt=dV_dt_fn,
                )
            if compute_jacobian:
                jac_expr = sp.Matrix([dq_expr, dp_expr]).jacobian([q_sym, p_sym])
                j00 = sp.lambdify(args, jac_expr[0, 0], modules='numpy')
                j01 = sp.lambdify(args, jac_expr[0, 1], modules='numpy')
                j10 = sp.lambdify(args, jac_expr[1, 0], modules='numpy')
                j11 = sp.lambdify(args, jac_expr[1, 1], modules='numpy')

                def _y_dot_lyap_vec(t_val: float, z: xp.ndarray) -> xp.ndarray:
                    n = len(z) // 6
                    q_v, p_v = z[:n], z[n:2 * n]
                    Q = z[2 * n:].reshape((2, 2, n))
                    dy = self.y_dot(t_val, z[:2 * n])
                    a00 = xp.broadcast_to(xp.asarray(j00(q_v, p_v, t_val), dtype=xp.float64), (n,))
                    a01 = xp.broadcast_to(xp.asarray(j01(q_v, p_v, t_val), dtype=xp.float64), (n,))
                    a10 = xp.broadcast_to(xp.asarray(j10(q_v, p_v, t_val), dtype=xp.float64), (n,))
                    a11 = xp.broadcast_to(xp.asarray(j11(q_v, p_v, t_val), dtype=xp.float64), (n,))
                    dQ = xp.empty_like(Q)
                    dQ[0] = a00 * Q[0] + a01 * Q[1]
                    dQ[1] = a10 * Q[0] + a11 * Q[1]
                    return xp.concatenate((dy, dQ.ravel()))

                self.y_dot_lyap = _y_dot_lyap_vec
            return

        q = sp.symbols(f'q0:{self._ndof}')
        p = sp.symbols(f'p0:{self._ndof}')
        args = (*q, *p, t)
        h_expr = hamiltonian(*args)
        grad_q = sp.derive_by_array(h_expr, q)
        grad_p = sp.derive_by_array(h_expr, p)
        eqn = sp.Matrix([*grad_p, *[-item for item in grad_q]])
        if output:
            print(f'y_dot : {list(eqn)}')
        func_h = sp.lambdify(args, h_expr, modules='numpy', cse=True)
        self.hamiltonian = partial(self._create_function, eqn=func_h, scalar=True)
        func_y = sp.lambdify(args, eqn, modules='numpy', cse=True)
        self.y_dot = partial(self._create_function, eqn=func_y, scalar=False)
        if self._time_dependent and check_energy:
            eqn_t = -sp.diff(h_expr, t)
            if output and eqn_t != 0:
                print(f'k_dot : {eqn_t}')
            func_t = sp.lambdify(args, eqn_t, modules='numpy', cse=True)
            self.k_dot = partial(self._create_function, eqn=func_t, scalar=True)
            func_yk_std = sp.lambdify(args, (eqn, eqn_t), modules='numpy', cse=True)

            def _yk_dot_pq_std(t_val: float, y_val: xp.ndarray):
                half = len(y_val) // 2
                dy_v, dk_v = func_yk_std(*y_val[:half], *y_val[half:], t_val)
                return xp.asarray(dy_v, dtype=xp.float64).ravel(), xp.asarray(dk_v).item()

            self.yk_dot = _yk_dot_pq_std

        is_separable = all(
            sp.simplify(sp.diff(grad_p[i], q[j])) == 0
            for i in range(self._ndof)
            for j in range(self._ndof)
        ) and all(sp.diff(grad_p[i], t) == 0 for i in range(self._ndof))
        if is_separable:
            dT_dp_raw = sp.lambdify(p, list(grad_p), modules='numpy', cse=True)
            dV_dq_raw = sp.lambdify((t, *q), list(grad_q), modules='numpy', cse=True)
            dV_dt_fn_std: Callable | None = None
            if self._time_dependent and check_energy:
                dV_dt_raw = sp.lambdify((t, *q), sp.diff(h_expr, t), modules='numpy', cse=True)

                def _dV_dt_std(t_val, q_val):
                    return xp.asarray(dV_dt_raw(t_val, *q_val)).item()

                dV_dt_fn_std = _dV_dt_std
            self.set_separable_splitting(
                lambda p_val: xp.asarray(dT_dp_raw(*p_val), dtype=xp.float64).ravel(),
                lambda t_val, q_val: xp.asarray(dV_dq_raw(t_val, *q_val), dtype=xp.float64).ravel(),
                dV_dt=dV_dt_fn_std,
            )

        if compute_jacobian:
            state_syms = (*q, *p)
            d = 2 * self._ndof
            jac_expr = eqn.jacobian(state_syms)
            jac_fn = sp.lambdify(args, jac_expr, modules='numpy', cse=True)

            def _y_dot_lyap_coupled(t_val: float, z: xp.ndarray) -> xp.ndarray:
                y_part = z[:d]
                Q = z[d:].reshape((d, d))
                q_v, p_v = y_part[:self._ndof], y_part[self._ndof:]
                J = xp.asarray(jac_fn(*q_v, *p_v, t_val), dtype=xp.float64).reshape((d, d))
                dy = self.y_dot(t_val, y_part)
                return xp.concatenate((dy, (J @ Q).ravel()))

            self.y_dot_lyap = _y_dot_lyap_coupled

    def _compute_energy(self, sol: OdeSolution, maxerror: bool = True) -> xp.ndarray:
        val_h = xp.asarray([self.hamiltonian(t, y) for t, y in zip(sol.t, sol.y.T)]).reshape(-1)
        if self._time_dependent:
            val_h = val_h + xp.asarray(sol.k).reshape(-1)
        return xp.max(xp.abs(val_h - val_h[0])) if maxerror else val_h

    def _compute_invariants_err(self, sol: OdeSolution, inv_map: dict[str, Callable]) -> dict[str, float]:
        errs: dict[str, float] = {}
        for name, fn in inv_map.items():
            v0 = xp.asarray(fn(float(sol.t[0]), sol.y[:, 0]))
            max_drift = 0.0
            for t_val, y_val in zip(sol.t[1:], sol.y.T[1:]):
                drift = float(xp.max(xp.abs(xp.asarray(fn(float(t_val), y_val)) - v0)))
                if drift > max_drift:
                    max_drift = drift
            errs[name] = max_drift
        return errs

    def _y_dot_ext(self, t: float, z: xp.ndarray) -> xp.ndarray:
        y_phys = z[:-1]
        if hasattr(self, 'yk_dot') and callable(self.yk_dot):
            dy, dk = self.yk_dot(t, y_phys)
            return xp.concatenate((dy, dk), axis=None)
        return xp.concatenate((self.y_dot(t, y_phys), self.k_dot(t, y_phys)), axis=None)

    def integrate(
        self,
        z0: ArrayLike,
        t_eval: ArrayLike,
        params: Parameters,
        command: Callable | None = None,
        events: Callable | Sequence[Callable] | None = None,
        exact_t_eval: bool = False,
        store_trajectory: bool = True,
        **kwargs,
    ) -> OdeSolution:
        """
        Integrate the Hamiltonian system using an IVP solver, explicit symplectic
        splitting solver, extended phase-space symplectic solver, or implicit
        Gauss-Legendre symplectic solver (`'IM2'`, `'GL4'`, `'GL6'`).
        """
        solver = params.solver
        is_custom_explicit = isinstance(solver, SymplecticIntegrator)
        is_custom_implicit = isinstance(solver, ImplicitSymplecticIntegrator)
        is_ivp = isinstance(solver, str) and solver in IVP_METHODS
        is_implicit = is_custom_implicit or (isinstance(solver, str) and solver in IMPLICIT_METHODS)
        is_explicit_symp = is_custom_explicit or (
            isinstance(solver, str) and (solver in METHODS or is_yoshida_format(solver))
        )

        if not (is_ivp or is_implicit or is_explicit_symp):
            raise ValueError(
                f"Solver '{solver}' not recognized. "
                f"Valid solvers are {ALL_METHODS}, Yo# (# a positive even integer), "
                f"or a SymplecticIntegrator / ImplicitSymplecticIntegrator instance."
            )

        check_energy_ = bool(params.check_energy and self._time_dependent)
        inv_map = _normalize_invariants(getattr(self, 'invariants', None))

        if is_ivp or is_implicit or (is_explicit_symp and params.extension):
            if not hasattr(self, 'y_dot'):
                raise ValueError("In order to use an IVP, implicit, or extended solver, 'y_dot' must be provided.")
        if is_explicit_symp and not params.extension:
            if not hasattr(self, 'chi') or not hasattr(self, 'chi_star'):
                raise ValueError("In order to use a symplectic integrator, 'chi' and 'chi_star' must be provided.")
        if params.check_energy and not hasattr(self, 'hamiltonian'):
            raise ValueError("In order to check energy, the attribute 'hamiltonian' must be provided.")
        if (is_ivp or is_implicit) and check_energy_ and not (hasattr(self, 'k_dot') or hasattr(self, 'yk_dot')):
            raise ValueError(
                "In order to check energy for a time-dependent system, 'k_dot' or 'yk_dot' must be provided."
            )

        if is_ivp and command is not None:
            params.logger.warning(
                "'command' callback is only supported for symplectic solvers and is ignored for IVP solvers."
            )
        if (is_ivp or is_implicit) and params.backend != 'numpy':
            params.logger.warning(
                f"backend='{params.backend}' is only supported for explicit and extended symplectic solvers; "
                f"using 'numpy' for '{solver}'."
            )

        # Preserve Array API / GPU array types for explicit solvers; use NumPy for SciPy IVP / implicit
        z0_host = to_numpy(z0)
        t_eval_arr = xp.asarray(t_eval, dtype=xp.float64)
        compiled_stream = (params.backend in ('numba', 'jax')) and (not store_trajectory) and is_explicit_symp

        # Online observer for streaming mode (store_trajectory=False)
        online_e0: list[float | None] = [None]
        online_max_err: list[float] = [0.0]
        online_inv0: dict[str, Any] = {}
        online_inv_err: dict[str, float] = {name: 0.0 for name in inv_map}

        def _make_observer(has_k_in_state: bool = False):
            if store_trajectory or compiled_stream or (not params.check_energy and not inv_map):
                return None

            def _obs(t_val: float, y_state, k_val: float | None = None):
                y_h = to_numpy(y_state)
                k_v: float | None
                if has_k_in_state:
                    k_v = float(y_h[-1])
                    y_phys = y_h[:-1]
                else:
                    k_v = k_val
                    y_phys = y_h
                if params.check_energy and (not self._time_dependent or k_v is not None):
                    h_val = float(xp.asarray(self.hamiltonian(t_val, y_phys)).item())
                    if self._time_dependent and k_v is not None:
                        h_val += k_v
                    if online_e0[0] is None:
                        online_e0[0] = h_val
                    else:
                        d = abs(h_val - online_e0[0])
                        if d > online_max_err[0]:
                            online_max_err[0] = d
                for name, fn in inv_map.items():
                    v = xp.asarray(fn(t_val, y_phys))
                    if name not in online_inv0:
                        online_inv0[name] = v
                    else:
                        d = float(xp.max(xp.abs(v - online_inv0[name])))
                        if d > online_inv_err[name]:
                            online_inv_err[name] = d

            return _obs

        start_cpu = time.process_time()
        start_wall = time.perf_counter()
        if is_ivp:
            z0_ivp = z0_host
            if check_energy_:
                dtype = xp.result_type(z0_ivp, xp.float64)
                z0_ivp = xp.concatenate([z0_ivp.astype(dtype), xp.zeros(1, dtype=dtype)])
            filtered_kwargs = clean_keywords(kwargs)
            if events is not None:
                if check_energy_:
                    ev_list = [events] if callable(events) else list(events)
                    wrapped_events = []
                    for ev in ev_list:
                        def _wrap(t_v, z_v, _ev=ev):
                            return _ev(t_v, z_v[:-1])
                        setattr(_wrap, 'terminal', getattr(ev, 'terminal', False))
                        setattr(_wrap, 'direction', getattr(ev, 'direction', 0))
                        wrapped_events.append(_wrap)
                    filtered_kwargs['events'] = wrapped_events
                else:
                    filtered_kwargs['events'] = events
            sol = solve_ivp(
                self._y_dot_ext if check_energy_ else self.y_dot,
                (float(t_eval_arr[0]), float(t_eval_arr[-1])),
                z0_ivp,
                t_eval=t_eval_arr if store_trajectory else None,
                method=solver,
                atol=params.tol,
                rtol=params.tol,
                max_step=params.step,
                **filtered_kwargs,
            )
            if check_energy_ and getattr(sol, 'y_events', None) is not None:
                sol.y_events = _strip_k_from_y_events(sol.y_events)
            sol = self._rectify_sol(sol, check_energy=check_energy_)
            if params.check_energy and not check_energy_:
                sol.err = self._compute_energy(sol)
            sol.step = params.step
            if inv_map:
                sol.invariants_err = self._compute_invariants_err(sol, inv_map)
        elif is_implicit:
            z0_imp = z0_host
            if check_energy_:
                dtype = xp.result_type(z0_imp, xp.float64)
                z0_imp = xp.concatenate([z0_imp.astype(dtype), xp.zeros(1, dtype=dtype)])
            imp_events = events
            if check_energy_ and events is not None:
                ev_list = [events] if callable(events) else list(events)
                imp_events = []
                for ev in ev_list:
                    def _wrap_imp(t_v, z_v, _ev=ev):
                        return _ev(t_v, z_v[:-1])
                    setattr(_wrap_imp, 'terminal', getattr(ev, 'terminal', False))
                    setattr(_wrap_imp, 'direction', getattr(ev, 'direction', 0))
                    imp_events.append(_wrap_imp)
            sol = solve_ivp_symp_implicit(
                self._y_dot_ext if check_energy_ else self.y_dot,
                (float(t_eval_arr[0]), float(t_eval_arr[-1])),
                z0_imp,
                params=params,
                t_eval=t_eval_arr,
                command=(lambda t_v, z_v: command(t_v, z_v[:-1])) if (command and check_energy_) else command,
                events=imp_events,
                exact_t_eval=exact_t_eval,
                store_trajectory=store_trajectory,
                _step_observer=_make_observer(has_k_in_state=check_energy_),
            )
            if check_energy_ and getattr(sol, 'y_events', None) is not None:
                sol.y_events = _strip_k_from_y_events(sol.y_events)
            if store_trajectory:
                sol = self._rectify_sol(sol, check_energy=check_energy_)
                if params.check_energy and not check_energy_:
                    sol.err = self._compute_energy(sol)
                if inv_map:
                    sol.invariants_err = self._compute_invariants_err(sol, inv_map)
            else:
                if check_energy_:
                    sol.y, sol.k = sol.y[:-1, :], sol.y[-1, :]
                if params.check_energy:
                    sol.err = online_max_err[0]
                if inv_map:
                    sol.invariants_err = online_inv_err
        elif params.extension:
            sol = solve_ivp_sympext(
                self,
                (float(t_eval_arr[0]), float(t_eval_arr[-1])),
                z0,
                t_eval=t_eval_arr,
                params=params,
                command=command,
                events=events,
                exact_t_eval=exact_t_eval,
                store_trajectory=store_trajectory,
                _step_observer=_make_observer(has_k_in_state=False),
            )
            if store_trajectory:
                if inv_map:
                    sol.invariants_err = self._compute_invariants_err(sol, inv_map)
            else:
                if params.check_energy:
                    sol.err = self._compute_energy(sol) if compiled_stream else online_max_err[0]
                if inv_map:
                    sol.invariants_err = (
                        self._compute_invariants_err(sol, inv_map) if compiled_stream else online_inv_err
                    )
        else:
            symp_z0 = z0
            auto_appended_k = False
            expected_base = self._ndof if self._complex else 2 * self._ndof
            if check_energy_ and self._separable_tracks_k and len(z0_host) == expected_base:
                dtype = xp.result_type(z0_host, xp.float64)
                symp_z0 = xp.concatenate([z0_host.astype(dtype), xp.zeros(1, dtype=dtype)])
                auto_appended_k = True
            has_k_state = auto_appended_k or (self._time_dependent and len(z0_host) == expected_base + 1)
            symp_events = events
            if auto_appended_k and events is not None:
                ev_list = [events] if callable(events) else list(events)
                symp_events = []
                for ev in ev_list:
                    def _wrap_s(t_v, z_v, _ev=ev):
                        return _ev(t_v, z_v[:-1])
                    setattr(_wrap_s, 'terminal', getattr(ev, 'terminal', False))
                    setattr(_wrap_s, 'direction', getattr(ev, 'direction', 0))
                    symp_events.append(_wrap_s)
            sol = solve_ivp_symp(
                self.chi,
                self.chi_star,
                (float(t_eval_arr[0]), float(t_eval_arr[-1])),
                symp_z0,
                t_eval=t_eval_arr,
                params=params,
                command=(lambda t_v, z_v: command(t_v, z_v[:-1])) if (command and auto_appended_k) else command,
                events=symp_events,
                exact_t_eval=exact_t_eval,
                store_trajectory=store_trajectory,
                _step_observer=_make_observer(has_k_in_state=has_k_state),
            )
            if auto_appended_k and getattr(sol, 'y_events', None) is not None:
                sol.y_events = _strip_k_from_y_events(sol.y_events)
            if store_trajectory:
                if params.check_energy:
                    if self._time_dependent:
                        if sol.y.shape[0] == expected_base + 1:
                            sol = self._rectify_sol(sol, check_energy=True)
                        else:
                            sol.err = None
                            params.logger.warning(
                                "Energy check for time-dependent systems with extension=False requires k as the last "
                                "state variable (or configure via set_separable_splitting with dV_dt)."
                            )
                    else:
                        sol.err = self._compute_energy(sol)
                if inv_map:
                    sol.invariants_err = self._compute_invariants_err(sol, inv_map)
            else:
                if has_k_state:
                    sol.y, sol.k = sol.y[:-1, :], sol.y[-1, :]
                if params.check_energy:
                    if not self._time_dependent or has_k_state:
                        sol.err = self._compute_energy(sol) if compiled_stream else online_max_err[0]
                    else:
                        sol.err = None
                if inv_map:
                    sol.invariants_err = (
                        self._compute_invariants_err(sol, inv_map) if compiled_stream else online_inv_err
                    )

        sol.solver = str(solver)
        sol.cpu_time = time.process_time() - start_cpu
        sol.wall_time = time.perf_counter() - start_wall
        params.logger.info(
            f"Computation finished in {format_duration(sol.wall_time)} wall ({format_duration(sol.cpu_time)} cpu)"
        )
        if getattr(sol, 'err', None) is not None:
            params.logger.info(f"with error in energy = {sol.err:.2e}")
        if getattr(sol, 'invariants_err', None):
            inv_str = ", ".join(f"{k}={v:.2e}" for k, v in sol.invariants_err.items())
            params.logger.info(f"with invariant errors: {inv_str}")
        if hasattr(sol, 'proj_dist'):
            params.logger.info(f"with projection ({sol.projection}) distance = {sol.proj_dist:.2e}")
        return sol

    def integrate_ensemble(
        self,
        z0_list: Sequence[ArrayLike],
        t_eval: ArrayLike,
        params: Parameters,
        max_workers: int | None = None,
        executor: str = 'thread',
        chunksize: int = 1,
        events: Callable | Sequence[Callable] | None = None,
        exact_t_eval: bool = False,
        store_trajectory: bool = True,
        **kwargs,
    ) -> list[OdeSolution]:
        """
        Integrate an ensemble of initial conditions `z0_list` sequentially, in parallel
        across threads/processes, or as a fused `jax.vmap` GPU/CPU batch when
        `params.backend == 'jax'`.

        Args:
            z0_list : sequence of array_like or 2-D array of shape (n_traj, state_dim)
                Initial conditions to integrate.
            t_eval : array_like
                Evaluation times.
            params : Parameters
                Integration parameters. Per-trajectory logging/progress is suppressed
                automatically; set `params.progress=True` to track ensemble progress.
                When `params.backend == 'jax'` and an explicit or extended symplectic
                solver is used (without `events` or `exact_t_eval`), all trajectories
                are compiled and executed simultaneously with `jax.jit(jax.vmap(...))`.
            max_workers : int, optional
                Number of parallel workers. `1` runs sequentially; `None` uses executor default.
            executor : {'thread', 'process'}, optional
                Concurrency backend when `max_workers != 1`. Default is `'thread'`.
                For `'process'`, callbacks on `HamSys` must be top-level picklable functions.
            chunksize : int, optional
                Batch size per worker task when `executor='process'`. Default is `1`.

        Returns:
            list of OdeSolution
                One solution object per initial condition in `z0_list`.
        """
        if executor not in ('thread', 'process'):
            raise ValueError("executor must be 'thread' or 'process'.")
        if chunksize < 1:
            raise ValueError("chunksize must be a positive integer.")
        ic_list = [xp.asarray(z0) for z0 in z0_list]
        sub_params = replace(params, display=False, progress=False)
        inv_map = _normalize_invariants(getattr(self, 'invariants', None))

        start_wall = time.perf_counter()

        # Fused jax.vmap batch execution when backend='jax'
        solver = params.solver
        is_explicit_symp = isinstance(solver, SymplecticIntegrator) or (
            isinstance(solver, str) and (solver in METHODS or is_yoshida_format(solver))
        )
        if (
            params.backend == 'jax'
            and is_explicit_symp
            and events is None
            and not exact_t_eval
            and len(ic_list) >= 1
        ):
            jax_mod, jnp_mod, _ = _import_jax()
            t_eval_arr = xp.asarray(t_eval, dtype=xp.float64)
            t_span = (float(t_eval_arr[0]), float(t_eval_arr[-1]))
            nstep, step_ = adjust_step(t_span, params.step, t_eval_arr)
            integrator = _build_explicit_integrator(params.solver, step_)
            times = xp.linspace(t_span[0], t_span[1], nstep + 1, dtype=xp.float64)
            eval_indices: NDArray[xp.intp] = (
                _match_eval_indices(times, t_eval_arr) if store_trajectory else xp.empty(0, dtype=xp.intp)
            )
            check_energy_ = bool(params.check_energy and self._time_dependent)

            if params.extension:
                m = int(ic_list[0].size)
                two_m = 2 * m
                dtype_np = xp.complex128 if self._complex else xp.float64
                default_proj = None if params.omega is not None else 'midpoint'
                projection = params.projection if params.projection is not None else default_proj
                y_ext_batch = []
                for z0_i in ic_list:
                    ye = xp.tile(z0_i.ravel(), 2).astype(dtype_np)
                    if check_energy_:
                        ye = xp.concatenate((ye, xp.zeros((1,), dtype=dtype_np)))
                    y_ext_batch.append(ye)
                batch_ext_j = jnp_mod.asarray(xp.stack(y_ext_batch, axis=0))
                single_ext = make_jax_sympext_solver(
                    integrator=integrator,
                    hs=self,
                    m=m,
                    eval_indices=eval_indices,
                    nstep=nstep,
                    check_energy=check_energy_,
                    omega=params.omega,
                    diss=params.diss,
                    projection=projection,
                    tol=params.tol,
                    max_iter=params.max_iter,
                    store_trajectory=store_trajectory,
                )
                vmap_ext = jax_mod.jit(jax_mod.vmap(single_ext, in_axes=(None, 0)))
                ts_b, ys_ext_b, dists_b = vmap_ext(t_span[0], batch_ext_j)
                ts_h = to_numpy(ts_b)
                ys_ext_h = to_numpy(ys_ext_b)
                dists_h = to_numpy(dists_b)
                results_jax: list[OdeSolution] = []
                for idx in range(len(ic_list)):
                    ye_i = ys_ext_h[idx]
                    y_phys_i = 0.5 * (ye_i[:m, :] + ye_i[m:two_m, :])
                    sol_i = OdeSolution(t=xp.asarray(ts_h[idx], dtype=xp.float64), y=y_phys_i, step=step_)
                    sol_i.solver = str(solver)
                    sol_i.proj_dist = float(dists_h[idx])
                    sol_i.projection = 'none' if projection is None else projection
                    if check_energy_:
                        sol_i.k = 0.5 * ye_i[-1, :]
                    if params.check_energy:
                        sol_i.err = self._compute_energy(sol_i)
                    if inv_map:
                        sol_i.invariants_err = self._compute_invariants_err(sol_i, inv_map)
                    results_jax.append(sol_i)
                params.logger.info(
                    f"Ensemble ({len(ic_list)} trajectories, jax.vmap) finished in "
                    f"{format_duration(time.perf_counter() - start_wall)}"
                )
                return results_jax

            if integrator.processor is None and integrator.processor_inv is None:
                expected_base = self._ndof if self._complex else 2 * self._ndof
                auto_k = bool(check_energy_ and self._separable_tracks_k and len(ic_list[0]) == expected_base)
                has_k_state = auto_k or (self._time_dependent and len(ic_list[0]) == expected_base + 1)
                batch_list = []
                for z0_i in ic_list:
                    dt_i = xp.result_type(z0_i, xp.float64)
                    arr_i = z0_i.astype(dt_i)
                    if auto_k:
                        arr_i = xp.concatenate([arr_i, xp.zeros(1, dtype=dt_i)])
                    batch_list.append(arr_i)
                batch_symp_j = jnp_mod.asarray(xp.stack(batch_list, axis=0))
                single_symp = make_jax_symp_solver(
                    integrator, self.chi, self.chi_star, eval_indices, nstep, store_trajectory=store_trajectory
                )
                vmap_symp = jax_mod.jit(jax_mod.vmap(single_symp, in_axes=(None, 0)))
                ts_b, ys_b = vmap_symp(t_span[0], batch_symp_j)
                ts_h = to_numpy(ts_b)
                ys_h = to_numpy(ys_b)
                results_jax_s: list[OdeSolution] = []
                for idx in range(len(ic_list)):
                    sol_i = OdeSolution(t=xp.asarray(ts_h[idx], dtype=xp.float64), y=ys_h[idx], step=step_)
                    sol_i.solver = str(solver)
                    if has_k_state:
                        sol_i.y, sol_i.k = sol_i.y[:-1, :], sol_i.y[-1, :]
                    if params.check_energy and (not self._time_dependent or has_k_state):
                        sol_i.err = self._compute_energy(sol_i)
                    if inv_map:
                        sol_i.invariants_err = self._compute_invariants_err(sol_i, inv_map)
                    results_jax_s.append(sol_i)
                params.logger.info(
                    f"Ensemble ({len(ic_list)} trajectories, jax.vmap) finished in "
                    f"{format_duration(time.perf_counter() - start_wall)}"
                )
                return results_jax_s

        pbar = _ProgressBar(len(ic_list), enabled=params.progress, desc="Ensemble")
        results: list[OdeSolution] = []
        try:
            if max_workers == 1 or len(ic_list) <= 1:
                for idx, z0_i in enumerate(ic_list):
                    results.append(
                        self.integrate(
                            z0_i,
                            t_eval,
                            sub_params,
                            events=events,
                            exact_t_eval=exact_t_eval,
                            store_trajectory=store_trajectory,
                            **kwargs,
                        )
                    )
                    pbar.update(idx + 1)
            elif executor == 'thread':
                def _run_one(z0_i):
                    return self.integrate(
                        z0_i,
                        t_eval,
                        sub_params,
                        events=events,
                        exact_t_eval=exact_t_eval,
                        store_trajectory=store_trajectory,
                        **kwargs,
                    )

                with ThreadPoolExecutor(max_workers=max_workers) as t_pool:
                    futures = [t_pool.submit(_run_one, z0_i) for z0_i in ic_list]
                    for idx, fut in enumerate(futures):
                        results.append(fut.result())
                        pbar.update(idx + 1)
            else:
                payloads = [
                    (self, z0_i, t_eval, sub_params, events, exact_t_eval, store_trajectory, kwargs)
                    for z0_i in ic_list
                ]
                with ProcessPoolExecutor(max_workers=max_workers) as p_pool:
                    for idx, res in enumerate(p_pool.map(_ensemble_worker, payloads, chunksize=chunksize)):
                        results.append(res)
                        pbar.update(idx + 1)
        finally:
            pbar.close()
        params.logger.info(
            f"Ensemble ({len(ic_list)} trajectories) finished in {format_duration(time.perf_counter() - start_wall)}"
        )
        return results

    def compute_lyapunov(
        self,
        tf: float,
        z0: ArrayLike,
        reortho_dt: float,
        params: Parameters,
        coupled: bool = False,
        **kwargs,
    ) -> xp.ndarray:
        """
        Compute the Lyapunov spectrum using periodic QR re-orthonormalization.
        """
        solver = params.solver
        use_symp = isinstance(solver, SymplecticIntegrator) or (
            isinstance(solver, str) and (solver in METHODS or is_yoshida_format(solver))
        )
        if not use_symp and not (isinstance(solver, str) and solver in IVP_METHODS):
            raise ValueError(
                f"Solver {solver} is not recognized for Lyapunov exponent computation. "
                f"Available solvers are {METHODS + IVP_METHODS} or Yo# with # a positive even integer."
            )
        if use_symp:
            if not hasattr(self, 'chi_lyap') or not hasattr(self, 'chi_lyap_star'):
                raise ValueError(
                    "In order to use a symplectic solver for Lyapunov exponent computation, "
                    "'chi_lyap' and 'chi_lyap_star' must be provided (or choose an IVP solver)."
                )
        else:
            if not hasattr(self, 'y_dot_lyap'):
                raise ValueError("In order to compute the Lyapunov spectrum, 'y_dot_lyap' must be provided.")

        if reortho_dt <= 0 or tf <= 0:
            raise ValueError("Both 'tf' and 'reortho_dt' must be positive.")
        z0_arr = xp.asarray(z0, dtype=xp.float64)
        if len(z0_arr) % 2 != 0:
            raise ValueError("'z0' must have even length.")
        n_steps = int(xp.floor(tf / reortho_dt + 1e-12))
        if n_steps < 1:
            raise ValueError("'tf' must be greater than or equal to 'reortho_dt'.")

        filtered_kwargs = clean_keywords(kwargs)
        start = time.perf_counter()
        t = 0.0
        pbar = _ProgressBar(n_steps, enabled=params.progress, desc="Lyapunov")

        def _advance(t_start: float, t_end: float, state: xp.ndarray) -> xp.ndarray:
            if use_symp:
                sol_s = solve_ivp_symp(
                    self.chi_lyap, self.chi_lyap_star, (t_start, t_end), state,
                    t_eval=[t_start, t_end], params=replace(params, progress=False),
                )
                return sol_s.y[:, -1]
            sol_i = solve_ivp(
                self.y_dot_lyap,
                (t_start, t_end),
                state,
                t_eval=[t_end],
                method=solver,
                atol=params.tol,
                rtol=params.tol,
                max_step=params.step,
                **filtered_kwargs,
            )
            if not sol_i.success:
                raise RuntimeError(f"IVP solver failed during Lyapunov computation: {sol_i.message}")
            return sol_i.y[:, -1]

        try:
            if coupled:
                d = len(z0_arr)
                lyap_sum = xp.zeros(d, dtype=xp.float64)
                z = xp.concatenate((z0_arr, xp.eye(d, dtype=xp.float64).ravel()))
                for step_i in range(n_steps):
                    z_next = _advance(t, t + reortho_dt, z)
                    y_part = z_next[:d]
                    Q = z_next[d:].reshape((d, d))
                    q_mat, r_mat = xp.linalg.qr(Q)
                    lyap_sum += xp.log(xp.abs(xp.diag(r_mat)))
                    t += reortho_dt
                    z = xp.concatenate((y_part, q_mat.ravel()))
                    pbar.update(step_i + 1)
                params.logger.info(f"Computation finished in {format_duration(time.perf_counter() - start)}")
                return xp.sort(lyap_sum / t)

            n = len(z0_arr) // 2
            lyap_sum_u = xp.zeros((2, n), dtype=xp.float64)
            z = xp.concatenate((z0_arr, xp.ones(n), xp.zeros(n), xp.zeros(n), xp.ones(n)), axis=None)
            for step_i in range(n_steps):
                z_next = _advance(t, t + reortho_dt, z)
                y_part = z_next[:2 * n]
                Q_u = xp.moveaxis(z_next[2 * n:].reshape((2, 2, n)), -1, 0)
                for i in range(n):
                    q_mat, r_mat = xp.linalg.qr(Q_u[i])
                    lyap_sum_u[:, i] += xp.log(xp.abs(xp.diag(r_mat)))
                    Q_u[i] = q_mat
                t += reortho_dt
                z = xp.concatenate((y_part, xp.moveaxis(Q_u, 0, -1)), axis=None)
                pbar.update(step_i + 1)
            params.logger.info(f"Computation finished in {format_duration(time.perf_counter() - start)}")
            return xp.sort(lyap_sum_u / t, axis=0)
        finally:
            pbar.close()

    def save_data(
        self,
        params: Parameters | None = None,
        filename: str = 'hamsys',
        author: str = '',
        fmt: str | None = None,
        **results,
    ) -> Path:
        """
        Save metadata, parameters, and simulation results to a `.mat` or `.npz` file.
        """
        now = datetime.now()
        timestamp = now.strftime("%Y%m%d_%H%M%S")
        path = Path(filename)
        if fmt is None:
            ext = path.suffix.lower().lstrip('.')
            fmt = ext if ext in ('mat', 'npz') else 'mat'
        if fmt not in ('mat', 'npz'):
            raise ValueError(f"Unsupported save format '{fmt}'. Expected 'mat' or 'npz'.")
        save_path = path.parent / f"{path.stem}_{timestamp}.{fmt}"

        def sanitize(data):
            if isinstance(data, dict):
                return {
                    k: sanitize(v)
                    for k, v in data.items()
                    if not isinstance(v, (logging.Logger, _DisplayLogger))
                }
            elif isinstance(data, (list, tuple)):
                return [sanitize(i) for i in data if not isinstance(i, (logging.Logger, _DisplayLogger))]
            elif isinstance(data, (SymplecticIntegrator, ImplicitSymplecticIntegrator)):
                return str(data)
            return data if data is not None else ""

        metadata = {
            'author': author or 'cristel.chandre@cnrs.fr',
            'date': now.strftime("%B %d, %Y"),
            'ndof': getattr(self, '_ndof', None),
            'btype': getattr(self, 'btype', None),
        }
        params_dict = sanitize(asdict(params)) if params else {}
        output = {'metadata': metadata, 'params': params_dict, 'results': results}
        try:
            if fmt == 'mat':
                savemat(save_path, sanitize(output))
            else:
                flat = {}
                for k, v in metadata.items():
                    flat[f'metadata__{k}'] = xp.asarray(v if v is not None else "")
                for k, v in params_dict.items():
                    flat[f'params__{k}'] = xp.asarray(v if v is not None else "")
                for k, v in results.items():
                    flat[f'results__{k}'] = xp.asarray(v)
                cast(Any, xp.savez)(save_path, **flat)
            logger = getattr(params, 'logger', None)
            if logger:
                logger.info(f"Results successfully saved to {save_path}")
            else:
                print(f"Results saved to {save_path}")
            return save_path
        except Exception as e:
            error_msg = f"Failed to save data to {save_path}: {e}"
            logger = getattr(params, 'logger', None)
            if logger:
                logger.error(error_msg)
            else:
                print(error_msg)
            raise
