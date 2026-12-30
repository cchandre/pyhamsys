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

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import partial
import inspect
import logging
import os
import sys
import time
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import solve_ivp
from scipy.optimize import OptimizeResult, brentq, root

from .accelerate import (
    BACKENDS,
    _import_cupy,
    _import_jax,
    _import_numba,
    make_jax_symp_solver,
    make_jax_sympext_solver,
    run_numba_symp,
    run_numba_sympext,
)
from .backend import get_array_module, is_immutable_array, to_numpy
from .integrators import ImplicitSymplecticIntegrator, SymplecticIntegrator

_PACKAGE_LOGGER = logging.getLogger("pyhamsys")
_PACKAGE_LOGGER.addHandler(logging.NullHandler())


def format_duration(seconds: float) -> str:
    """Format an elapsed duration in seconds into a human-readable string."""
    if seconds < 1e-3:
        return f"{seconds * 1e6:.1f} us"
    if seconds < 1.0:
        return f"{seconds * 1e3:.2f} ms"
    if seconds < 60.0:
        return f"{seconds:.3f} s"
    mins, rem = divmod(seconds, 60.0)
    if mins < 60.0:
        return f"{int(mins)}m {rem:.1f}s"
    hours, mins = divmod(mins, 60.0)
    return f"{int(hours)}h {int(mins)}m {rem:.0f}s"


class CustomFormatter(logging.Formatter):
    GRAY = "\033[90m"
    RED = "\033[91m"
    RESET = "\033[0m"
    FORMAT = "        %(message)s"

    def _use_color(self) -> bool:
        if os.environ.get("NO_COLOR") is not None:
            return False
        stream = getattr(sys, "stderr", None)
        return bool(stream is not None and hasattr(stream, "isatty") and stream.isatty())

    def format(self, record):
        if self._use_color():
            color = self.RED if record.levelno >= logging.ERROR else self.GRAY
            log_fmt = f"{color}{self.FORMAT}{self.RESET}"
        else:
            log_fmt = self.FORMAT
        formatter = logging.Formatter(log_fmt)
        return formatter.format(record)


class _ProgressBar:
    """Zero-dependency inline progress bar (uses `tqdm` automatically if installed)."""

    def __init__(self, total: int, enabled: bool = False, desc: str = "Integrating") -> None:
        self.total = max(1, int(total))
        self.enabled = bool(enabled)
        self.desc = desc
        self._start = time.perf_counter()
        self._last_draw = 0.0
        self._tqdm = None
        self._count = 0
        if self.enabled:
            try:
                from tqdm import tqdm

                self._tqdm = tqdm(total=self.total, desc=desc, leave=False)
            except ImportError:
                self._tqdm = None

    def update(self, step: int) -> None:
        if not self.enabled:
            return
        if self._tqdm is not None:
            delta = step - self._count
            if delta > 0:
                self._tqdm.update(delta)
                self._count = step
            return
        now = time.perf_counter()
        if step < self.total and (now - self._last_draw) < 0.1:
            return
        self._last_draw = now
        frac = min(1.0, max(0.0, step / self.total))
        elapsed = now - self._start
        eta = (elapsed / frac - elapsed) if frac > 1e-6 else 0.0
        bar_len = 24
        filled = int(round(bar_len * frac))
        bar = "#" * filled + "-" * (bar_len - filled)
        pct = 100.0 * frac
        sys.stderr.write(
            f"\r        {self.desc}: [{bar}] {pct:5.1f}% | {format_duration(elapsed)} | ETA {format_duration(eta)}"
        )
        sys.stderr.flush()

    def close(self) -> None:
        if not self.enabled:
            return
        if self._tqdm is not None:
            self._tqdm.close()
        else:
            sys.stderr.write("\n")
            sys.stderr.flush()


def _ensure_default_handler() -> None:
    has_real_handler = any(not isinstance(h, logging.NullHandler) for h in _PACKAGE_LOGGER.handlers)
    if not has_real_handler and not logging.getLogger().hasHandlers():
        handler = logging.StreamHandler()
        handler.setFormatter(CustomFormatter())
        _PACKAGE_LOGGER.addHandler(handler)
        _PACKAGE_LOGGER.setLevel(logging.INFO)


class _DisplayLogger:
    """Lightweight per-Parameters wrapper around the standard `pyhamsys` package logger."""

    def __init__(self, display: bool) -> None:
        self._display = bool(display)

    @property
    def level(self) -> int:
        return logging.INFO if self._display else logging.WARNING

    def info(self, msg: str, *args, **kwargs) -> None:
        if self._display:
            _ensure_default_handler()
            _PACKAGE_LOGGER.info(msg, *args, **kwargs)

    def warning(self, msg: str, *args, **kwargs) -> None:
        _ensure_default_handler()
        _PACKAGE_LOGGER.warning(msg, *args, **kwargs)

    def error(self, msg: str, *args, **kwargs) -> None:
        _ensure_default_handler()
        _PACKAGE_LOGGER.error(msg, *args, **kwargs)

    def debug(self, msg: str, *args, **kwargs) -> None:
        if self._display:
            _ensure_default_handler()
            _PACKAGE_LOGGER.debug(msg, *args, **kwargs)


def clean_keywords(kwargs: dict) -> dict:
    remove_params = ["fun", "t_span", "y0", "t_eval", "atol", "rtol", "max_step", "method"]
    valid_params = inspect.signature(solve_ivp).parameters.keys()
    common_keys = kwargs.keys() & valid_params
    filtered_kwargs = {k: kwargs[k] for k in common_keys}
    for param in remove_params:
        filtered_kwargs.pop(param, None)
    return filtered_kwargs


def _match_eval_indices(times: NDArray[np.float64], t_eval: NDArray[np.float64]) -> NDArray[np.intp]:
    if times[-1] >= times[0]:
        idx = np.searchsorted(times, t_eval)
    else:
        idx = np.searchsorted(-times, -t_eval)
    idx = np.clip(idx, 1, len(times) - 1)
    left = idx - 1
    right = idx
    return np.where(np.abs(t_eval - times[left]) <= np.abs(t_eval - times[right]), left, right)


def _build_explicit_integrator(
    solver: str | SymplecticIntegrator | ImplicitSymplecticIntegrator, step: float
) -> SymplecticIntegrator:
    if isinstance(solver, ImplicitSymplecticIntegrator):
        raise TypeError("ImplicitSymplecticIntegrator cannot be used as an explicit splitting integrator.")
    if isinstance(solver, SymplecticIntegrator):
        return solver.with_step(step)
    return SymplecticIntegrator(solver, step)


def _build_implicit_integrator(
    solver: str | SymplecticIntegrator | ImplicitSymplecticIntegrator,
    step: float,
    tol: float,
    max_iter: int,
) -> ImplicitSymplecticIntegrator:
    if isinstance(solver, SymplecticIntegrator):
        raise TypeError("SymplecticIntegrator cannot be used as an implicit Gauss-Legendre integrator.")
    if isinstance(solver, ImplicitSymplecticIntegrator):
        return solver.with_step(step)
    return ImplicitSymplecticIntegrator(solver, step, tol=tol, max_iter=max_iter)


def _normalize_events(events: Callable | Sequence[Callable] | None) -> list[Callable] | None:
    if events is None:
        return None
    if callable(events):
        return [events]
    return list(events)


def _event_crossed(g_prev: float, g_curr: float, direction: float) -> bool:
    if g_prev == 0.0:
        return False
    if g_curr == 0.0:
        if direction > 0:
            return g_prev < 0.0
        if direction < 0:
            return g_prev > 0.0
        return True
    if g_prev * g_curr < 0.0:
        if direction > 0:
            return g_prev < 0.0 < g_curr
        if direction < 0:
            return g_prev > 0.0 > g_curr
        return True
    return False


class _EventTracker:
    """
    Tracks scalar and vectorized (1-D) events with Brent root refinement and
    strict chronological ordering when multiple terminal events fire in one step.
    """

    def __init__(
        self, event_list: list[Callable], t0: float, y0_phys: NDArray, state_shape: tuple[int, ...], dtype
    ) -> None:
        self.event_list = event_list
        self.state_shape = state_shape
        self.dtype = dtype
        self.is_vector: list[bool] = []
        self.vec_len: list[int] = []
        self.t_events: list[Any] = []
        self.y_events: list[Any] = []
        self.terminal_counts: list[int | None] = []
        self.g_prev: list[NDArray[np.float64]] = []

        y0_host = to_numpy(y0_phys)
        for ev in event_list:
            val0 = np.asarray(ev(t0, y0_host), dtype=np.float64)
            if val0.ndim == 0:
                self.is_vector.append(False)
                self.vec_len.append(1)
                self.t_events.append([])
                self.y_events.append([])
                self.g_prev.append(val0.reshape(1).copy())
            elif val0.ndim == 1:
                k_len = int(val0.shape[0])
                self.is_vector.append(True)
                self.vec_len.append(k_len)
                self.t_events.append([[] for _ in range(k_len)])
                self.y_events.append([[] for _ in range(k_len)])
                self.g_prev.append(val0.copy())
            else:
                raise ValueError("Event function must return a scalar or 1-D array.")

            term = getattr(ev, 'terminal', False)
            if isinstance(term, bool):
                self.terminal_counts.append(1 if term else None)
            elif term:
                self.terminal_counts.append(int(term))
            else:
                self.terminal_counts.append(None)

    def check_step(
        self,
        t_prev: float,
        t_next: float,
        step_: float,
        y_prev_full: Any,
        y_next_phys: Any,
        substep_fn: Callable[[float, float, Any], Any],
        extract_phys: Callable[[Any], Any],
    ) -> bool:
        y_next_host = to_numpy(y_next_phys)
        g_curr: list[NDArray[np.float64]] = []
        for idx, ev in enumerate(self.event_list):
            val = np.asarray(ev(t_next, y_next_host), dtype=np.float64)
            g_curr.append(val.reshape(1).copy() if not self.is_vector[idx] else val.copy())

        # Collect all candidate crossings across all events and components
        candidates: list[tuple[float, int, int, float, NDArray]] = []
        for idx, ev in enumerate(self.event_list):
            direction = getattr(ev, 'direction', 0)
            gp_arr = self.g_prev[idx]
            gc_arr = g_curr[idx]
            for comp in range(self.vec_len[idx]):
                gp = float(gp_arr[comp])
                gc = float(gc_arr[comp])
                if not _event_crossed(gp, gc, direction):
                    continue
                if gc == 0.0:
                    s_root = 1.0
                else:
                    is_vec = self.is_vector[idx]

                    def _obj(s: float, _ev=ev, _comp=comp, _is_vec=is_vec) -> float:
                        y_s = substep_fn(s * step_, t_prev, y_prev_full)
                        y_phys_s = to_numpy(extract_phys(y_s))
                        res = _ev(t_prev + s * step_, y_phys_s)
                        return float(np.asarray(res)[_comp]) if _is_vec else float(res)

                    try:
                        s_root = float(brentq(_obj, 0.0, 1.0, xtol=1e-12, rtol=1e-12))
                    except ValueError:
                        denom = gc - gp
                        s_root = -gp / denom if denom != 0.0 else 0.5
                t_ev = t_prev + s_root * step_
                y_ev = to_numpy(extract_phys(substep_fn(s_root * step_, t_prev, y_prev_full))).copy()
                candidates.append((s_root, idx, comp, t_ev, y_ev))

        # Process crossings in strict chronological order so the earliest terminal event wins
        candidates.sort(key=lambda item: item[0])
        triggered_terminal = False
        terminal_s: float | None = None
        for s_root, idx, comp, t_ev, y_ev in candidates:
            if terminal_s is not None and s_root > terminal_s + 1e-13:
                break
            if self.is_vector[idx]:
                self.t_events[idx][comp].append(t_ev)
                self.y_events[idx][comp].append(y_ev)
            else:
                self.t_events[idx].append(t_ev)
                self.y_events[idx].append(y_ev)
            rem = self.terminal_counts[idx]
            if rem is not None:
                rem -= 1
                self.terminal_counts[idx] = rem
                if rem <= 0:
                    triggered_terminal = True
                    if terminal_s is None:
                        terminal_s = s_root

        self.g_prev = g_curr
        return triggered_terminal

    def finalize(self) -> tuple[list[Any], list[Any]]:
        t_out: list[Any] = []
        y_out: list[Any] = []
        empty_y = np.empty((0,) + self.state_shape, dtype=self.dtype)
        for idx in range(len(self.event_list)):
            if self.is_vector[idx]:
                t_out.append([np.asarray(te, dtype=np.float64) for te in self.t_events[idx]])
                y_out.append([np.asarray(ye) if ye else empty_y.copy() for ye in self.y_events[idx]])
            else:
                t_out.append(np.asarray(self.t_events[idx], dtype=np.float64))
                y_out.append(np.asarray(self.y_events[idx]) if self.y_events[idx] else empty_y.copy())
        return t_out, y_out


class OdeSolution(OptimizeResult):
    def summary(self) -> str:
        """Return a compact human-readable summary of the integration result."""
        lines = ["OdeSolution("]
        solver = getattr(self, 'solver', None)
        if solver is not None:
            lines.append(f"  solver     = {solver}")
        t = getattr(self, 't', None)
        if t is not None and len(t) > 0:
            lines.append(f"  t_span     = [{float(t[0]):.6g}, {float(t[-1]):.6g}] ({len(t)} points)")
        y = getattr(self, 'y', None)
        if y is not None:
            lines.append(f"  y.shape    = {y.shape} ({y.dtype})")
        step = getattr(self, 'step', None)
        if step is not None:
            lines.append(f"  step       = {step:.6g}")
        proj = getattr(self, 'projection', None)
        if proj is not None:
            dist = getattr(self, 'proj_dist', None)
            dist_s = f" (max dist = {dist:.2e})" if dist is not None else ""
            lines.append(f"  projection = {proj}{dist_s}")
        err = getattr(self, 'err', None)
        if err is not None:
            lines.append(f"  energy_err = {err:.2e}")
        inv_err = getattr(self, 'invariants_err', None)
        if inv_err:
            inv_s = ", ".join(f"{k}={v:.2e}" for k, v in inv_err.items())
            lines.append(f"  invariants = {inv_s}")
        t_ev = getattr(self, 't_events', None)
        if t_ev is not None:
            counts = [sum(len(c) for c in ev) if isinstance(ev, list) else len(ev) for ev in t_ev]
            lines.append(f"  events     = {counts}")
        wall = getattr(self, 'wall_time', None)
        cpu = getattr(self, 'cpu_time', None)
        if wall is not None and cpu is not None:
            lines.append(f"  timing     = {format_duration(wall)} wall / {format_duration(cpu)} cpu")
        elif cpu is not None:
            lines.append(f"  cpu_time   = {format_duration(cpu)}")
        lines.append(")")
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.summary()


@dataclass
class Parameters:
    """
    Parameters for the integration of Hamiltonian systems.

    Args:
        step : float
            Integration step magnitude (positive). Default is infinity
            (automatic step selection for IVP solvers).
        solver : str or SymplecticIntegrator or ImplicitSymplecticIntegrator, optional
            Solver method. Must be in METHODS, IMPLICIT_METHODS, IVP_METHODS,
            Yo# (# a positive even integer), or a custom integrator instance.
            Default is 'BM4'.
        extension : bool, optional
            Whether to use the extended symplectic extension. Default is False.
        tol : float, optional
            For IVP solvers: absolute and relative tolerance.
            For symplectic solvers: tolerance for implicit projection or implicit
            Gauss-Legendre stage iteration. Default is 1e-8.
        display : bool, optional
            Whether to display runtime information. Default is True.
        check_energy : bool, optional
            If True, tracks energy conservation (adding an auxiliary variable k for
            time-dependent systems). Default is False.
        projection : str, optional
            Relevant when extension=True: `'midpoint'`, `'symmetric'`, or `None`.
            If both `projection` and `omega` are None, defaults to `'midpoint'`.
        max_iter : int, optional
            Maximum iterations for implicit symmetric projection or implicit RK stages.
            Default is 100.
        omega : float, optional
            Restraint parameter for extended phase space symplectic solvers. Default is None.
        diss : float, optional
            Dissipation parameter for extended phase space symplectic solvers. Default is None.
        progress : bool, optional
            If True, display an inline progress bar during integration. Default is False.
        backend : {'numpy', 'numba', 'jax', 'cupy'}, optional
            Execution backend for explicit and extended symplectic solvers.
            - `'numpy'` (default): pure NumPy / SciPy (or auto-detects CuPy/JAX from `y0`).
            - `'numba'`: compiles the time loop with `@numba.njit` (requires `numba`).
            - `'jax'`: compiles the time loop with `jax.jit` + `jax.lax.scan` (requires `jax`).
            - `'cupy'`: transfers state vectors to GPU via `cupy` (requires `cupy`).
    """
    step: float = np.inf
    solver: str | SymplecticIntegrator | ImplicitSymplecticIntegrator = 'BM4'
    extension: bool = False
    tol: float = 1e-8
    display: bool = True
    check_energy: bool = False
    max_iter: int = 100
    projection: str | None = None
    omega: float | None = None
    diss: float | None = None
    progress: bool = False
    backend: str = 'numpy'
    if TYPE_CHECKING:
        logger: _DisplayLogger = field(init=False)

    def __post_init__(self):
        if self.backend not in BACKENDS:
            raise ValueError(f"Unsupported backend '{self.backend}'. Expected one of {BACKENDS}.")
        self.logger = _DisplayLogger(self.display)


def adjust_step(t_span: tuple, step: float, t_eval: ArrayLike | None = None) -> tuple[int, float]:
    """
    Adjust the step size so that `tf - t0` is an exact integer multiple of `step_`.

    Supports both forward (`t0 < tf`, returning `step_ > 0`) and backward
    (`t0 > tf`, returning `step_ < 0`) integration.
    """
    if not (np.isfinite(step) and step > 0):
        raise ValueError("Step must be a finite, positive number.")
    t0, tf = map(float, t_span)
    if t0 == tf:
        raise ValueError("t_span must have distinct start and end times (t0 != tf).")
    duration = abs(tf - t0)
    min_steps = max(1, int(np.ceil(duration / step - 1e-12)))
    if t_eval is not None:
        t_eval_arr = np.asarray(t_eval, dtype=np.float64)
        if t_eval_arr.ndim != 1 or len(t_eval_arr) < 2:
            raise ValueError("`t_eval` must be 1-dimensional with at least two points.")
        t_min, t_max = (t0, tf) if tf > t0 else (tf, t0)
        if np.any(t_eval_arr < t_min) or np.any(t_eval_arr > t_max):
            raise ValueError("`t_eval` values must be within `t_span`.")
        diffs = np.diff(t_eval_arr)
        if tf > t0 and np.any(diffs <= 0):
            raise ValueError("`t_eval` values must be strictly increasing for forward integration.")
        if tf < t0 and np.any(diffs >= 0):
            raise ValueError("`t_eval` values must be strictly decreasing for backward integration.")
        n_eval = len(t_eval_arr) - 1
    else:
        n_eval = min_steps
    nstep = ((min_steps + n_eval - 1) // n_eval) * n_eval
    return nstep, (tf - t0) / nstep


def solve_ivp_symp(
    chi: Callable,
    chi_star: Callable,
    t_span: tuple,
    y0: ArrayLike,
    t_eval: ArrayLike | None = None,
    params: Parameters | None = None,
    command: Callable | None = None,
    events: Callable | Sequence[Callable] | None = None,
    exact_t_eval: bool = False,
    store_trajectory: bool = True,
    _step_observer: Callable[[float, Any], None] | None = None,
) -> OdeSolution:
    """
    Solve an initial value problem for a Hamiltonian system using an explicit
    symplectic splitting scheme.

    Supports forward (`t0 < tf`) and backward (`t0 > tf`) integration, custom
    `SymplecticIntegrator` instances (including processed/corrector kernels),
    scalar and vectorized `events`, `exact_t_eval=True`, `store_trajectory=False`
    streaming mode, and Array API backends (NumPy, CuPy, JAX).
    """
    t0, tf = map(float, t_span)
    t_eval_arr = np.asarray(t_eval, dtype=np.float64) if t_eval is not None else None

    if params is None or params.step == np.inf:
        raise ValueError("Integration parameters (step) must be provided in 'params' argument.")

    nstep, step_ = adjust_step(t_span, params.step, t_eval_arr)
    integrator = _build_explicit_integrator(params.solver, step_)

    backend = params.backend
    jnp_mod: Any = None
    if backend == 'cupy':
        cp = _import_cupy()
        y0 = cp.asarray(y0)
    elif backend == 'numba':
        _import_numba()
    elif backend == 'jax':
        jax_mod, jnp_mod, _ = _import_jax()
        cfg = getattr(jax_mod, 'config', None)
        if cfg is not None and getattr(cfg, 'jax_enable_x64', True) is False:
            params.logger.warning(
                "JAX float64 mode is disabled (`jax_enable_x64=False`). "
                "Enable `jax.config.update('jax_enable_x64', True)` for full symplectic precision."
            )

    xp = get_array_module(y0)
    immutable = is_immutable_array(y0)
    y0_arr = xp.asarray(y0)
    dtype = xp.result_type(y0_arr, xp.float64)
    y_ = y0_arr.astype(dtype)
    if not immutable:
        y_ = y_.copy()

    sep_spec = getattr(chi, '_separable_spec', None)
    use_merged_sep = sep_spec is not None and getattr(chi_star, '_separable_partner', None) is chi

    proc = integrator.processor
    proc_inv = integrator.processor_inv
    has_proc = proc is not None and proc_inv is not None

    times = np.linspace(t0, tf, nstep + 1, dtype=np.float64)
    t_eval_pts: NDArray[np.float64] = times.copy() if t_eval_arr is None else t_eval_arr
    eval_indices: NDArray[np.intp] = (
        _match_eval_indices(times, t_eval_pts) if store_trajectory else np.empty(0, dtype=np.intp)
    )

    # Optional compiled backends: Numba @njit or JAX jit+lax.scan
    if backend in ('numba', 'jax'):
        can_compile = (
            events is None and command is None and not exact_t_eval and not has_proc and _step_observer is None
        )
        if can_compile:
            y0_host_arr = to_numpy(y_)
            if backend == 'numba':
                t_nb, y_nb = run_numba_symp(
                    integrator, chi, chi_star, t0, y0_host_arr, nstep, eval_indices, store_trajectory
                )
                return OdeSolution(t=t_nb, y=y_nb, step=step_)
            assert jnp_mod is not None
            jax_solver = make_jax_symp_solver(
                integrator, chi, chi_star, eval_indices, nstep, store_trajectory=store_trajectory
            )
            t_j, y_j = jax_solver(t0, jnp_mod.asarray(y0_host_arr))
            return OdeSolution(t=np.asarray(to_numpy(t_j), dtype=np.float64), y=to_numpy(y_j), step=step_)
        params.logger.warning(
            f"backend='{backend}' cannot compile loops with events, command, exact_t_eval, "
            f"or processors; falling back to Python step loop."
        )
        if backend == 'jax':
            assert jnp_mod is not None
            y_ = jnp_mod.asarray(to_numpy(y_))
            xp = jnp_mod
            immutable = True

    def _step_kernel(integ: SymplecticIntegrator, t_s: float, y_s):
        if use_merged_sep and sep_spec is not None:
            dT_dp, dV_dq, dV_dt, sep_order = sep_spec
            return integ._integrate_separable_onestep(t_s, y_s, dT_dp, dV_dq, dV_dt, sep_order, xp, immutable)[1]
        return integ._integrate_onestep(t_s, y_s, chi, chi_star)[1]

    if proc is not None and proc_inv is not None:
        y_kernel = proc(step_, t0, y_)
    else:
        y_kernel = y_

    def _to_physical(t_val: float, y_k):
        return proc_inv(step_, t_val, y_k) if proc_inv is not None else y_k

    t_out: NDArray[np.float64]
    if store_trajectory:
        t_out = np.empty(len(t_eval_pts), dtype=np.float64)
        y_out = np.empty(y_.shape + t_out.shape, dtype=to_numpy(y_).dtype)
        y_out[:] = np.nan
        n_eval_pts = len(t_eval_pts)
    else:
        t_out = np.array([t0, t0], dtype=np.float64)
        y0_host = to_numpy(y_).copy()
        y_last_host = y0_host.copy()
        n_eval_pts = 0

    event_list = _normalize_events(events)
    tracker: _EventTracker | None = None
    if event_list is not None:
        y0_phys = to_numpy(y_)
        tracker = _EventTracker(event_list, t0, y0_phys, y_.shape, y0_phys.dtype)

        def _substep_symp(dt_sub: float, t_start: float, y_k_start):
            y_copy = y_k_start if immutable else y_k_start.copy()
            if has_proc and proc_inv is not None:
                y_phys_start = proc_inv(step_, t_start, y_copy)
                return _step_kernel(integrator.with_step(dt_sub), t_start, y_phys_start)
            return _step_kernel(integrator.with_step(dt_sub), t_start, y_copy)

    count = 0
    terminated = False
    t_final = t0
    pbar = _ProgressBar(nstep, enabled=params.progress, desc=str(integrator.name))
    try:
        for step_idx, t in enumerate(times):
            t_val = float(t)
            t_final = t_val
            y_phys = _to_physical(t_val, y_kernel) if (
                command is not None or _step_observer is not None or not store_trajectory
                or (store_trajectory and count < n_eval_pts and eval_indices[count] == step_idx)
            ) else None

            if store_trajectory:
                while count < n_eval_pts and eval_indices[count] == step_idx:
                    assert y_phys is not None
                    t_target = float(t_eval_pts[count])
                    dt_delta = t_target - t_val
                    if exact_t_eval and abs(dt_delta) > 1e-14:
                        y_exact = _step_kernel(
                            integrator.with_step(dt_delta),
                            t_val,
                            y_phys if immutable else y_phys.copy(),
                        )
                        t_out[count] = t_target
                        y_out[..., count] = to_numpy(y_exact)
                    else:
                        t_out[count] = t_val
                        y_out[..., count] = to_numpy(y_phys)
                    count += 1
            else:
                y_last_host = to_numpy(y_phys).copy()

            if _step_observer is not None:
                _step_observer(t_val, y_phys)
            if command is not None:
                command(t_val, y_phys)

            if step_idx < nstep:
                y_k_prev = y_kernel if (tracker is None or immutable) else y_kernel.copy()
                y_kernel = _step_kernel(integrator, t_val, y_kernel)
                pbar.update(step_idx + 1)
                if tracker is not None:
                    t_next = float(times[step_idx + 1])
                    y_next_phys = _to_physical(t_next, y_kernel)
                    if tracker.check_step(
                        t_val, t_next, step_, y_k_prev, y_next_phys,
                        _substep_symp, lambda arr: arr,
                    ):
                        terminated = True
                        t_final = t_next
                        if not store_trajectory:
                            y_last_host = to_numpy(y_next_phys).copy()
                        break
    finally:
        pbar.close()

    if store_trajectory:
        if terminated:
            t_out = t_out[:count]
            y_out = y_out[..., :count]
    else:
        t_out = np.array([t0, t_final], dtype=np.float64)
        y_out = np.stack((y0_host, y_last_host), axis=-1)

    sol = OdeSolution(t=t_out, y=y_out, step=step_)
    if tracker is not None:
        sol.t_events, sol.y_events = tracker.finalize()
    return sol


def solve_ivp_sympext(
    hs,
    t_span: tuple,
    y0: ArrayLike,
    params: Parameters,
    t_eval: ArrayLike | None = None,
    command: Callable | None = None,
    events: Callable | Sequence[Callable] | None = None,
    exact_t_eval: bool = False,
    store_trajectory: bool = True,
    _step_observer: Callable[[float, Any, float | None], None] | None = None,
) -> OdeSolution:
    """
    Solve an initial value problem for a Hamiltonian system using an explicit
    symplectic approximation obtained by an extension in phase space.

    Supports forward/backward integration, precomputed stage coupling/dissipation
    factors, custom `SymplecticIntegrator` instances, scalar/vectorized `events`,
    `exact_t_eval=True`, `store_trajectory=False` streaming mode, and Array API backends.
    """
    if params is None or params.step == np.inf:
        raise ValueError("Integration parameters (step) must be provided in 'params' argument.")
    if params.projection not in (None, 'midpoint', 'symmetric'):
        raise ValueError(
            f"Projection '{params.projection}' not recognized. "
            f"Valid options are None, 'midpoint', or 'symmetric'."
        )

    check_energy_ = bool(params.check_energy and hs._time_dependent)
    end_idx = -1 if check_energy_ else None
    default_proj = None if params.omega is not None else 'midpoint'
    projection = params.projection if params.projection is not None else default_proj
    omega, diss = params.omega, params.diss

    if not hasattr(hs, 'y_dot'):
        raise ValueError("The attribute 'y_dot' must be provided.")
    if check_energy_ and not (hasattr(hs, 'k_dot') or hasattr(hs, 'yk_dot')):
        raise ValueError(
            "In order to check energy for a time-dependent system, 'k_dot' or 'yk_dot' must be provided."
        )
    if params.check_energy and not hasattr(hs, 'hamiltonian'):
        raise ValueError("In order to check energy, the attribute 'hamiltonian' must be provided.")

    backend = params.backend
    jnp_mod: Any = None
    if backend == 'cupy':
        cp = _import_cupy()
        y0 = cp.asarray(y0)
    elif backend == 'numba':
        _import_numba()
    elif backend == 'jax':
        jax_mod, jnp_mod, _ = _import_jax()
        cfg = getattr(jax_mod, 'config', None)
        if cfg is not None and getattr(cfg, 'jax_enable_x64', True) is False:
            params.logger.warning(
                "JAX float64 mode is disabled (`jax_enable_x64=False`). "
                "Enable `jax.config.update('jax_enable_x64', True)` for full symplectic precision."
            )

    xp = get_array_module(y0)
    immutable = is_immutable_array(y0)
    y0_arr = xp.asarray(y0)
    m = int(y0_arr.size)
    half_m = m // 2
    two_m = 2 * m
    dtype = xp.complex128 if hs._complex else xp.float64
    y_ = xp.tile(y0_arr.ravel(), 2).astype(dtype)
    if check_energy_:
        y_ = xp.concatenate((y_, xp.zeros((1,), dtype=dtype)))

    t0, tf = map(float, t_span)
    t_eval_arr = np.asarray(t_eval, dtype=np.float64) if t_eval is not None else None

    nstep, step_ = adjust_step(t_span, params.step, t_eval_arr)
    integrator = _build_explicit_integrator(params.solver, step_)

    custom_coupling = hasattr(hs, 'coupling') and callable(hs.coupling)

    # Optional compiled backends: Numba @njit or JAX jit+lax.scan
    if backend in ('numba', 'jax'):
        can_compile_ext = (
            events is None
            and command is None
            and not exact_t_eval
            and _step_observer is None
            and (backend == 'jax' or not custom_coupling)
        )
        if can_compile_ext:
            times_c = np.linspace(t0, tf, nstep + 1, dtype=np.float64)
            t_eval_c: NDArray[np.float64] = times_c.copy() if t_eval_arr is None else t_eval_arr
            eval_idx_c: NDArray[np.intp] = (
                _match_eval_indices(times_c, t_eval_c) if store_trajectory else np.empty(0, dtype=np.intp)
            )
            y_ext0_host = to_numpy(y_)
            if backend == 'numba':
                t_c, y_ext_c, dist_c = run_numba_sympext(
                    integrator=integrator,
                    hs=hs,
                    t0=t0,
                    y_ext0=y_ext0_host,
                    m=m,
                    nstep=nstep,
                    eval_indices=eval_idx_c,
                    check_energy=check_energy_,
                    omega=omega,
                    diss=diss,
                    projection=projection,
                    tol=params.tol,
                    max_iter=params.max_iter,
                    store_trajectory=store_trajectory,
                )
            else:
                assert jnp_mod is not None
                jax_ext_solver = make_jax_sympext_solver(
                    integrator=integrator,
                    hs=hs,
                    m=m,
                    eval_indices=eval_idx_c,
                    nstep=nstep,
                    check_energy=check_energy_,
                    omega=omega,
                    diss=diss,
                    projection=projection,
                    tol=params.tol,
                    max_iter=params.max_iter,
                    store_trajectory=store_trajectory,
                )
                t_j, y_j, d_j = jax_ext_solver(t0, jnp_mod.asarray(y_ext0_host))
                t_c = np.asarray(to_numpy(t_j), dtype=np.float64)
                y_ext_c = to_numpy(y_j)
                dist_c = float(to_numpy(d_j))
            y_phys_c = 0.5 * (y_ext_c[:m, :] + y_ext_c[m:two_m, :])
            sol_c = OdeSolution(t=t_c, y=y_phys_c, step=step_)
            sol_c.proj_dist = dist_c
            sol_c.projection = 'none' if projection is None else projection
            if check_energy_:
                sol_c.k = 0.5 * y_ext_c[-1, :]
            if store_trajectory and params.check_energy:
                sol_c.err = hs._compute_energy(sol_c)
            return sol_c
        params.logger.warning(
            f"backend='{backend}' cannot compile extended loops with events, command, exact_t_eval, "
            f"or custom Numba coupling; falling back to Python step loop."
        )
        if backend == 'jax':
            assert jnp_mod is not None
            y_ = jnp_mod.asarray(to_numpy(y_))
            xp = jnp_mod
            immutable = True

    # Precompute coupling and dissipation coefficients once per unique stage step h
    stage_cache: dict[float, tuple[float, float, complex, float, float]] = {}

    def _get_stage_factors(h: float):
        factors = stage_cache.get(h)
        if factors is None:
            if omega is not None and not custom_coupling:
                if hs.btype == 'pq':
                    ang = 2.0 * omega * h
                    c_val, s_val, e_val = float(np.cos(ang)), float(np.sin(ang)), 1.0 + 0.0j
                elif hs.btype == 'psi':
                    c_val, s_val, e_val = 1.0, 0.0, complex(np.exp(2j * omega * h))
                else:
                    c_val, s_val, e_val = 1.0, 0.0, 1.0 + 0.0j
            else:
                c_val, s_val, e_val = 1.0, 0.0, 1.0 + 0.0j
            if diss is not None:
                u = float(np.exp(-h * diss))
                up, um = 0.5 * (1.0 + u), 0.5 * (1.0 - u)
            else:
                up, um = 1.0, 0.0
            factors = (c_val, s_val, e_val, up, um)
            stage_cache[h] = factors
        return factors

    for h_stage, _ in integrator._sequence:
        _get_stage_factors(h_stage)

    def _apply_coupling(h: float, buf):
        if omega is None:
            return buf
        if custom_coupling:
            coupled = hs.coupling(h, buf[:two_m], omega).ravel()
            if immutable:
                return xp.concatenate((coupled, buf[two_m:])) if buf.size > two_m else coupled
            buf[:two_m] = coupled
            return buf
        c_val, s_val, e_val, _, _ = _get_stage_factors(h)
        if hs.btype == 'pq':
            q1 = buf[:half_m]
            p1 = buf[half_m:m]
            q2 = buf[m:m + half_m]
            p2 = buf[m + half_m:two_m]
            sq = 0.5 * (q1 + q2)
            sp = 0.5 * (p1 + p2)
            dq = 0.5 * (q1 - q2)
            dp = 0.5 * (p1 - p2)
            dq_new = c_val * dq - s_val * dp
            dp_new = s_val * dq + c_val * dp
            if immutable:
                parts_pq = [sq + dq_new, sp + dp_new, sq - dq_new, sp - dp_new]
                if buf.size > two_m:
                    parts_pq.append(buf[two_m:])
                return xp.concatenate(parts_pq)
            buf[:half_m] = sq + dq_new
            buf[half_m:m] = sp + dp_new
            buf[m:m + half_m] = sq - dq_new
            buf[m + half_m:two_m] = sp - dp_new
            return buf
        if hs.btype == 'psi':
            z1 = buf[:m]
            z2 = buf[m:two_m]
            sz = 0.5 * (z1 + z2)
            dz = e_val * (0.5 * (z1 - z2))
            if immutable:
                parts_psi = [sz + dz, sz - dz]
                if buf.size > two_m:
                    parts_psi.append(buf[two_m:])
                return xp.concatenate(parts_psi)
            buf[:m] = sz + dz
            buf[m:two_m] = sz - dz
            return buf
        return buf

    def _midpoint(y):
        y1 = y[:m]
        y2 = y[m:two_m]
        dist = float(to_numpy(xp.linalg.norm(y1 - y2)))
        avg = 0.5 * (y1 + y2)
        if immutable:
            parts_mid = [avg, avg]
            if y.size > two_m:
                parts_mid.append(y[two_m:])
            return xp.concatenate(parts_mid), dist
        y[:m] = avg
        y[m:two_m] = avg
        return y, dist

    def _distance(y) -> float:
        return float(to_numpy(xp.linalg.norm(y[:m] - y[m:two_m])))

    # Reusable scratch slice for dissipation (avoids per-stage allocation on mutable arrays)
    _z1_scratch = None if immutable else xp.empty(m, dtype=dtype)

    def _apply_dissipate_fast(h: float, buf):
        if diss is None:
            return buf
        _, _, _, up, um = _get_stage_factors(h)
        if immutable:
            z1 = buf[:m]
            z2 = buf[m:two_m]
            parts_diss = [up * z1 + um * z2, um * z1 + up * z2]
            if buf.size > two_m:
                parts_diss.append(buf[two_m:])
            return xp.concatenate(parts_diss)
        assert _z1_scratch is not None
        _z1_scratch[:] = buf[:m]
        z2 = buf[m:two_m]
        buf[:m] = up * _z1_scratch + um * z2
        buf[m:two_m] = um * _z1_scratch + up * z2
        return buf

    has_yk_dot = hasattr(hs, 'yk_dot') and callable(hs.yk_dot)
    y_dot_fn = hs.y_dot
    k_dot_fn = getattr(hs, 'k_dot', None)
    yk_dot_fn = getattr(hs, 'yk_dot', None) if has_yk_dot else None

    def _eval_rhs(t_val: float, state, check: bool):
        if check:
            if yk_dot_fn is not None:
                dy, dk = yk_dot_fn(t_val, state)
                return xp.asarray(dy), xp.reshape(xp.asarray(dk), ())
            assert k_dot_fn is not None
            return xp.asarray(y_dot_fn(t_val, state)), xp.reshape(xp.asarray(k_dot_fn(t_val, state)), ())
        return xp.asarray(y_dot_fn(t_val, state)), None

    def _chi_ext(h: float, t: float, y, check: bool = False):
        if immutable:
            y1 = y[:m]
            dy1, dk1 = _eval_rhs(t, y1, check)
            y2 = y[m:two_m] + h * dy1
            dy2, dk2 = _eval_rhs(t, y2, check)
            y1 = y1 + h * dy2
            if check and dk1 is not None and dk2 is not None:
                k_part = y[two_m:] + h * xp.reshape(dk1, (1,)) + h * xp.reshape(dk2, (1,))
                out = xp.concatenate((y1, y2, k_part))
            else:
                out = xp.concatenate((y1, y2))
            out = _apply_coupling(h, out)
            return _apply_dissipate_fast(h, out)

        dy1, dk1 = _eval_rhs(t, y[:m], check)
        y[m:two_m] += h * dy1
        if check and dk1 is not None:
            y[-1] += h * dk1
        dy2, dk2 = _eval_rhs(t, y[m:two_m], check)
        y[:m] += h * dy2
        if check and dk2 is not None:
            y[-1] += h * dk2
        y = _apply_coupling(h, y)
        return _apply_dissipate_fast(h, y)

    def _chi_ext_star(h: float, t: float, y, check: bool = False):
        if immutable:
            out = _apply_dissipate_fast(h, y)
            out = _apply_coupling(h, out)
            y1 = out[:m]
            y2 = out[m:two_m]
            dy2, dk2 = _eval_rhs(t, y2, check)
            y1 = y1 + h * dy2
            dy1, dk1 = _eval_rhs(t, y1, check)
            y2 = y2 + h * dy1
            if check and dk1 is not None and dk2 is not None:
                k_part = out[two_m:] + h * xp.reshape(dk2, (1,)) + h * xp.reshape(dk1, (1,))
                return xp.concatenate((y1, y2, k_part))
            return xp.concatenate((y1, y2))

        y = _apply_dissipate_fast(h, y)
        y = _apply_coupling(h, y)
        dy2, dk2 = _eval_rhs(t, y[m:two_m], check)
        y[:m] += h * dy2
        if check and dk2 is not None:
            y[-1] += h * dk2
        dy1, dk1 = _eval_rhs(t, y[:m], check)
        y[m:two_m] += h * dy1
        if check and dk1 is not None:
            y[-1] += h * dk1
        return y

    can_merge_ext = (omega is None) and (diss is None) and (not immutable)

    def _step_ext_merged(integ: SymplecticIntegrator, t_s: float, y_s, check: bool):
        """
        Merged extended-phase-space step when omega is None and diss is None:
        - Autonomous: merges BOTH adjacent y1 and y2 updates (~2x fewer y_dot calls).
        - Non-autonomous: merges adjacent same-time y1 updates (25% fewer RHS calls).
        """
        if not hs._time_dependent:
            # Autonomous: A = update y2 from y1, B = update y1 from y2
            dy, _ = _eval_rhs(t_s, y_s[:m], False)
            y_s[m:two_m] += integ._merged_first * dy
            t_s += integ._merged_first
            for hb, ha in integ._merged_pairs:
                dy2, _ = _eval_rhs(t_s, y_s[m:two_m], False)
                y_s[:m] += hb * dy2
                dy1, _ = _eval_rhs(t_s, y_s[:m], False)
                y_s[m:two_m] += ha * dy1
                t_s += ha
            return y_s

        # Non-autonomous: adjacent chi(h0, t+h0) and chi_star(h1, t+h0) share exact time t+h0
        seq = integ._sequence
        for j in range(0, len(seq), 2):
            h0 = seq[j][0]
            h1 = seq[j + 1][0]
            t_mid = t_s + h0
            dy1, dk1 = _eval_rhs(t_mid, y_s[:m], check)
            y_s[m:two_m] += h0 * dy1
            if check and dk1 is not None:
                y_s[-1] += h0 * dk1
            h_sum = h0 + h1
            dy2, dk2 = _eval_rhs(t_mid, y_s[m:two_m], check)
            y_s[:m] += h_sum * dy2
            if check and dk2 is not None:
                y_s[-1] += h_sum * dk2
            dy1b, dk1b = _eval_rhs(t_mid, y_s[:m], check)
            y_s[m:two_m] += h1 * dy1b
            if check and dk1b is not None:
                y_s[-1] += h1 * dk1b
            t_s = t_mid + h1
        return y_s

    _chi_ext_ = partial(_chi_ext, check=check_energy_)
    _chi_ext_star_ = partial(_chi_ext_star, check=check_energy_)

    def _step_ext(integ: SymplecticIntegrator, t_s: float, y_s, check: bool):
        if can_merge_ext:
            return _step_ext_merged(integ, t_s, y_s, check)
        if check:
            return integ._integrate_onestep(t_s, y_s, _chi_ext_, _chi_ext_star_)[1]
        return integ._integrate_onestep(t_s, y_s, _chi_ext, _chi_ext_star)[1]

    def _residual(mu, t: float, y):
        if immutable:
            y_pert = xp.concatenate((y[:m] + mu, y[m:two_m] - mu))
        else:
            y_pert = y.copy()
            y_pert[:m] += mu
            y_pert[m:two_m] -= mu
        y_next = _step_ext(integrator, t, y_pert, False)
        return y_next[:m] - y_next[m:two_m] + 2.0 * mu

    def _fast_mu(func: Callable, tol: float, alpha: float, mu_init):
        _mu = mu_init
        for _ in range(params.max_iter):
            res_val = func(_mu)
            res_norm = float(to_numpy(xp.linalg.norm(res_val)))
            if res_norm < tol:
                return _mu + alpha * res_val, True
            _mu = _mu + alpha * res_val
        return _mu, False

    def _refine_mu(t: float, y, mu_init):
        objective = partial(_residual, t=t, y=y)
        alpha = -0.25
        mu, converged = _fast_mu(objective, params.tol, alpha, mu_init)
        if converged:
            return mu, True
        mu_host = to_numpy(mu)
        if hs._complex:
            def real_objective(mu_r: NDArray[np.float64]) -> NDArray[np.float64]:
                mu_c = xp.asarray(np.ascontiguousarray(mu_r, dtype=np.float64).view(np.complex128))
                out_c = to_numpy(objective(mu_c))
                return np.ascontiguousarray(out_c, dtype=np.complex128).view(np.float64)

            broyden_opts = {
                'fatol': params.tol,
                'xatol': params.tol,
                'maxiter': params.max_iter,
                'jac_options': {'alpha': alpha},
            }
            res = root(
                real_objective,
                np.ascontiguousarray(mu_host, dtype=np.complex128).view(np.float64),
                method='broyden1',
                options=broyden_opts,
            )
            if res.success:
                return xp.asarray(np.ascontiguousarray(res.x, dtype=np.float64).view(np.complex128)), True
            return xp.zeros(m, dtype=dtype), False

        def host_objective(mu_h: NDArray[np.float64]) -> NDArray[np.float64]:
            return to_numpy(objective(xp.asarray(mu_h)))

        broyden_opts = {
            'fatol': params.tol,
            'xatol': params.tol,
            'maxiter': params.max_iter,
            'jac_options': {'alpha': alpha},
        }
        res = root(
            host_objective,
            mu_host,
            method='broyden1',
            options=broyden_opts,
        )
        if res.success:
            return xp.asarray(res.x), True
        return xp.zeros(m, dtype=dtype), False

    times = np.linspace(t0, tf, nstep + 1, dtype=np.float64)
    t_eval_pts: NDArray[np.float64] = times.copy() if t_eval_arr is None else t_eval_arr

    host_dtype = np.complex128 if hs._complex else np.float64
    t_out: NDArray[np.float64]
    if store_trajectory:
        t_out = np.empty(len(t_eval_pts), dtype=np.float64)
        y_out = np.empty((y_.size,) + t_out.shape, dtype=host_dtype)
        y_out[:] = np.nan
        eval_indices = _match_eval_indices(times, t_eval_pts)
        n_eval_pts = len(t_eval_pts)
    else:
        y0_ext_host = to_numpy(y_).copy()
        y_last_ext_host = y0_ext_host.copy()
        eval_indices = np.empty(0, dtype=np.intp)
        n_eval_pts = 0

    def _extract_phys(y_ext):
        return 0.5 * (y_ext[:m] + y_ext[m:two_m])

    event_list = _normalize_events(events)
    tracker: _EventTracker | None = None
    if event_list is not None:
        tracker = _EventTracker(event_list, t0, to_numpy(_extract_phys(y_)), (m,), host_dtype)

        def _substep_ext(dt_sub: float, t_start: float, y_start):
            y_copy = y_start if immutable else y_start.copy()
            return _step_ext(integrator.with_step(dt_sub), t_start, y_copy, check_energy_)

    _projection = 'none' if projection is None else projection
    proj_dist, count = 0.0, 0
    terminated = False
    t_final = t0
    mu_prev: Any = None
    mu_prev2: Any = None
    pbar = _ProgressBar(nstep, enabled=params.progress, desc=f"{integrator.name}-ext")
    try:
        for step_idx, t in enumerate(times):
            t_val = float(t)
            t_final = t_val
            if store_trajectory:
                while count < n_eval_pts and eval_indices[count] == step_idx:
                    t_target = float(t_eval_pts[count])
                    dt_delta = t_target - t_val
                    if exact_t_eval and abs(dt_delta) > 1e-14:
                        y_exact = _step_ext(
                            integrator.with_step(dt_delta),
                            t_val,
                            y_ if immutable else y_.copy(),
                            check_energy_,
                        )
                        t_out[count] = t_target
                        y_out[..., count] = to_numpy(y_exact)
                    else:
                        t_out[count] = t_val
                        y_out[..., count] = to_numpy(y_)
                    count += 1
            else:
                y_last_ext_host = to_numpy(y_).copy()

            if _step_observer is not None:
                k_obs = float(to_numpy(y_[-1])) / 2.0 if check_energy_ else None
                _step_observer(t_val, _extract_phys(y_), k_obs)
            if command is not None:
                command(t_val, y_[:m])

            if step_idx < nstep:
                y_prev = y_ if (tracker is None or immutable) else y_.copy()
                if _projection == 'symmetric':
                    if mu_prev is None:
                        mu_init = xp.zeros(m, dtype=dtype)
                    elif mu_prev2 is None:
                        mu_init = mu_prev if immutable else mu_prev.copy()
                    else:
                        mu_init = 2.0 * mu_prev - mu_prev2
                    mu_, _success = _refine_mu(t_val, y_[:end_idx], mu_init)
                    if _success:
                        mu_prev2 = mu_prev
                        mu_prev = mu_ if immutable else mu_.copy()
                        if immutable:
                            parts_pre = [y_[:m] + mu_, y_[m:two_m] - mu_]
                            if check_energy_:
                                parts_pre.append(y_[two_m:])
                            y_ = xp.concatenate(parts_pre)
                        else:
                            y_[:m] += mu_
                            y_[m:two_m] -= mu_
                    else:
                        _projection = 'midpoint'
                y_ = _step_ext(integrator, t_val, y_, check_energy_)
                if _projection == 'midpoint':
                    y_, _dist = _midpoint(y_)
                elif _projection == 'symmetric':
                    if immutable:
                        parts_post = [y_[:m] + mu_, y_[m:two_m] - mu_]
                        if check_energy_:
                            parts_post.append(y_[two_m:])
                        y_ = xp.concatenate(parts_post)
                    else:
                        y_[:m] += mu_
                        y_[m:two_m] -= mu_
                    _dist = float(to_numpy(xp.linalg.norm(mu_)))
                else:
                    _dist = _distance(y_)
                if _dist > proj_dist:
                    proj_dist = _dist
                pbar.update(step_idx + 1)
                if tracker is not None:
                    t_next = float(times[step_idx + 1])
                    if tracker.check_step(
                        t_val, t_next, step_, y_prev, _extract_phys(y_),
                        _substep_ext, _extract_phys,
                    ):
                        terminated = True
                        t_final = t_next
                        if not store_trajectory:
                            y_last_ext_host = to_numpy(y_).copy()
                        break
    finally:
        pbar.close()

    if store_trajectory:
        if terminated:
            t_out = t_out[:count]
            y_out = y_out[..., :count]
    else:
        t_out = np.array([t0, t_final], dtype=np.float64)
        y_out = np.stack((y0_ext_host, y_last_ext_host), axis=-1)

    y_phys = 0.5 * (y_out[:m, :] + y_out[m:two_m, :])
    sol = OdeSolution(t=t_out, y=y_phys, step=step_, projection=_projection, proj_dist=proj_dist)
    if check_energy_:
        sol.k = y_out[-1, :] / 2.0
    if params.check_energy and store_trajectory:
        sol.err = hs._compute_energy(sol)
    if tracker is not None:
        sol.t_events, sol.y_events = tracker.finalize()
    return sol


def solve_ivp_symp_implicit(
    y_dot: Callable,
    t_span: tuple,
    y0: ArrayLike,
    params: Parameters,
    t_eval: ArrayLike | None = None,
    command: Callable | None = None,
    events: Callable | Sequence[Callable] | None = None,
    exact_t_eval: bool = False,
    store_trajectory: bool = True,
    _step_observer: Callable[[float, Any], None] | None = None,
) -> OdeSolution:
    """
    Solve a Hamiltonian IVP using an implicit Gauss-Legendre symplectic integrator
    (`'IM2'`, `'GL4'`, or `'GL6'`).

    Supports forward/backward integration, scalar/vectorized `events`, `command`,
    `exact_t_eval=True`, and `store_trajectory=False` streaming mode.
    """
    if params is None or params.step == np.inf:
        raise ValueError("Integration parameters (step) must be provided in 'params' argument.")

    t0, tf = map(float, t_span)
    t_eval_arr = np.asarray(t_eval, dtype=np.float64) if t_eval is not None else None
    nstep, step_ = adjust_step(t_span, params.step, t_eval_arr)
    integrator = _build_implicit_integrator(params.solver, step_, tol=params.tol, max_iter=params.max_iter)

    y0_arr = np.asarray(y0)
    dtype = np.result_type(y0_arr, np.float64)
    y_: NDArray[Any] = y0_arr.astype(dtype, copy=True).ravel()

    times = np.linspace(t0, tf, nstep + 1, dtype=np.float64)
    t_eval_pts: NDArray[np.float64] = times.copy() if t_eval_arr is None else t_eval_arr

    t_out: NDArray[np.float64]
    if store_trajectory:
        t_out = np.empty(len(t_eval_pts), dtype=np.float64)
        y_out = np.empty(y_.shape + t_out.shape, dtype=dtype)
        y_out[:] = np.nan
        eval_indices = _match_eval_indices(times, t_eval_pts)
        n_eval_pts = len(t_eval_pts)
    else:
        y0_host = y_.copy()
        y_last_host = y_.copy()
        eval_indices = np.empty(0, dtype=np.intp)
        n_eval_pts = 0

    event_list = _normalize_events(events)
    tracker: _EventTracker | None = None
    if event_list is not None:
        tracker = _EventTracker(event_list, t0, y_, y_.shape, dtype)

        def _substep_imp(dt_sub: float, t_start: float, y_start: NDArray) -> NDArray:
            sub_integ = integrator.with_step(dt_sub)
            return sub_integ._integrate_onestep(t_start, y_start.copy(), y_dot)[1]

    count = 0
    terminated = False
    t_final = t0
    k_prev: NDArray[Any] | None = None
    pbar = _ProgressBar(nstep, enabled=params.progress, desc=str(integrator.name))
    try:
        for step_idx, t in enumerate(times):
            t_val = float(t)
            t_final = t_val
            if store_trajectory:
                while count < n_eval_pts and eval_indices[count] == step_idx:
                    t_target = float(t_eval_pts[count])
                    dt_delta = t_target - t_val
                    if exact_t_eval and abs(dt_delta) > 1e-14:
                        y_exact = integrator.with_step(dt_delta)._integrate_onestep(t_val, y_.copy(), y_dot)[1]
                        t_out[count] = t_target
                        y_out[..., count] = y_exact
                    else:
                        t_out[count] = t_val
                        y_out[..., count] = y_
                    count += 1
            else:
                y_last_host = y_.copy()

            if _step_observer is not None:
                _step_observer(t_val, y_)
            if command is not None:
                command(t_val, y_)

            if step_idx < nstep:
                y_prev = y_.copy() if tracker is not None else None
                _, y_, k_prev = integrator._integrate_onestep_with_stages(t_val, y_, y_dot, k_prev=k_prev)
                pbar.update(step_idx + 1)
                if tracker is not None:
                    t_next = float(times[step_idx + 1])
                    if tracker.check_step(
                        t_val, t_next, step_, y_prev, y_,
                        _substep_imp, lambda arr: arr,
                    ):
                        terminated = True
                        t_final = t_next
                        if not store_trajectory:
                            y_last_host = y_.copy()
                        break
    finally:
        pbar.close()

    if store_trajectory:
        if terminated:
            t_out = t_out[:count]
            y_out = y_out[..., :count]
    else:
        t_out = np.array([t0, t_final], dtype=np.float64)
        y_out = np.stack((y0_host, y_last_host), axis=-1)

    sol = OdeSolution(t=t_out, y=y_out, step=step_)
    if tracker is not None:
        sol.t_events, sol.y_events = tracker.finalize()
    return sol
