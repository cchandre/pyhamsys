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

from collections.abc import Callable
import math
import re
from typing import Any, cast

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import root

from .backend import get_array_module

METHODS = [
    'Verlet', 'FR', 'Yos6', 'M2', 'M4', 'EFRL', 'PEFRL', 'VEFRL',
    'BM4', 'BM6', 'RKN4b', 'RKN6b', 'RKN6a', 'ABA104', 'ABA864', 'ABA1064',
]

IMPLICIT_METHODS = ['IM2', 'GL4', 'GL6']
IVP_METHODS = ['RK23', 'RK45', 'DOP853', 'Radau', 'BDF', 'LSODA']
ALL_METHODS = METHODS + IMPLICIT_METHODS + IVP_METHODS


def is_yoshida_format(name: str) -> bool:
    if not isinstance(name, str) or not re.match(r'^Yo\d+$', name):
        return False
    order = int(name[2:])
    return order >= 2 and order % 2 == 0


def chi_potential(
    h: float,
    t: float,
    x: NDArray,
    p: NDArray,
    k: NDArray | None = None,
    dvdx: Callable | None = None,
    dvdt: Callable | None = None,
):
    """
    Drift-then-kick symplectic substep exp(h X_V) exp(h X_{T+k}) for H = p^2/2 + V(t, x).

    Matches `SymplecticIntegrator._integrate_onestep`, which passes `t + h` to `chi`.
    """
    if dvdx is None:
        raise ValueError("dvdx function must be provided.")
    x_new = x + h * p
    p_new = p - h * dvdx(t, x_new)
    if k is None:
        return t, x_new, p_new
    if dvdt is None:
        raise ValueError("If k is provided, dvdt must also be provided.")
    return t, x_new, p_new, k - h * dvdt(t, x_new)


def chi_potential_star(
    h: float,
    t: float,
    x: NDArray,
    p: NDArray,
    k: NDArray | None = None,
    dvdx: Callable | None = None,
    dvdt: Callable | None = None,
):
    """
    Kick-then-drift adjoint substep exp(h X_{T+k}) exp(h X_V) for H = p^2/2 + V(t, x).

    Matches `SymplecticIntegrator._integrate_onestep`, which passes `t` to `chi_star`.
    """
    if dvdx is None:
        raise ValueError("dvdx function must be provided.")
    p_new = p - h * dvdx(t, x)
    x_new = x + h * p_new
    if k is None:
        return t + h, x_new, p_new
    if dvdt is None:
        raise ValueError("If k is provided, dvdt must also be provided.")
    return t + h, x_new, p_new, k - h * dvdt(t, x)


class _SeparableChi:
    """Picklable callable implementing one elementary separable splitting sub-map."""

    def __init__(
        self,
        dT_dp: Callable,
        dV_dq: Callable,
        dV_dt: Callable | None,
        order: str,
        kind: str,
        partner: '_SeparableChi | None' = None,
    ) -> None:
        self.dT_dp = dT_dp
        self.dV_dq = dV_dq
        self.dV_dt = dV_dt
        self.order = order
        self.kind = kind
        if partner is None:
            self._separable_spec: tuple[Callable, Callable, Callable | None, str] | None = (
                dT_dp, dV_dq, dV_dt, order
            )
            self._separable_partner: _SeparableChi | None = None
        else:
            self._separable_spec = None
            self._separable_partner = partner

    def _split_state(self, y):
        has_k = (len(y) % 2 == 1)
        if has_k:
            if self.dV_dt is None:
                raise ValueError("Odd-length state vector implies k tracking, so 'dV_dt' must be provided.")
            half = (len(y) - 1) // 2
            return y[:half], y[half:2 * half], y[-1], True
        half = len(y) // 2
        return y[:half], y[half:], None, False

    def _drift_kick(self, h: float, t: float, y):
        xp = get_array_module(y)
        q, p, k, has_k = self._split_state(y)
        q_new = q + h * xp.asarray(self.dT_dp(p))
        p_new = p - h * xp.asarray(self.dV_dq(t, q_new))
        if has_k and self.dV_dt is not None:
            k_new = k - h * xp.reshape(xp.asarray(self.dV_dt(t, q_new)), ())
            return xp.concatenate((q_new, p_new, xp.reshape(k_new, (1,))))
        return xp.concatenate((q_new, p_new))

    def _kick_drift(self, h: float, t: float, y):
        xp = get_array_module(y)
        q, p, k, has_k = self._split_state(y)
        p_new = p - h * xp.asarray(self.dV_dq(t, q))
        q_new = q + h * xp.asarray(self.dT_dp(p_new))
        if has_k and self.dV_dt is not None:
            k_new = xp.reshape(k - h * xp.reshape(xp.asarray(self.dV_dt(t, q)), ()), ())
            return xp.concatenate((q_new, p_new, xp.reshape(k_new, (1,))))
        return xp.concatenate((q_new, p_new))

    def __call__(self, h: float, t: float, y):
        if self.kind == 'dk':
            return self._drift_kick(h, t, y)
        if self.kind == 'kd':
            return self._kick_drift(h, t, y)
        if self.kind == 'chi_kd':
            return self._kick_drift(h, t - h, y)
        return self._drift_kick(h, t + h, y)


def make_separable_chi(
    dT_dp: Callable,
    dV_dq: Callable,
    dV_dt: Callable | None = None,
    order: str = 'drift-kick',
) -> tuple[Callable, Callable]:
    """
    Build a picklable `(chi, chi_star)` pair with signature `(h, t, y) -> y` for
    separable Hamiltonians H(q, p, t) = T(p) + V(q, t).

    When `dV_dt` is provided, the state vector `y` may optionally include an extra
    scalar component `k` at the end (i.e., `y = [q, p, k]`) to track energy conservation
    for non-autonomous systems.
    """
    if order not in ('drift-kick', 'kick-drift'):
        raise ValueError("order must be 'drift-kick' or 'kick-drift'.")

    if order == 'drift-kick':
        chi = _SeparableChi(dT_dp, dV_dq, dV_dt, order, 'dk')
        chi_star = _SeparableChi(dT_dp, dV_dq, dV_dt, order, 'kd', partner=chi)
        return chi, chi_star

    chi = _SeparableChi(dT_dp, dV_dq, dV_dt, order, 'chi_kd')
    chi_star = _SeparableChi(dT_dp, dV_dq, dV_dt, order, 'chi_star_kd', partner=chi)
    return chi, chi_star


def make_verlet_corrector(
    dT_dp: Callable,
    dV_dq: Callable,
) -> tuple[Callable[[float, float, NDArray], NDArray], Callable[[float, float, NDArray], NDArray]]:
    """
    Build a time-symmetric Wisdom-Holman symplectic corrector `(processor, processor_inv)`
    for drift-kick-drift Verlet on near-integrable separable Hamiltonians
    H(q, p) = T(p) + eps * V(q).

    Applying `processor` before integrating with `Verlet` and `processor_inv` when
    sampling cancels the leading O(eps * h^2) and O(eps * h^3) error terms, improving
    the dominant error to O(eps * h^4 + eps^2 * h^2) at negligible cost.
    """
    a = math.sqrt(1.0 / 48.0)

    def _drift(h_step: float, y):
        xp = get_array_module(y)
        half = len(y) // 2
        q, p = y[:half], y[half:]
        return xp.concatenate((q + h_step * xp.asarray(dT_dp(p)), p))

    def _kick(h_step: float, t: float, y):
        xp = get_array_module(y)
        half = len(y) // 2
        q, p = y[:half], y[half:]
        return xp.concatenate((q, p - h_step * xp.asarray(dV_dq(t, q))))

    def processor(h: float, t: float, y):
        ah = a * h
        y = _drift(-ah, y)
        y = _kick(ah, t, y)
        y = _drift(ah, y)
        y = _kick(-ah, t, y)
        y = _drift(ah, y)
        y = _kick(-ah, t, y)
        y = _drift(-ah, y)
        y = _kick(ah, t, y)
        return y

    def processor_inv(h: float, t: float, y):
        ah = a * h
        y = _kick(-ah, t, y)
        y = _drift(ah, y)
        y = _kick(ah, t, y)
        y = _drift(-ah, y)
        y = _kick(ah, t, y)
        y = _drift(-ah, y)
        y = _kick(-ah, t, y)
        y = _drift(ah, y)
        return y

    return processor, processor_inv


class SymplecticIntegrator:
    """
    Explicit symplectic splitting integrators in Python.

    Supports all built-in methods, custom symmetric splitting coefficients via
    `SymplecticIntegrator.from_coefficients`, and optional pre-/post-processing
    corrector kernels (`processor`, `processor_inv`).

    Args:
        name : str
            Name of the symplectic integrator.
        step : float
            Step size (positive for forward integration, negative for backward integration).
        processor : callable, optional
            Pre-processing map `(h, t, y) -> y_proc` applied once before stepping.
        processor_inv : callable, optional
            Inverse processing map `(h, t, y_proc) -> y` applied when sampling output.
    """
    def __repr__(self) -> str:
        return f'{self.__class__.__name__}({self.name})'

    def __str__(self) -> str:
        return f'{self.name}'

    def __init__(
        self,
        name: str,
        step: float,
        processor: Callable | None = None,
        processor_inv: Callable | None = None,
        _alpha_s: ArrayLike | None = None,
    ) -> None:
        if (processor is None) != (processor_inv is None):
            raise ValueError("Both 'processor' and 'processor_inv' must be provided together.")
        self.name = name
        self.step = float(step)
        self.processor = processor
        self.processor_inv = processor_inv

        alpha_s: Any
        if _alpha_s is not None:
            alpha_s = np.asarray(_alpha_s, dtype=np.float64)
            if alpha_s.ndim != 1 or len(alpha_s) == 0:
                raise ValueError("alpha_s must be a non-empty 1-D sequence of coefficients.")
            self._alpha_s = alpha_s.copy()
        elif self.name not in METHODS and not is_yoshida_format(self.name):
            raise ValueError(f"The chosen integrator must be one of {METHODS} or Yo# with # a positive even integer.")
        elif self.name == 'Verlet':
            alpha_s = [0.5]
        elif self.name == 'FR':
            theta = 1 / (2 - 2 ** (1 / 3))
            alpha_s = [theta / 2, theta / 2, 0.5 - theta]
        elif self.name == 'Yos6':
            a = [0.784513610477560, 0.235573213359357, -1.17767998417887, 1.31518632068390]
            alpha_s = [a[0] / 2, a[0] / 2, a[1] / 2, a[1] / 2, a[2] / 2, a[2] / 2, a[3] / 2]
        elif is_yoshida_format(self.name):
            alpha_s = np.asarray([0.5])
            for n in range(1, int(self.name[2:]) // 2):
                x1 = 1 / (2 - 2 ** (1 / (2 * n + 1)))
                x0 = 1 - 2 * x1
                alpha_ = np.concatenate((alpha_s, np.flip(alpha_s)))
                alpha_ = np.concatenate((x1 * alpha_, x0 * alpha_s))
                alpha_s = alpha_.copy()
        elif self.name.endswith('EFRL'):
            if self.name.startswith('V'):
                xi, lam, chi = 0.1644986515575760, -0.02094333910398989, 1.235692651138917
            elif self.name.startswith('P'):
                xi, lam, chi = 0.1786178958448091, -0.2123418310626054, -0.06626458266981849
            else:
                xi, lam, chi = 0.1720865590295143, -0.09156203075515678, -0.1616217622107222
            alpha_s = [xi, 0.5 - lam - xi, lam + xi + chi - 0.5, 0.5 - chi - xi]
        elif self.name == 'M2':
            y = (2 * np.sqrt(326) - 36) ** (1 / 3)
            z = (y ** 2 + 6 * y - 2) / (12 * y)
            alpha_s = [z, 0.5 - z]
        elif self.name == 'M4':
            alpha_s = [
                (14 - np.sqrt(19)) / 108,
                (146 + 5 * np.sqrt(19)) / 540,
                (-23 - 20 * np.sqrt(19)) / 270,
                (-2 + 10 * np.sqrt(19)) / 135,
                1 / 5,
            ]
        elif self.name == 'BM4':
            alpha_s = [
                0.0792036964311957, 0.1303114101821663, 0.2228614958676077,
                -0.3667132690474257, 0.3246481886897062, 0.1096884778767498,
            ]
        elif self.name == 'BM6':
            alpha_s = [
                0.050262764400392, 0.098553683500650, 0.314960616927694,
                -0.447346482695478, 0.492426372489876, -0.425118767797691,
                0.237063913978122, 0.195602488600053, 0.346358189850727,
                -0.362762779254345,
            ]
        elif self.name == 'RKN4b':
            alpha_s = [
                0.082984406417405, 0.162314550766866, 0.233995250731502,
                0.370877414979578, -0.409933719901926, 0.059762097006575,
            ]
        elif self.name == 'RKN6b':
            alpha_s = [
                0.041464998518262, 0.081764777428009, 0.116363894490058,
                0.174189903309500, -0.214196095413653, 0.087146882788236,
                -0.011892898486655, -0.234438862575420, 0.222927475154732,
                0.134281397641196, 0.102388527145735,
            ]
        elif self.name == 'RKN6a':
            alpha_s = [
                0.0378593198406116, 0.053859832783850, 0.048775800318585,
                0.135207369686421, -0.161075257952980, 0.104540892120091,
                0.209700510951356, -0.204785822176643, 0.074641362659228,
                0.069119764509130, 0.037297935860413, 0.291269757886391,
                -0.300064001014902, 0.103652534528448,
            ]
        elif self.name == 'ABA104':
            alpha_s = [
                0.04706710064597251, 0.07181481672222451, 0.1129421186948636,
                0.128108341856638, 0.1545976638231982, -0.4278843305285221,
                0.4133542887856252,
            ]
        elif self.name == 'ABA864':
            alpha_s = [
                0.07113342649822312, 0.1119502609739741, 0.129203166982666,
                0.1815796929159088, 0.3398320688569059, -0.3663966873688647,
                0.03269807114118675,
            ]
        elif self.name == 'ABA1064':
            alpha_s = [
                0.03809449742241219, 0.05776438341466301, 0.08753433270225074,
                0.116911820440748, 0.0907158752847932, 0.1263544726941979,
                0.3095552309573282, -0.3269306129163933,
            ]
        self._alpha_s = np.asarray(alpha_s, dtype=np.float64)
        alpha_s_ = self.step * np.concatenate((self._alpha_s, np.flip(self._alpha_s)))
        alpha_o_ = np.tile([True, False], len(self._alpha_s))
        self._sequence = tuple((float(h), bool(st)) for h, st in zip(alpha_s_, alpha_o_))
        hs_seq = [h for h, _ in self._sequence]
        self._merged_first: float = hs_seq[0]
        self._merged_pairs: tuple[tuple[float, float], ...] = tuple(
            (
                hs_seq[j] + hs_seq[j + 1],
                (hs_seq[j + 1] + hs_seq[j + 2]) if (j + 2 < len(hs_seq)) else hs_seq[j + 1],
            )
            for j in range(0, len(hs_seq), 2)
        )

    @classmethod
    def from_coefficients(
        cls,
        alpha_s: ArrayLike,
        step: float = 1.0,
        name: str = 'custom',
        processor: Callable | None = None,
        processor_inv: Callable | None = None,
        validate_sum: bool = True,
    ) -> 'SymplecticIntegrator':
        """
        Construct a symmetric symplectic integrator from the first half `alpha_s`
        of its palindromic splitting weights (which must sum to 0.5).
        """
        arr = np.asarray(alpha_s, dtype=np.float64)
        if validate_sum and not np.isclose(np.sum(arr), 0.5, atol=1e-10):
            raise ValueError(f"Half-sequence alpha_s must sum to 0.5 (got {np.sum(arr):.12g}).")
        return cls(name=name, step=step, processor=processor, processor_inv=processor_inv, _alpha_s=arr)

    def with_step(self, step: float) -> 'SymplecticIntegrator':
        """Return a copy of this integrator configured with a different step size."""
        return SymplecticIntegrator(
            name=self.name,
            step=step,
            processor=self.processor,
            processor_inv=self.processor_inv,
            _alpha_s=self._alpha_s,
        )

    def _integrate_onestep(self, t: float, y, chi: Callable, chi_star: Callable):
        for h, st in self._sequence:
            y = chi(h, t + h, y) if st else chi_star(h, t, y)
            t += h
        return t, y

    def _integrate_separable_onestep(
        self,
        t: float,
        y,
        dT_dp: Callable,
        dV_dq: Callable,
        dV_dt: Callable | None,
        order: str,
        xp,
        immutable: bool,
    ):
        """
        Execute one full symmetric splitting step for a separable Hamiltonian using
        merged adjacent stages (2x fewer force evaluations, in-place on mutable arrays).
        """
        n_total = len(y)
        has_k = (n_total % 2 == 1)
        if has_k and dV_dt is None:
            raise ValueError("Odd-length state vector implies k tracking, so 'dV_dt' must be provided.")
        half = (n_total - 1) // 2 if has_k else n_total // 2

        if immutable:
            q = y[:half]
            p = y[half:2 * half]
            k = y[-1] if has_k else None
            if order == 'drift-kick':
                q = q + self._merged_first * xp.asarray(dT_dp(p))
                t += self._merged_first
                for hb, ha in self._merged_pairs:
                    p = p - hb * xp.asarray(dV_dq(t, q))
                    if has_k and dV_dt is not None:
                        k = k - hb * xp.reshape(xp.asarray(dV_dt(t, q)), ())
                    q = q + ha * xp.asarray(dT_dp(p))
                    t += ha
            else:
                p = p - self._merged_first * xp.asarray(dV_dq(t, q))
                if has_k and dV_dt is not None:
                    k = k - self._merged_first * xp.reshape(xp.asarray(dV_dt(t, q)), ())
                for ha, hb in self._merged_pairs:
                    q = q + ha * xp.asarray(dT_dp(p))
                    t += ha
                    p = p - hb * xp.asarray(dV_dq(t, q))
                    if has_k and dV_dt is not None:
                        k = k - hb * xp.reshape(xp.asarray(dV_dt(t, q)), ())
            if has_k:
                return t, xp.concatenate((q, p, xp.reshape(k, (1,))))
            return t, xp.concatenate((q, p))

        # Mutable fast path: operate directly on slice views without per-stage allocations
        q = y[:half]
        p = y[half:2 * half]
        if order == 'drift-kick':
            q += self._merged_first * xp.asarray(dT_dp(p))
            t += self._merged_first
            for hb, ha in self._merged_pairs:
                p -= hb * xp.asarray(dV_dq(t, q))
                if has_k and dV_dt is not None:
                    y[-1] -= hb * xp.reshape(xp.asarray(dV_dt(t, q)), ())
                q += ha * xp.asarray(dT_dp(p))
                t += ha
        else:
            p -= self._merged_first * xp.asarray(dV_dq(t, q))
            if has_k and dV_dt is not None:
                y[-1] -= self._merged_first * xp.reshape(xp.asarray(dV_dt(t, q)), ())
            for ha, hb in self._merged_pairs:
                q += ha * xp.asarray(dT_dp(p))
                t += ha
                p -= hb * xp.asarray(dV_dq(t, q))
                if has_k and dV_dt is not None:
                    y[-1] -= hb * xp.reshape(xp.asarray(dV_dt(t, q)), ())
        return t, y


def make_numba_symplectic_stepper(
    integrator: SymplecticIntegrator,
    chi_njit: Callable,
    chi_star_njit: Callable,
) -> Callable:
    """
    Compile a multi-step symplectic integration loop using Numba `@njit` for
    high-speed low-DOF integrations (requires optional `numba` package).

    Args:
        integrator : SymplecticIntegrator
            Configured symplectic splitting integrator.
        chi_njit : numba CPUDispatcher
            `@numba.njit`-compiled `chi(h, t, y) -> y`.
        chi_star_njit : numba CPUDispatcher
            `@numba.njit`-compiled `chi_star(h, t, y) -> y`.

    Returns:
        callable
            Compiled `stepper(t0, y0, nsteps) -> y_final`.
    """
    try:
        from numba import njit
    except ImportError as exc:
        raise ImportError("Optional package 'numba' is required for make_numba_symplectic_stepper.") from exc

    hs_arr = np.array([h for h, _ in integrator._sequence], dtype=np.float64)
    st_arr = np.array([st for _, st in integrator._sequence], dtype=np.bool_)
    n_stages = len(hs_arr)

    @njit
    def _stepper(t0: float, y0: NDArray[np.float64], nsteps: int) -> NDArray[np.float64]:
        t = t0
        y = y0.copy()
        for _ in range(nsteps):
            for k in range(n_stages):
                h = hs_arr[k]
                if st_arr[k]:
                    y = chi_njit(h, t + h, y)
                else:
                    y = chi_star_njit(h, t, y)
                t += h
        return y

    return _stepper


class ImplicitSymplecticIntegrator:
    """
    Implicit Gauss-Legendre symplectic Runge-Kutta integrators:
    - `'IM2'`: 1-stage Implicit Midpoint (order 2)
    - `'GL4'`: 2-stage Gauss-Legendre (order 4)
    - `'GL6'`: 3-stage Gauss-Legendre (order 6)

    All Gauss-Legendre methods are A-stable, time-reversible, symplectic, and
    preserve quadratic invariants (such as harmonic oscillator energy or L2 norm)
    to machine precision.
    """
    def __repr__(self) -> str:
        return f'{self.__class__.__name__}({self.name})'

    def __str__(self) -> str:
        return f'{self.name}'

    def __init__(self, name: str, step: float, tol: float = 1e-12, max_iter: int = 50) -> None:
        if name not in IMPLICIT_METHODS:
            raise ValueError(f"Implicit integrator '{name}' not recognized. Valid options are {IMPLICIT_METHODS}.")
        self.name = name
        self.step = float(step)
        self.tol = float(tol)
        self.max_iter = int(max_iter)

        if name == 'IM2':
            self.A = np.array([[0.5]], dtype=np.float64)
            self.b = np.array([1.0], dtype=np.float64)
            self.c = np.array([0.5], dtype=np.float64)
        elif name == 'GL4':
            s3 = math.sqrt(3.0) / 6.0
            self.A = np.array([[0.25, 0.25 - s3], [0.25 + s3, 0.25]], dtype=np.float64)
            self.b = np.array([0.5, 0.5], dtype=np.float64)
            self.c = np.array([0.5 - s3, 0.5 + s3], dtype=np.float64)
        elif name == 'GL6':
            s15 = math.sqrt(15.0)
            self.A = np.array([
                [5.0 / 36.0, 2.0 / 9.0 - s15 / 15.0, 5.0 / 36.0 - s15 / 30.0],
                [5.0 / 36.0 + s15 / 24.0, 2.0 / 9.0, 5.0 / 36.0 - s15 / 24.0],
                [5.0 / 36.0 + s15 / 30.0, 2.0 / 9.0 + s15 / 15.0, 5.0 / 36.0],
            ], dtype=np.float64)
            self.b = np.array([5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0], dtype=np.float64)
            self.c = np.array([0.5 - s15 / 10.0, 0.5, 0.5 + s15 / 10.0], dtype=np.float64)
        self.nstages = len(self.b)
        # Precompute Lagrange collocation extrapolation matrix E[i, j] = L_j(1 + c_i)
        s = self.nstages
        E = np.ones((s, s), dtype=np.float64)
        for i in range(s):
            tau = 1.0 + self.c[i]
            for j in range(s):
                prod = 1.0
                for col_idx in range(s):
                    if col_idx != j:
                        prod *= (tau - self.c[col_idx]) / (self.c[j] - self.c[col_idx])
                E[i, j] = prod
        self.E = E

    def with_step(self, step: float) -> 'ImplicitSymplecticIntegrator':
        return ImplicitSymplecticIntegrator(self.name, step, tol=self.tol, max_iter=self.max_iter)

    def _estimate_jacobian(self, t: float, y: NDArray, y_dot: Callable, dtype) -> NDArray:
        d = y.size
        eps = 1e-7
        J = np.empty((d, d), dtype=dtype)
        for j in range(d):
            yp = y.copy()
            ym = y.copy()
            yp[j] += eps
            ym[j] -= eps
            fp = np.asarray(y_dot(t, yp), dtype=dtype).ravel()
            fm = np.asarray(y_dot(t, ym), dtype=dtype).ravel()
            J[:, j] = (fp - fm) / (2.0 * eps)
        return J

    def _integrate_onestep_with_stages(
        self,
        t: float,
        y: NDArray,
        y_dot: Callable,
        jac: Callable | None = None,
        k_prev: NDArray[Any] | None = None,
    ) -> tuple[float, NDArray, NDArray[Any]]:
        h = self.step
        s = self.nstages
        d = y.size
        is_complex = np.iscomplexobj(y)
        dtype = np.complex128 if is_complex else np.float64
        if k_prev is not None:
            K: NDArray[Any] = self.E @ k_prev
        else:
            f0 = np.asarray(y_dot(t, y), dtype=dtype).ravel()
            K = np.tile(f0, (s, 1))

        # 1) Fast fixed-point iteration first (optimal for non-stiff steps)
        converged = False
        fp_iters = min(15, self.max_iter)
        for _ in range(fp_iters):
            K_new = np.empty_like(K)
            for i in range(s):
                yi = y + h * (self.A[i] @ K)
                K_new[i] = np.asarray(y_dot(t + self.c[i] * h, yi), dtype=dtype).ravel()
            diff = np.linalg.norm(K_new - K)
            K = K_new
            if diff <= self.tol * (1.0 + np.linalg.norm(K)):
                converged = True
                break

        # 2) Simplified Newton with single LU factorization of I - h * (A kron J)
        if not converged:
            try:
                J: NDArray[Any] = (
                    np.asarray(jac(t + 0.5 * h, y), dtype=dtype).reshape((d, d))
                    if jac is not None
                    else self._estimate_jacobian(t + 0.5 * h, y, y_dot, dtype)
                )
                M = np.eye(s * d, dtype=dtype) - h * cast(Any, np.kron)(self.A, J)
                lu_piv = lu_factor(M)
                for _ in range(self.max_iter):
                    res_mat = np.empty_like(K)
                    for i in range(s):
                        yi = y + h * (self.A[i] @ K)
                        res_mat[i] = K[i] - np.asarray(y_dot(t + self.c[i] * h, yi), dtype=dtype).ravel()
                    delta = lu_solve(lu_piv, res_mat.ravel()).reshape((s, d))
                    K = K - delta
                    if np.linalg.norm(delta) <= self.tol * (1.0 + np.linalg.norm(K)):
                        converged = True
                        break
            except (ValueError, np.linalg.LinAlgError, RuntimeError):
                converged = False

        # 3) Final fallback to SciPy root solver
        if not converged:
            def _res(k_flat: NDArray) -> NDArray:
                k_mat = k_flat.reshape((s, d))
                out = np.empty_like(k_mat)
                for i in range(s):
                    yi = y + h * (self.A[i] @ k_mat)
                    out[i] = k_mat[i] - np.asarray(y_dot(t + self.c[i] * h, yi), dtype=dtype).ravel()
                return out.ravel()

            if is_complex:
                def _res_real(k_r: NDArray[np.float64]) -> NDArray[np.float64]:
                    k_c = np.ascontiguousarray(k_r, dtype=np.float64).view(np.complex128)
                    return np.ascontiguousarray(_res(k_c), dtype=np.complex128).view(np.float64)

                k_init = np.ascontiguousarray(K.ravel(), dtype=np.complex128).view(np.float64)
                sol_r = root(_res_real, k_init, tol=self.tol)
                if not sol_r.success:
                    raise RuntimeError(f"Implicit integrator {self.name} failed to converge at t={t}: {sol_r.message}")
                K = np.ascontiguousarray(sol_r.x, dtype=np.float64).view(np.complex128).reshape((s, d))
            else:
                sol_r = root(_res, K.ravel(), tol=self.tol)
                if not sol_r.success:
                    raise RuntimeError(f"Implicit integrator {self.name} failed to converge at t={t}: {sol_r.message}")
                K = sol_r.x.reshape((s, d))

        return t + h, y + h * (self.b @ K), K

    def _integrate_onestep(
        self, t: float, y: NDArray, y_dot: Callable, jac: Callable | None = None
    ) -> tuple[float, NDArray]:
        t_next, y_next, _ = self._integrate_onestep_with_stages(t, y, y_dot, jac=jac)
        return t_next, y_next
