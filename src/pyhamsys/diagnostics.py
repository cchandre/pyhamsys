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

"""Symplecticity and numerical convergence diagnostic helpers."""

from collections.abc import Callable, Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray


def check_symplecticity(
    step_map: Callable[[float, float, NDArray], NDArray],
    t: float,
    y: ArrayLike,
    h: float,
    btype: str = 'pq',
    eps: float = 1e-7,
) -> float:
    """
    Estimate the symplecticity error max(|M^T J M - J|) of a one-step map
    `step_map(h, t, y) -> y_next` using centered finite differences.

    Args:
        step_map : callable
            One-step map with signature `(h, t, y) -> y_next`.
        t : float
            Evaluation time.
        y : array_like
            Phase-space state vector (`(2n,)` real for `btype='pq'`, or `(n,)`
            complex for `btype='psi'`).
        h : float
            Step size.
        btype : {'pq', 'psi'}, optional
            Canonical coordinate representation. Default is `'pq'`.
        eps : float, optional
            Finite-difference perturbation size. Default is `1e-7`.

    Returns:
        float
            Maximum absolute entry of `M^T J M - J`.
    """
    if btype not in ('pq', 'psi'):
        raise ValueError(f"Unsupported btype='{btype}'. Expected 'pq' or 'psi'.")
    if eps <= 0:
        raise ValueError("eps must be positive.")

    if btype == 'pq':
        y_arr = np.asarray(y, dtype=np.float64).ravel()
        d = y_arr.size
        if d % 2 != 0:
            raise ValueError("For btype='pq', state vector y must have even length 2n.")
        n = d // 2

        def _eval(vec: NDArray[np.float64]) -> NDArray[np.float64]:
            return np.asarray(step_map(h, t, vec), dtype=np.float64).ravel()

        M = np.empty((d, d), dtype=np.float64)
        for j in range(d):
            yp = y_arr.copy()
            ym = y_arr.copy()
            yp[j] += eps
            ym[j] -= eps
            M[:, j] = (_eval(yp) - _eval(ym)) / (2.0 * eps)
    else:
        psi_arr = np.asarray(y, dtype=np.complex128).ravel()
        n = psi_arr.size
        d = 2 * n
        y_real = np.concatenate((psi_arr.real, psi_arr.imag))

        def _eval_psi(vec: NDArray[np.float64]) -> NDArray[np.float64]:
            psi = vec[:n] + 1j * vec[n:]
            out = np.asarray(step_map(h, t, psi), dtype=np.complex128).ravel()
            return np.concatenate((out.real, out.imag))

        M = np.empty((d, d), dtype=np.float64)
        for j in range(d):
            yp_psi = y_real.copy()
            ym_psi = y_real.copy()
            yp_psi[j] += eps
            ym_psi[j] -= eps
            M[:, j] = (_eval_psi(yp_psi) - _eval_psi(ym_psi)) / (2.0 * eps)

    J = np.zeros((d, d), dtype=np.float64)
    J[:n, n:] = np.eye(n)
    J[n:, :n] = -np.eye(n)
    err_mat = M.T @ J @ M - J
    return float(np.max(np.abs(err_mat)))


def estimate_order(
    error_fn: Callable[[float], float],
    steps: Sequence[float],
) -> tuple[NDArray[np.float64], float]:
    """
    Estimate empirical convergence order from a sequence of step sizes and
    an error evaluator `error_fn(step) -> float`.

    Args:
        error_fn : callable
            Function taking a step size `h` and returning a positive scalar error.
        steps : sequence of float
            At least two distinct positive step sizes.

    Returns:
        (orders, mean_order) : tuple of (ndarray, float)
            Pairwise log-log slopes between consecutive steps and their arithmetic mean.
    """
    step_arr = np.asarray(steps, dtype=np.float64)
    if step_arr.ndim != 1 or len(step_arr) < 2:
        raise ValueError("steps must be a 1-D sequence with at least two positive values.")
    if np.any(step_arr <= 0):
        raise ValueError("All step sizes must be positive.")
    errs = np.asarray([float(error_fn(float(h))) for h in step_arr], dtype=np.float64)
    if np.any(errs <= 0):
        raise ValueError("error_fn returned a non-positive error; cannot compute log-log order.")
    orders = np.log(errs[:-1] / errs[1:]) / np.log(step_arr[:-1] / step_arr[1:])
    return orders, float(np.mean(orders))
