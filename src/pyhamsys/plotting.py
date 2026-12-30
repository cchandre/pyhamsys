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

"""Optional matplotlib visualization helpers for Hamiltonian simulations."""

from typing import Optional, Sequence, Union

import numpy as np
from numpy.typing import ArrayLike


def _import_pyplot():
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError(
            "Optional package 'matplotlib' is required for pyhamsys.plotting. "
            "Install it with `pip install \"pyhamsys[plot]\"`."
        ) from exc
    return plt


def plot_phase_space(
    sol,
    dof: Optional[int] = None,
    mod: Optional[float] = None,
    ax=None,
    show: bool = False,
    **kwargs,
):
    """
    Plot a 2-D canonical phase portrait `(q, p)` or Poincaré section.

    Args:
        sol : OdeSolution or sequence of OdeSolution
            Simulation solution(s) with canonical state `y = [q, p]`.
        dof : int, optional
            Degree-of-freedom index to plot (0-indexed). If None, plots all DOFs.
        mod : float, optional
            Wrap `q` modulo `mod` (e.g., `2 * np.pi` for periodic angle coordinates).
        ax : matplotlib.axes.Axes, optional
            Axes to draw into; creates a new figure/axes if None.
        show : bool, optional
            If True, calls `plt.show()`. Default is False.
        **kwargs :
            Forwarded to `ax.plot`.

    Returns:
        (fig, ax)
    """
    plt = _import_pyplot()
    if ax is None:
        fig, ax = plt.subplots()
    else:
        fig = ax.figure

    sols = sol if isinstance(sol, (list, tuple)) else [sol]
    plot_kw = {'linewidth': 1.2}
    plot_kw.update(kwargs)

    for s in sols:
        q_all, p_all = np.split(s.y, 2)
        if dof is not None:
            q_plot = q_all[dof]
            p_plot = p_all[dof]
        else:
            q_plot = q_all.T
            p_plot = p_all.T
        if mod is not None:
            q_plot = np.mod(q_plot, mod)
        ax.plot(q_plot, p_plot, **plot_kw)

    if mod is not None:
        ax.set_xlim(0.0, mod)
    ax.set_xlabel('$q$' if dof is None else f'$q_{{{dof}}}$')
    ax.set_ylabel('$p$' if dof is None else f'$p_{{{dof}}}$')
    ax.grid(True, alpha=0.3)
    if show:
        plt.show()
    return fig, ax


def plot_energy_error(
    sol,
    hs,
    ax=None,
    log: bool = True,
    show: bool = False,
    **kwargs,
):
    """
    Plot absolute energy drift `|H(t, y) + k(t) - H(t0, y0)|` versus time.
    """
    plt = _import_pyplot()
    if ax is None:
        fig, ax = plt.subplots()
    else:
        fig = ax.figure

    val_h = hs._compute_energy(sol, maxerror=False)
    drift = np.abs(val_h - val_h[0])
    if log:
        ax.semilogy(sol.t, np.maximum(drift, 1e-17), **kwargs)
    else:
        ax.plot(sol.t, drift, **kwargs)
    ax.set_xlabel('$t$')
    ax.set_ylabel(r'$|\Delta H(t)|$')
    ax.grid(True, alpha=0.3)
    if show:
        plt.show()
    return fig, ax


def plot_invariants(
    sol,
    hs,
    ax=None,
    log: bool = True,
    show: bool = False,
    **kwargs,
):
    """
    Plot absolute drift of every conserved quantity registered in `hs.invariants`.
    """
    plt = _import_pyplot()
    if not getattr(hs, 'invariants', None):
        raise ValueError("No invariants are registered on the HamSys instance.")
    if ax is None:
        fig, ax = plt.subplots()
    else:
        fig = ax.figure

    for name, fn in hs.invariants.items():
        v0 = np.asarray(fn(float(sol.t[0]), sol.y[:, 0]))
        drift = np.array([
            float(np.max(np.abs(np.asarray(fn(float(t_val), y_val)) - v0)))
            for t_val, y_val in zip(sol.t, sol.y.T)
        ])
        if log:
            ax.semilogy(sol.t, np.maximum(drift, 1e-17), label=name, **kwargs)
        else:
            ax.plot(sol.t, drift, label=name, **kwargs)

    ax.set_xlabel('$t$')
    ax.set_ylabel('Invariant drift')
    ax.legend()
    ax.grid(True, alpha=0.3)
    if show:
        plt.show()
    return fig, ax


def plot_wavefunction(
    sol,
    xgrid: ArrayLike,
    mode: str = 'heatmap',
    snapshots: Optional[Sequence[int]] = None,
    ax=None,
    show: bool = False,
    **kwargs,
):
    """
    Plot probability density `|psi(x, t)|^2` for a `btype='psi'` simulation.

    Args:
        sol : OdeSolution
            Complex wavefunction trajectory with shape `(nx, nt)`.
        xgrid : array_like, shape `(nx,)`
            Spatial grid coordinates.
        mode : {'heatmap', 'snapshots'}, optional
            `'heatmap'` draws a 2-D space-time `pcolormesh`; `'snapshots'` overlays
            selected time slices. Default is `'heatmap'`.
        snapshots : sequence of int, optional
            Time indices for `mode='snapshots'` (defaults to 5 evenly spaced slices).
    """
    if mode not in ('heatmap', 'snapshots'):
        raise ValueError("mode must be 'heatmap' or 'snapshots'.")
    plt = _import_pyplot()
    if ax is None:
        fig, ax = plt.subplots()
    else:
        fig = ax.figure

    x_arr = np.asarray(xgrid, dtype=np.float64)
    density = np.abs(sol.y) ** 2

    if mode == 'heatmap':
        mesh = ax.pcolormesh(sol.t, x_arr, density, shading='auto', **kwargs)
        fig.colorbar(mesh, ax=ax, label=r'$|\psi(x, t)|^2$')
        ax.set_xlabel('$t$')
        ax.set_ylabel('$x$')
    else:
        nt = len(sol.t)
        indices = snapshots if snapshots is not None else np.linspace(0, nt - 1, min(5, nt), dtype=int)
        for idx in indices:
            ax.plot(x_arr, density[:, idx], label=f'$t = {sol.t[idx]:.2f}$', **kwargs)
        ax.set_xlabel('$x$')
        ax.set_ylabel(r'$|\psi(x, t)|^2$')
        ax.legend()
        ax.grid(True, alpha=0.3)

    if show:
        plt.show()
    return fig, ax
