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

import warnings

import numpy as xp
from numpy.typing import ArrayLike, NDArray
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq
from scipy.optimize import curve_fit
from scipy.stats import linregress


def _r2_score(y_true: NDArray[xp.float64], y_pred: NDArray[xp.float64]) -> float:
    ss_res = xp.sum((y_true - y_pred) ** 2)
    ss_tot = xp.sum((y_true - xp.mean(y_true)) ** 2)
    if ss_tot == 0:
        return 1.0 if ss_res == 0 else 0.0
    return float(1.0 - ss_res / ss_tot)


def _msd_1d_fft(arr: NDArray[xp.float64]) -> NDArray[xp.float64]:
    """
    Compute exact mean-squared displacement along axis=-1 in O(nt log nt) time
    using FFT autocorrelation (Wiener-Khinchin theorem).
    """
    nt = arr.shape[-1]
    n_fft = next_fast_len(2 * nt)
    spec = rfft(arr, n=n_fft, axis=-1)
    acf = irfft(spec * xp.conj(spec), n=n_fft, axis=-1)[..., :nt]

    sq = arr ** 2
    cs = xp.concatenate((xp.zeros(arr.shape[:-1] + (1,), dtype=sq.dtype), xp.cumsum(sq, axis=-1)), axis=-1)
    total = cs[..., -1:]
    s1 = total - cs[..., :-1]
    s2 = cs[..., nt:0:-1]
    counts = xp.arange(nt, 0, -1, dtype=xp.float64)
    msd = (s1 + s2 - 2.0 * acf) / counts
    return xp.maximum(msd, 0.0)


def compute_msd(sol, plot_data: bool = False, output_r2: bool = False):
    x, y = xp.split(sol.y, 2)
    nt = len(sol.t)
    if nt < 2:
        raise ValueError("Solution must contain at least two time points to compute MSD.")
    t_lag = xp.asarray(sol.t, dtype=xp.float64) - sol.t[0]
    r2 = (_msd_1d_fft(xp.asarray(x, dtype=xp.float64)) + _msd_1d_fft(xp.asarray(y, dtype=xp.float64))).mean(axis=0)
    i_start, i_end = nt // 8, 7 * nt // 8
    if i_end - i_start < 2:
        i_start, i_end = 0, nt
    t_win, r2_win = t_lag[i_start:i_end], r2[i_start:i_end]
    res = linregress(t_win, r2_win)
    diff_data = [res.slope, res.intercept, res.rvalue ** 2]
    def func_fit(t, a, b):
        return (a * t) ** b
    popt = curve_fit(func_fit, t_win, r2_win, bounds=((0, 0.25), (xp.inf, 3)))[0]
    r2_fit = func_fit(t_win, *popt)
    interp_data = [*popt, _r2_score(r2_win, r2_fit)]
    if plot_data:
        import matplotlib.pyplot as plt

        plt.plot(t_lag, r2, ':', color='r', lw=1)
        plt.plot(t_win, r2_win, '-', color='r', lw=2)
        plt.plot(t_win, r2_fit, '-.', color='r', lw=2)
        plt.xlabel('$t$')
        plt.ylabel('$r^2$')
        plt.show()
    if output_r2:
        return t_lag, r2, diff_data, interp_data
    return diff_data, interp_data


def antiderivative(vec: ArrayLike, N: int | None = None, axis: int = -1) -> NDArray[xp.float64]:
    vec_arr = xp.asarray(vec)
    n = vec_arr.shape[axis] if N is None else N
    if n != vec_arr.shape[axis]:
        raise ValueError(f"N ({n}) must match vec.shape[{axis}] ({vec_arr.shape[axis]}).")
    nu = rfftfreq(n, d=1 / n)
    div = xp.zeros_like(nu, dtype=complex)
    div[1:] = 1 / (1j * nu[1:])
    if n % 2 == 0:
        div[-1] = 0
    shape = [1] * vec_arr.ndim
    shape[axis] = -1
    div = div.reshape(shape)
    return irfft(rfft(vec_arr, axis=axis) * div, n=n, axis=axis)


def padwrap(vec: ArrayLike) -> NDArray:
    vec_arr = xp.asarray(vec)
    return xp.concatenate((vec_arr, vec_arr[..., 0][..., xp.newaxis]), axis=-1)


def make_array(data: ArrayLike, shape: tuple, squeeze: bool = True) -> NDArray:
    arr = xp.asarray(data).reshape(*shape)
    return xp.squeeze(arr) if squeeze else arr


def get_last_elements(a: ArrayLike, axis: int = 0) -> NDArray:
    arr = xp.asarray(a)
    shape = list(arr.shape)
    shape[axis] = 1
    return xp.take(arr, -1, axis=axis).reshape(tuple(shape))


def cart2sph(state: ArrayLike, dim: int = 2) -> NDArray[xp.float64]:
    state_arr = xp.asarray(state, dtype=xp.float64)
    if dim == 2:
        x, y, px, py = state_arr
        r, phi = xp.hypot(x, y), xp.arctan2(y, x)
        if xp.any(r == 0):
            warnings.warn(
                "cart2sph(dim=2) encountered coordinate singularity r == 0; p_r is set to NaN.",
                RuntimeWarning,
                stacklevel=2,
            )
        with xp.errstate(divide='ignore', invalid='ignore'):
            p_r = xp.where(r != 0, (x * px + y * py) / r, xp.nan)
        p_phi = x * py - y * px
        return xp.concatenate(([r], [phi], [p_r], [p_phi]), axis=0)
    elif dim == 3:
        x, y, z, px, py, pz = state_arr
        xy, phi = xp.hypot(x, y), xp.arctan2(y, x)
        r, theta = xp.hypot(xy, z), xp.arctan2(xy, z)
        if xp.any(r == 0) or xp.any(xy == 0):
            warnings.warn(
                "cart2sph(dim=3) encountered coordinate singularity (r == 0 or polar axis xy == 0); "
                "singular momenta are set to NaN.",
                RuntimeWarning,
                stacklevel=2,
            )
        with xp.errstate(divide='ignore', invalid='ignore'):
            p_r = xp.where(r != 0, (x * px + y * py + z * pz) / r, xp.nan)
            p_theta = xp.where(xy != 0, ((x * px + y * py) * z - pz * xy ** 2) / xy, xp.nan)
        p_phi = x * py - y * px
        return xp.concatenate(([r], [theta], [phi], [p_r], [p_theta], [p_phi]), axis=0)
    else:
        raise ValueError(f"Unsupported dimension dim={dim}. Expected 2 or 3.")


def sph2cart(state: ArrayLike, dim: int = 2) -> NDArray[xp.float64]:
    state_arr = xp.asarray(state, dtype=xp.float64)
    if dim == 2:
        r, phi, p_r, p_phi = state_arr
        x, y = r * xp.cos(phi), r * xp.sin(phi)
        if xp.any(r == 0):
            warnings.warn(
                "sph2cart(dim=2) encountered coordinate singularity r == 0; momenta set to NaN.",
                RuntimeWarning,
                stacklevel=2,
            )
        with xp.errstate(divide='ignore', invalid='ignore'):
            px = xp.where(r != 0, p_r * xp.cos(phi) - p_phi * xp.sin(phi) / r, xp.nan)
            py = xp.where(r != 0, p_r * xp.sin(phi) + p_phi * xp.cos(phi) / r, xp.nan)
        return xp.concatenate(([x], [y], [px], [py]), axis=0)
    elif dim == 3:
        r, theta, phi, p_r, p_theta, p_phi = state_arr
        sin_t, cos_t = xp.sin(theta), xp.cos(theta)
        sin_p, cos_p = xp.sin(phi), xp.cos(phi)
        r_sin_t = r * sin_t
        x = r * sin_t * cos_p
        y = r * sin_t * sin_p
        z = r * cos_t
        if xp.any(r == 0) or xp.any(r_sin_t == 0):
            warnings.warn(
                "sph2cart(dim=3) encountered coordinate singularity (r == 0 or sin(theta) == 0); "
                "singular momenta are set to NaN.",
                RuntimeWarning,
                stacklevel=2,
            )
        with xp.errstate(divide='ignore', invalid='ignore'):
            px = xp.where(
                (r != 0) & (r_sin_t != 0),
                p_r * sin_t * cos_p + p_theta * cos_t * cos_p / r - p_phi * sin_p / r_sin_t,
                xp.nan,
            )
            py = xp.where(
                (r != 0) & (r_sin_t != 0),
                p_r * sin_t * sin_p + p_theta * cos_t * sin_p / r + p_phi * cos_p / r_sin_t,
                xp.nan,
            )
            pz = xp.where(r != 0, p_r * cos_t - p_theta * sin_t / r, xp.nan)
        return xp.concatenate(([x], [y], [z], [px], [py], [pz]), axis=0)
    else:
        raise ValueError(f"Unsupported dimension dim={dim}. Expected 2 or 3.")


def rotating(state: ArrayLike, angle: float, type: str = 'cartesian', dim: int = 2) -> NDArray[xp.float64]:
    if dim not in (2, 3):
        raise ValueError(f"Unsupported dimension dim={dim}. Expected 2 or 3.")
    if type not in ('cartesian', 'spherical'):
        raise ValueError(f"Unsupported coordinate type='{type}'. Expected 'cartesian' or 'spherical'.")
    state_ = xp.asarray(state, dtype=xp.float64).copy()
    if type == 'spherical':
        state_ = sph2cart(state_, dim=dim)
    if dim == 2:
        x, y, px, py = state_
    else:
        x, y, z, px, py, pz = state_
    c, s = xp.cos(angle), xp.sin(angle)
    xr = x * c + y * s
    yr = -x * s + y * c
    pxr = px * c + py * s
    pyr = -px * s + py * c
    if dim == 2:
        state_ = xp.concatenate(([xr], [yr], [pxr], [pyr]), axis=0)
    else:
        state_ = xp.concatenate(([xr], [yr], [z], [pxr], [pyr], [pz]), axis=0)
    return cart2sph(state_, dim=dim) if type == 'spherical' else state_


def field_envelope(
    t: float | ArrayLike, te_au: ArrayLike, envelope: str = 'sinus'
) -> float | NDArray[xp.float64]:
    te_au_arr = xp.asarray(te_au, dtype=xp.float64)
    te = xp.cumsum(te_au_arr)
    t_arr = xp.asarray(t, dtype=xp.float64)
    if envelope == 'sinus':
        with xp.errstate(divide='ignore', invalid='ignore'):
            ramp_up = xp.where(te_au_arr[0] > 0, xp.sin(xp.pi * t_arr / (2 * te_au_arr[0])) ** 2, 1.0)
            ramp_dn = xp.where(te_au_arr[2] > 0, xp.sin(xp.pi * (te[2] - t_arr) / (2 * te_au_arr[2])) ** 2, 0.0)
        return xp.where(
            t_arr <= 0,
            0.0,
            xp.where(t_arr <= te[0], ramp_up, xp.where(t_arr <= te[1], 1.0, xp.where(t_arr <= te[2], ramp_dn, 0.0))),
        )
    elif envelope == 'const':
        return xp.ones_like(t_arr) if t_arr.ndim > 0 else 1.0
    elif envelope == 'trapez':
        with xp.errstate(divide='ignore', invalid='ignore'):
            ramp_up = xp.where(te_au_arr[0] > 0, t_arr / te_au_arr[0], 1.0)
            ramp_dn = xp.where(te_au_arr[2] > 0, (te[2] - t_arr) / te_au_arr[2], 0.0)
        return xp.where(
            t_arr <= 0,
            0.0,
            xp.where(t_arr <= te[0], ramp_up, xp.where(t_arr <= te[1], 1.0, xp.where(t_arr <= te[2], ramp_dn, 0.0))),
        )
    else:
        raise ValueError(f"'{envelope}' envelope not defined. Valid envelopes are 'sinus', 'const', and 'trapez'.")
