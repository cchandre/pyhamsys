# pyHamSys

[![PyPI](https://img.shields.io/pypi/v/pyhamsys)](https://pypi.org/project/pyhamsys/)
[![CI](https://github.com/cchandre/pyhamsys/actions/workflows/ci.yml/badge.svg)](https://github.com/cchandre/pyhamsys/actions/workflows/ci.yml)
[![Python](https://img.shields.io/pypi/pyversions/pyhamsys)](https://pypi.org/project/pyhamsys/)
[![License](https://img.shields.io/badge/license-BSD--2--Clause-lightgray)](./LICENSE)
[![SWH](https://archive.softwareheritage.org/badge/swh:1:dir:ee0bf7bb42dc8bba132eb67175cfb384be7c9f3d/)](https://archive.softwareheritage.org/swh:1:dir:ee0bf7bb42dc8bba132eb67175cfb384be7c9f3d;origin=https://github.com/cchandre/pyhamsys;visit=swh:1:snp:37db4c3c24cb9f94211881570756d4265235afe8;anchor=swh:1:rev:bcf5c7d9174d7401ec40b6abeb6d8fe689fca26c)

**pyHamSys** (*Python Hamiltonian Systems*) is an open-source Python library for modeling, analyzing, and integrating autonomous and non-autonomous Hamiltonian systems with structure-preserving symplectic integrators.

## Installation

```bash
python3 -m pip install pyhamsys
```

Optional extras for symbolic vector-field derivation (`sympy`) and plotting (`matplotlib`):

```bash
python3 -m pip install "pyhamsys[all]"
```

## Quickstart

```python
import numpy as np
from pyhamsys import HamSys, Parameters, plot_phase_space

hs = HamSys(
    ndof=1,
    y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
    hamiltonian=lambda t, y: float(y[1]**2 / 2 - np.cos(y[0])),
)
hs.set_separable_splitting(dT_dp=lambda p: p, dV_dq=lambda t, q: np.sin(q))

sol = hs.integrate(
    np.array([2.5, 0.0]),
    np.linspace(0, 20, 401),
    Parameters(step=0.05, solver="BM4", check_energy=True),
)
print(sol)
plot_phase_space(sol, show=True)
```

Or derive equations of motion symbolically (for either real `btype='pq'` or complex `btype='psi'` coordinates):

```python
import numpy as np
import sympy as sp
from pyhamsys import HamSys, Parameters

hs = HamSys()
hs.compute_vector_field(lambda q, p, t: p**2 / 2 - sp.cos(q), output=True)
sol = hs.integrate([3.0, 0.0], np.linspace(0, 20, 512), Parameters(step=0.1, extension=True, check_energy=True))
```

## Which Integrator Should I Choose?

| Problem type | Recommended solver | Notes |
|---|---|---|
| Separable $H = T(p) + V(q, t)$ | `BM4`, `RKN6a` (`extension=False`) | Use `hs.set_separable_splitting(...)`; fastest & machine-precision energy conservation |
| Near-integrable $H = A + \varepsilon B$ | `ABA864`, `ABA1064`, or processed `Verlet` | Use `make_verlet_corrector` or `ABA*` with $A$ applied first in `chi` |
| Non-separable $H(q, p, t)$ (explicit) | `BM4` with `extension=True` | Choose `projection='symmetric'` (highest accuracy), `'midpoint'` (default), or `omega=...` (Tao's restraint) |
| Non-separable / stiff / exact quadratic invariants | `GL4`, `GL6`, `IM2` (`IMPLICIT_METHODS`) | A-stable Gauss–Legendre collocation; no phase-space doubling |
| Adaptive step size / quick prototype | `DOP853`, `RK45` (`IVP_METHODS`) | Standard SciPy adaptive IVP solvers with automatic `k_dot` energy tracking |

### Benchmark Snapshot (2-DOF Hénon–Heiles, $T = 50$, $h = 0.05$)

| Method | Max $\|\Delta H\|$ | Wall time |
|---|---:|---:|
| `BM4` (separable split) | `1.71e-10` | ~44 ms |
| `RKN6a` (separable split) | `4.86e-16` | ~100 ms |
| `BM4` extended (`projection='symmetric'`) | `3.22e-11` | ~167 ms |
| `GL4` (implicit Gauss–Legendre) | `6.44e-10` | ~65 ms |
| `GL6` (implicit Gauss–Legendre) | `3.18e-14` | ~84 ms |

Run `python3 benchmarks/benchmark_integrators.py` to reproduce on your machine.

---

## Pre-Defined Symplectic Integrators

<details>
<summary><strong>Full catalog of explicit splitting, implicit Gauss–Legendre, and custom integrators</strong></summary>

- `Verlet` (order 2, all-purpose), also referred to as Strang or Störmer–Verlet splitting
- From [Forest, Ruth, Physica D 43, 105 (1990)](https://doi.org/10.1016/0167-2789(90)90019-L):
  - `FR` (order 4, all-purpose)
- From [Yoshida, Phys. Lett. A 150, 262 (1990)](https://doi.org/10.1016/0375-9601(90)90092-3):
  - `Yo#`: `#` is any positive even integer (e.g., `Yo4`, `Yo6`, `Yo8`)
  - `Yos6` (order 6, all-purpose, solution A from Table 1)
- From [McLachlan, SIAM J. Sci. Comp. 16, 151 (1995)](https://doi.org/10.1137/0916010):
  - `M2` (order 2, all-purpose), `M4` (order 4, all-purpose)
- From [Omelyan, Mryglod, Folk, Comput. Phys. Commun. 146, 188 (2002)](https://doi.org/10.1016/S0010-4655(02)00451-4):
  - `EFRL` (order 4) optimized for $H = A + B$
  - `PEFRL` and `VEFRL` (order 4) optimized for $H = A(p) + B(q)$. Under state-map composition ($\chi(h, t, y) = \exp(h X_2)\exp(h X_1)y$, applying $X_1$ first then $X_2$): for `PEFRL`, `chi` applies $A$ first then $B$ ($\exp(h X_B)\exp(h X_A)$); for `VEFRL`, `chi` applies $B$ first then $A$ ($\exp(h X_A)\exp(h X_B)$).
- From [Blanes, Moan, J. Comput. Appl. Math. 142, 313 (2002)](https://doi.org/10.1016/S0377-0427(01)00492-7):
  - `BM4` (order 4, $S_6$, all-purpose), `BM6` (order 6, $S_{10}$, all-purpose)
  - `RKN4b` (order 4, $\text{SRKN}_6^b$), `RKN6b` (order 6, $\text{SRKN}_{11}^b$): `chi` applies $B$ first then $A$ ($\exp(h X_A)\exp(h X_B)$).
  - `RKN6a` (order 6, $\text{SRKN}_{14}^a$): `chi` applies $A$ first then $B$ ($\exp(h X_B)\exp(h X_A)$).
- From [Blanes, Casas, Farrés, Laskar, Makazaga, Murua, Appl. Numer. Math. 68, 58 (2013)](http://dx.doi.org/10.1016/j.apnum.2013.01.003):
  - `ABA104` (order (10,4)), `ABA864` (order (8,6,4)), `ABA1064` (order (10,6,4)) optimized for $H = A + \varepsilon B$: `chi` applies $A$ first then $B$ ($\exp(h X_B)\exp(h X_A)$).
- Implicit Gauss–Legendre symplectic Runge–Kutta (`IMPLICIT_METHODS`):
  - `IM2` (order 2, Implicit Midpoint), `GL4` (order 4), `GL6` (order 6)
- Custom splitting coefficients & processed schemes:
  - `SymplecticIntegrator.from_coefficients(alpha_s, step, processor=..., processor_inv=...)`
  - `make_verlet_corrector(dT_dp, dV_dq)` for time-symmetric Wisdom–Holman processed `Verlet`
  - `make_numba_symplectic_stepper(integrator, chi_njit, chi_star_njit)` for optional Numba JIT acceleration

</details>

---

## Core API Highlights

- **`HamSys(ndof=1, btype='pq', invariants=None, **kwargs)`**:
  - Half-integer `ndof` (e.g., `1.5`) marks explicit time dependence; `btype='psi'` selects complex canonical coordinates $\psi = (q + i p)/\sqrt{2}$.
  - `compute_vector_field(hamiltonian, output=False, check_energy=True, compute_jacobian=False, vectorized=False)` supports both `'pq'` and `'psi'` coordinates and auto-configures separable splittings.
  - `set_separable_splitting(dT_dp, dV_dq, dV_dt=None, order='drift-kick')` configures `chi` and `chi_star` directly.
  - `integrate(z0, t_eval, params, command=None, events=None, exact_t_eval=False, store_trajectory=True)` supports forward & backward integration, scalar & vectorized 1-D `events`, streaming mode, exact non-uniform `t_eval`, energy checks, and `invariants` monitoring.
  - `integrate_ensemble(z0_list, t_eval, params, max_workers=None, executor='thread')` integrates batches of initial conditions in parallel.
  - `compute_lyapunov(tf, z0, reortho_dt, params, coupled=False)` computes Lyapunov exponents for uncoupled 1-DOF ensembles (`coupled=False`) or general coupled multi-DOF systems (`coupled=True`).
  - `save_data(params=None, filename='hamsys', author='', fmt=None, **results)` saves to `.mat` or `.npz`.
- **Diagnostics & Visualization**:
  - `check_symplecticity`, `estimate_order`, `compute_msd` (FFT-accelerated), `antiderivative`, `cart2sph`, `sph2cart`, `rotating`, `field_envelope`.
  - `plot_phase_space`, `plot_energy_error`, `plot_invariants`, `plot_wavefunction`, and compact `sol.summary()` / `print(sol)`.
  - `Parameters(..., progress=True)` enables an inline progress bar (using `tqdm` when installed).

See the full documentation in [docs/index.md](./docs/index.md) ([Symplectic Integrators](./docs/integrators.md), [User Guide & Tutorials](./docs/guide.md), [API Reference](./docs/api.md)), [Examples](./Examples), and [benchmarks/benchmark_integrators.py](./benchmarks/benchmark_integrators.py).

---

### References

- [1] Hairer, Lubich, Wanner (2006), *Geometric Numerical Integration* (Springer)
- [2] McLachlan, R. (2022), *Tuning symplectic integrators is easy and worthwhile*, Commun. Comput. Phys. 31, 987
- [3] Pihajoki, P. (2015), *Explicit methods in extended phase space for inseparable Hamiltonian problems*, Celest. Mech. Dyn. Astron. 121, 211
- [4] Tao, M. (2016), *Explicit symplectic approximation of nonseparable Hamiltonians*, Phys. Rev. E 94, 043303
- [5] Jayawardana, B., Ohsawa, T. (2023), *Semiexplicit symplectic integrators for non-separable Hamiltonian systems*, Math. Comp. 92, 251

---

This work has been carried out within the framework of the French Federation for Magnetic Fusion Studies (FR-FCM).  
For more information: <cristel.chandre@cnrs.fr>
