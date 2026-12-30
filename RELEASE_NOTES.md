# pyHamSys 1.0

We are pleased to announce the first official release of **pyHamSys** (*Python Hamiltonian Systems*), an open-source Python library for modeling, analyzing, and integrating autonomous and non-autonomous Hamiltonian systems with structure-preserving symplectic integrators.

## Installation

```bash
pip install pyhamsys
```

Optional extras:

```bash
pip install "pyhamsys[symbolic]"   # SymPy symbolic vector-field & Jacobian derivation
pip install "pyhamsys[plot]"       # Matplotlib phase-space, energy, and wavefunction plots
pip install "pyhamsys[numba]"      # Numba @njit compiled time-stepping loops
pip install "pyhamsys[jax]"        # JAX jit + lax.scan / vmap (CPU, GPU, TPU)
pip install "pyhamsys[gpu]"        # CuPy GPU execution (NVIDIA CUDA)
pip install "pyhamsys[all]"        # SymPy + Matplotlib
```

**Requirements:** Python `>= 3.10`, `numpy`, and `scipy`.

---

## Highlights

### Symplectic & Adaptive Integrators
- **Explicit symplectic splitting schemes** (`METHODS` + arbitrary even-order Yoshida compositions `Yo#`):
  - General symmetric compositions: `Verlet`, `FR4`, `BM4`, `BM6`, `BM8`, `BM10`
  - Runge–Kutta–Nyström (RKN) schemes: `RKN4`, `RKN6a`, `RKN6b`, `RKN8`
  - Near-integrable $H = A + \varepsilon B$ schemes: `ABA864`, `ABA1064`, `ABA1064_2`
  - Custom & processed integrators via `SymplecticIntegrator.from_coefficients(...)` and Wisdom–Holman symplectic correctors via `make_verlet_corrector(...)`.
- **Zero-boilerplate separable splittings**: `HamSys.set_separable_splitting(dT_dp, dV_dq, dV_dt=None)` and `make_separable_chi(...)` with automatic adjacent-stage merging (2× fewer force evaluations) and automatic energy-variable $k$ tracking for time-dependent systems.
- **Explicit extended phase-space integrators** (`extension=True`) for arbitrary non-separable Hamiltonians $H(q, p, t)$:
  - Supports `'midpoint'` projection, warm-started `'symmetric'` projection, Tao's restraint coupling (`omega`), and dissipation (`diss`), with merged stage stepping and optional combined `yk_dot(t, y) -> (dy, dk)` hooks.
- **Implicit Gauss–Legendre symplectic Runge–Kutta integrators** (`IM2`, `GL4`, `GL6`):
  - A-stable, time-reversible, symplectic, and exact for quadratic invariants, accelerated with Lagrange collocation stage extrapolation and simplified Newton–LU solves.
- **SciPy adaptive IVP integration** (`RK45`, `RK23`, `DOP853`, `Radau`, `BDF`, `LSODA`) with automatic energy-conservation tracking for non-autonomous systems.

### Symbolic Derivation & Dynamical Analysis
- **Symbolic equations of motion** (`HamSys.compute_vector_field`): derives `y_dot`, `k_dot`, `yk_dot`, `hamiltonian`, separable splittings, and tangent Jacobians (`compute_jacobian=True`) with SymPy CSE code generation (`cse=True`) for both real canonical coordinates (`btype='pq'`) and complex canonical wavefunctions (`btype='psi'`, Wirtinger derivatives).
- **Backward integration, events & streaming**:
  - Forward and backward time integration (`tf < t0`) across all solvers.
  - Scalar and vectorized per-trajectory `events` detection with Brent root refinement and chronological terminal-event ordering.
  - `exact_t_eval=True` for exact non-uniform evaluation times and `store_trajectory=False` for memory-bounded streaming.
  - General invariant monitoring (`HamSys(..., invariants=...)`).
- **Chaos, transport & diagnostics**:
  - Full Lyapunov spectrum via periodic QR re-orthonormalization (`HamSys.compute_lyapunov`, uncoupled, coupled multi-DOF, and symplectic tangent propagation).
  - FFT-accelerated $O(n_t \log n_t)$ mean-squared displacement (`compute_msd`), numerical symplecticity verification (`check_symplecticity`), and empirical convergence-order estimation (`estimate_order`).
  - Coordinate & signal utilities (`cart2sph`, `sph2cart`, `rotating`, `antiderivative`, `field_envelope`), `.mat` / `.npz` export (`save_data`), and plotting helpers (`plot_phase_space`, `plot_energy_error`, `plot_invariants`, `plot_wavefunction`).

### Compiled, Parallel & GPU Acceleration
- **Selectable execution backend** via `Parameters(backend=...)`: `'numpy'` (default), `'numba'` (`@njit` compiled loops), `'jax'` (`jax.jit` + `jax.lax.scan` / `fori_loop` + `jax.vmap` ensemble batching), and `'cupy'` (GPU arrays), plus `available_backends()` and standalone compiler factories (`make_numba_separable_stepper`, `make_numba_sympext_stepper`, `make_jax_symp_solver`, `make_jax_sympext_solver`).
- **Ensemble integration** (`HamSys.integrate_ensemble`): sequential, multi-threaded (`executor='thread'`), multi-process (`executor='process'` with `chunksize`), and fused `jax.vmap` batching.

---

## Quickstart

```python
import numpy as np
from pyhamsys import HamSys, Parameters, plot_phase_space

hs = HamSys(
    ndof=1,
    y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
    hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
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

---

## Documentation & Links
- **Documentation:** [Overview](https://github.com/cchandre/pyhamsys/blob/main/docs/index.md) · [User Guide](https://github.com/cchandre/pyhamsys/blob/main/docs/guide.md) · [Integrator Reference](https://github.com/cchandre/pyhamsys/blob/main/docs/integrators.md) · [API Reference](https://github.com/cchandre/pyhamsys/blob/main/docs/api.md)
- **Benchmarks:** [benchmark_integrators.py](https://github.com/cchandre/pyhamsys/blob/main/benchmarks/benchmark_integrators.py) · [benchmark_backends.py](https://github.com/cchandre/pyhamsys/blob/main/benchmarks/benchmark_backends.py)
- **Examples:** [Examples/](https://github.com/cchandre/pyhamsys/tree/main/Examples)
- **License:** [BSD-2-Clause](https://github.com/cchandre/pyhamsys/blob/main/LICENSE)
