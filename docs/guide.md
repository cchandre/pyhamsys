# User Guide & Worked Tutorials

This guide covers every major workflow in `pyhamsys` with complete, runnable examples.

---

## 1. Symbolic Vector-Field Derivation (`compute_vector_field`)

### Real Canonical Systems (`btype='pq'`)

For `ndof = n` (autonomous) or `ndof = n + 0.5` (time-dependent), supply a SymPy Hamiltonian `H(q0, ..., q_{n-1}, p0, ..., p_{n-1}, t)`:

```python
import numpy as np
import sympy as sp
from pyhamsys import HamSys, Parameters

hs = HamSys(ndof=1.5)
hs.compute_vector_field(
    lambda q, p, t: p ** 2 / 2 - sp.cos(q - t),
    output=True,         # prints derived y_dot and k_dot
    check_energy=True,   # automatically derives k_dot = -dH/dt (default: True)
)
```

`compute_vector_field` automatically:
1. Assigns `hs.hamiltonian(t, y)` (returning a Python scalar).
2. Assigns `hs.y_dot(t, y)` (returning a 1-D `float64` array of length `2 * ndof`).
3. Assigns `hs.k_dot(t, y)` when `hs._time_dependent` and `check_energy=True`.
4. **Auto-detects separability** ($\partial^2 H / (\partial q \partial p) = 0$ and $\partial^2 H / (\partial p \partial t) = 0$) and configures `hs.chi` and `hs.chi_star` so you can immediately use `extension=False`!
5. Optionally derives the symbolic Jacobian and `hs.y_dot_lyap` when `compute_jacobian=True`.

### Vectorized Multi-Trajectory Compilation (`vectorized=True`)

When integrating $N$ independent 1-DOF trajectories simultaneously, pass `vectorized=True` so SymPy only differentiates a single 1-DOF Hamiltonian `(q, p, t)` and compiles vectorized NumPy array callables:

```python
epsilon = 0.027
N = 50
hs = HamSys(ndof=N + 0.5)
hs.compute_vector_field(
    lambda q, p, t: p ** 2 / 2 + epsilon * (sp.cos(q - t) + sp.cos(q)),
    vectorized=True,
)
```

### Complex Wave Systems (`btype='psi'`)

For complex Hamiltonians $H(\psi, \psi^*, t)$, pass `btype='psi'` and `hamiltonian(*psi, *psic, t)` (or `hamiltonian(psi, psic, t)` with `vectorized=True`):

```python
hs = HamSys(ndof=1, btype="psi")
hs.compute_vector_field(lambda psi, psic, t: 1.5 * psi * psic)
sol = hs.integrate(
    np.array([1.0 + 0.0j]),
    np.linspace(0.0, 2.0, 41),
    Parameters(step=0.05, solver="GL4", tol=1e-13, check_energy=True),
)
```

---

## 2. Backward Integration, `exact_t_eval`, Streaming & Progress

### Backward Integration (`tf < t0`)

Pass strictly decreasing `t_eval` (or `(t0, tf)` with `t0 > tf`) to integrate backward in time—ideal for stable/unstable manifolds and time-reversibility checks:

```python
sol_fwd = hs.integrate(y0, np.linspace(0.0, 10.0, 101), params)
sol_bwd = hs.integrate(sol_fwd.y[:, -1], np.linspace(10.0, 0.0, 101), params)
print("Reversibility error:", np.linalg.norm(sol_bwd.y[:, -1] - y0))
```

### Exact Timestamps on Non-Uniform `t_eval` (`exact_t_eval=True`)

By default, fixed-step symplectic solvers snap non-uniform `t_eval` points to the nearest uniform grid step (up to `step_/2` away). Passing `exact_t_eval=True` takes a temporary fractional symplectic step to hit each requested `t_eval` point **exactly**, without perturbing the uniform main trajectory:

```python
t_nonunif = np.array([0.0, 0.123456, 0.789012, 2.5])
sol = hs.integrate(y0, t_nonunif, params, exact_t_eval=True)
assert np.allclose(sol.t, t_nonunif)
```

### Memory-Bounded Streaming Mode (`store_trajectory=False`)

For million-step simulations where you only need Poincaré crossings (`events`), `command` callbacks, or final state + maximum energy/invariant drift:

```python
sol = hs.integrate(
    y0,
    np.linspace(0.0, 10_000.0, 2),
    Parameters(step=0.05, solver="BM4", check_energy=True, progress=True),
    events=section_event,
    store_trajectory=False,
)
# sol.y has shape (state_dim, 2) [initial, final]; sol.err and sol.invariants_err track the full run!
```

---

## 3. Event Detection & Poincaré Sections (`events`)

All solvers (`solve_ivp_symp`, `solve_ivp_sympext`, `solve_ivp_symp_implicit`, and `IVP_METHODS`) support SciPy-style event functions `event(t, y) -> float` with optional `.direction` (`-1`, `0`, `+1`) and `.terminal` (`bool` or `int` count) attributes. Symplectic solvers refine every zero-crossing with Brent's method using exact fractional symplectic substeps, and process multiple terminal events in strict chronological order.

### Scalar Event (Hénon–Heiles Poincaré Section)

```python
import numpy as np
from pyhamsys import HamSys, Parameters

def y_dot(t, y):
    q1, q2, p1, p2 = y
    return np.array([p1, p2, -q1 - 2 * q1 * q2, -q2 - q1 ** 2 + q2 ** 2])

def hamiltonian(t, y):
    q1, q2, p1, p2 = y
    return 0.5 * (p1 ** 2 + p2 ** 2 + q1 ** 2 + q2 ** 2) + q1 ** 2 * q2 - q2 ** 3 / 3.0

def section_q1_zero(t, y):
    return y[0]
section_q1_zero.direction = 1  # record q1 = 0 crossings with p1 > 0

hs = HamSys(ndof=2, y_dot=y_dot, hamiltonian=hamiltonian)
sol = hs.integrate(
    np.array([0.0, 0.1, 0.3, 0.1]),
    np.linspace(0.0, 200.0, 201),
    Parameters(step=0.05, solver="GL6", tol=1e-12, check_energy=True),
    events=section_q1_zero,
    store_trajectory=False,
)
# Crossings: sol.t_events[0] (1-D) and sol.y_events[0] (n_crossings, 4)
```

### Vectorized Per-Trajectory Events

An event callable may also return a **1-D array** of length $K$ (e.g., `y[:N]` for $N$ trajectories packed into one state vector). Each component $k \in \{0, \dots, K-1\}$ is tracked and Brent-refined independently:

```python
def all_q_zero(t, y):
    return y[:N]  # shape (N,)
all_q_zero.direction = -1

sol = hs.integrate(y0, t_eval, params, events=all_q_zero)
# sol.t_events[0] is a list of N 1-D arrays; sol.y_events[0] is a list of N 2-D arrays
```

---

## 4. General Invariant Monitoring (`invariants`)

Pass any dict or list of conserved quantities `(t, y) -> float | ndarray` to `HamSys`:

```python
hs = HamSys(
    ndof=2,
    y_dot=lambda t, y: np.array([y[2], y[3], -y[0], -y[1]]),
    hamiltonian=lambda t, y: 0.5 * float(np.sum(y ** 2)),
    invariants={
        "Lz": lambda t, y: float(y[0] * y[3] - y[1] * y[2]),
    },
)
sol = hs.integrate(y0, t_eval, Parameters(step=0.05, solver="GL4", tol=1e-13, check_energy=True))
print(sol.invariants_err)  # {'Lz': 4.44e-16}
```

---

## 5. Parallel Ensemble Integration (`integrate_ensemble`)

```python
ics = [np.array([q0, 0.0]) for q0 in np.linspace(0.2, 2.8, 16)]
sols = hs.integrate_ensemble(
    ics,
    np.linspace(0.0, 20.0, 201),
    Parameters(step=0.05, solver="BM4", check_energy=True, progress=True),
    max_workers=4,
    executor="thread",  # or 'process' for CPU-bound Python functions
)
```

---

## 6. Lyapunov Spectrum (`compute_lyapunov`)

`HamSys.compute_lyapunov` uses periodic QR re-orthonormalization and supports two layouts:

1. **Uncoupled 1-DOF ensemble (`coupled=False`, default)**: `z0` has shape `(2n,)` representing `n` independent 1-DOF trajectories with $2 \times 2$ tangent blocks; returns sorted exponents of shape `(2, n)` (ascending along `axis=0`).
2. **Coupled multi-DOF system (`coupled=True`)**: `z0` has shape `(d,)` representing one coupled $d$-dimensional state with a $d \times d$ tangent matrix (`z` has length $d + d^2$); returns sorted exponents of shape `(d,)`.

```python
# Coupled 2-DOF system with symbolic Jacobian derivation
hs = HamSys(ndof=2)
hs.compute_vector_field(
    lambda q1, q2, p1, p2, t: 0.5 * (p1**2 + p2**2 + q1**2 + q2**2) + q1**2 * q2 - q2**3 / 3,
    compute_jacobian=True,
)
spectrum = hs.compute_lyapunov(
    tf=200.0,
    z0=np.array([0.0, 0.1, 0.3, 0.1]),
    reortho_dt=1.0,
    params=Parameters(solver="DOP853", tol=1e-10, progress=True),
    coupled=True,
)
print("Lyapunov spectrum:", spectrum)  # sums to ~0 for Hamiltonian systems
```

To use a symplectic solver for the variational equations, supply `hs.chi_lyap` and `hs.chi_lyap_star` and set `params.solver` to any explicit splitting method.

---

## 7. Diagnostics, Visualization, Data Export & Array Backends

### Symplecticity & Convergence Diagnostics

```python
from pyhamsys import SymplecticIntegrator, check_symplecticity, estimate_order

integ = SymplecticIntegrator("BM4", 0.1)
err_symp = check_symplecticity(
    lambda h, t, y: integ._integrate_onestep(t, y, hs.chi, hs.chi_star)[1],
    t=0.0, y=[1.2, 0.7], h=0.1,
)
orders, mean_order = estimate_order(
    lambda h: hs.integrate(y0, [0.0, 2.0], Parameters(step=h, solver="BM4", check_energy=True, display=False)).err,
    steps=[0.4, 0.2, 0.1],
)
```

### Plotting Helpers

```python
from pyhamsys import plot_phase_space, plot_energy_error, plot_invariants, plot_wavefunction

plot_phase_space(sol, mod=2 * np.pi, show=True)
plot_energy_error(sol, hs, log=True, show=True)
plot_invariants(sol, hs, log=True, show=True)
plot_wavefunction(sol_psi, xgrid, mode="heatmap", show=True)  # or mode="snapshots"
```

### Saving Results (`.mat` and `.npz`)

```python
hs.save_data(params=params, filename="run_results.npz", t=sol.t, y=sol.y, err=sol.err)
hs.save_data(params=params, filename="run_results.mat", t=sol.t, y=sol.y, err=sol.err)
```

### Array API / GPU Backends (`NumPy`, `CuPy`, `JAX`)

Explicit solvers (`solve_ivp_symp` and `solve_ivp_sympext`) support optional compiled, multi-core, and GPU execution via `Parameters(backend=...)` and `HamSys.integrate_ensemble(...)`:

```python
from pyhamsys import HamSys, Parameters, available_backends

print(available_backends())
# {'numpy': True, 'numba': ..., 'jax': ..., 'cupy': ...}

# 1. Numba @njit compiled inner loop (50-200x faster for long low-DOF runs)
params_nb = Parameters(step=0.05, solver='BM4', backend='numba', display=False)
sol_nb = hs.integrate(y0, t_eval, params_nb)

# 2. JAX jit + lax.scan (and fused jax.vmap across ensembles on CPU/GPU/TPU)
params_jax = Parameters(step=0.05, solver='BM4', backend='jax', display=False)
sol_jax = hs.integrate(y0, t_eval, params_jax)
sols_vmap = hs.integrate_ensemble(ics, t_eval, params_jax)

# 3. CuPy GPU execution (moves y0 to GPU automatically)
params_gpu = Parameters(step=0.05, solver='BM4', backend='cupy', display=False)
sol_gpu = hs.integrate(y0, t_eval, params_gpu)

# 4. Multi-core CPU process pool (use top-level picklable callbacks)
sols_mp = hs.integrate_ensemble(
    ics, t_eval, Parameters(step=0.05, solver='BM4', display=False),
    executor='process', max_workers=4, chunksize=4,
)
```

For fine-grained control, you can also compile standalone steppers and scanners directly with `make_numba_separable_stepper`, `make_numba_sympext_stepper`, `make_jax_symp_solver`, and `make_jax_sympext_solver`. For non-autonomous systems with `check_energy=True`, supplying an optional combined `yk_dot(t, y) -> (dy, dk)` avoids recomputing shared expressions between `y_dot` and `k_dot`.
