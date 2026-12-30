# API Reference

Complete reference for all public classes, functions, and constants exported by `pyhamsys` (v1.0).

---

## Constants & Metadata

| Symbol | Value / Description |
|---|---|
| `__version__` | `"1.0"` |
| `__date__` | `"2026-12-30"` |
| `METHODS` | Explicit symplectic splitting solvers: `['Verlet', 'FR', 'Yos6', 'M2', 'M4', 'EFRL', 'PEFRL', 'VEFRL', 'BM4', 'BM6', 'RKN4b', 'RKN6b', 'RKN6a', 'ABA104', 'ABA864', 'ABA1064']` (plus dynamic `Yo#` for positive even `#`) |
| `IMPLICIT_METHODS` | Implicit Gauss–Legendre symplectic solvers: `['IM2', 'GL4', 'GL6']` |
| `IVP_METHODS` | SciPy adaptive IVP solvers: `['RK23', 'RK45', 'DOP853', 'Radau', 'BDF', 'LSODA']` |
| `ALL_METHODS` | `METHODS + IMPLICIT_METHODS + IVP_METHODS` |

---

## Core Classes

### `HamSys`

```python
class HamSys(
    ndof: float = 1,
    btype: str = 'pq',
    invariants: Mapping[str, Callable] | Sequence[Callable] | None = None,
    **kwargs: Callable | None,
)
```

Represents a Hamiltonian dynamical system.

- **Parameters**:
  - `ndof`: Positive integer or half-integer ($\ge 1$). A half-integer (e.g., `1.5`) marks explicit time dependence.
  - `btype`: Bracket coordinate type — `'pq'` (real canonical $(q, p)$) or `'psi'` (complex $\psi = (q + i p)/\sqrt{2}$). Other custom types are supported if `coupling` is provided for extended phase space.
  - `invariants`: Optional mapping `{name: fn(t, y)}` or sequence of callables tracked during `integrate`.
  - `**kwargs`: Optional callables attached as attributes (`y_dot`, `k_dot`, `hamiltonian`, `chi`, `chi_star`, `y_dot_lyap`, `chi_lyap`, `chi_lyap_star`, `coupling`).
- **Raises**: `ValueError` if `ndof < 1` or `2 * ndof` is not an integer.

#### `HamSys.set_separable_splitting`

```python
hs.set_separable_splitting(
    dT_dp: Callable,
    dV_dq: Callable,
    dV_dt: Callable | None = None,
    order: str = 'drift-kick',
) -> None
```

Configures `self.chi` and `self.chi_star` for $H(q, p, t) = T(p) + V(q, t)$ using `make_separable_chi`. When `dV_dt` is provided, `integrate(..., extension=False, check_energy=True)` automatically tracks $k(t)$.

#### `HamSys.compute_vector_field`

```python
hs.compute_vector_field(
    hamiltonian: Callable,
    output: bool = False,
    check_energy: bool = True,
    compute_jacobian: bool = False,
    vectorized: bool = False,
) -> None
```

Derives `hamiltonian`, `y_dot`, and (when time-dependent and `check_energy=True`) `k_dot` symbolically via SymPy.

- Supports `btype='pq'` (`hamiltonian(*q, *p, t)`) and `btype='psi'` (`hamiltonian(*psi, *psic, t)` via $-i\,\partial H/\partial\psi^*$).
- `vectorized=True`: compiles a 1-DOF symbolic Hamiltonian `(q, p, t)` or `(psi, psic, t)` into vectorized NumPy callables broadcast across multiple trajectories.
- `compute_jacobian=True`: also derives `self.y_dot_lyap` for `compute_lyapunov`.
- Automatically calls `set_separable_splitting` when a `'pq'` Hamiltonian is separable in $(q, p)$.

#### `HamSys.integrate`

```python
hs.integrate(
    z0: ArrayLike,
    t_eval: ArrayLike,
    params: Parameters,
    command: Callable | None = None,
    events: Callable | Sequence[Callable] | None = None,
    exact_t_eval: bool = False,
    store_trajectory: bool = True,
    **kwargs,
) -> OdeSolution
```

Integrates the Hamiltonian system from `t_eval[0]` to `t_eval[-1]` (forward or backward).

- `command(t, y)`: called at each step for symplectic solvers (ignored with warning for IVP solvers).
- `events`: scalar or 1-D vector-valued callable(s) `ev(t, y)` with optional `.terminal` (`bool | int`) and `.direction` (`-1 | 0 | 1`).
- `exact_t_eval`: when `True`, takes temporary fractional symplectic substeps to record exact non-uniform `t_eval` timestamps.
- `store_trajectory`: when `False`, runs in O(1)-memory streaming mode storing only `[t0, t_final]` while still running `command`, `events`, energy checks, and `invariants`.
- `**kwargs`: forwarded to `scipy.integrate.solve_ivp` (filtered via `clean_keywords`) when using `IVP_METHODS`.

#### `HamSys.integrate_ensemble`

```python
hs.integrate_ensemble(
    z0_list: Sequence[ArrayLike],
    t_eval: ArrayLike,
    params: Parameters,
    max_workers: int | None = None,
    executor: str = 'thread',
    events: Callable | Sequence[Callable] | None = None,
    exact_t_eval: bool = False,
    store_trajectory: bool = True,
    **kwargs,
) -> list[OdeSolution]
```

Integrates a batch of initial conditions sequentially (`max_workers=1`) or concurrently (`executor='thread'` or `'process'`).

#### `HamSys.compute_lyapunov`

```python
hs.compute_lyapunov(
    tf: float,
    z0: ArrayLike,
    reortho_dt: float,
    params: Parameters,
    coupled: bool = False,
    **kwargs,
) -> np.ndarray
```

Computes Lyapunov exponents via periodic QR re-orthonormalization over `n_steps = floor(tf / reortho_dt + 1e-12)` intervals, normalized by actual elapsed time `t = n_steps * reortho_dt`.

- `coupled=False`: `n = len(z0) // 2` uncoupled 1-DOF trajectories, returning shape `(2, n)` sorted ascending along `axis=0`.
- `coupled=True`: one coupled $d$-dimensional trajectory (`d = len(z0)`), returning shape `(d,)` sorted ascending.

#### `HamSys.save_data`

```python
hs.save_data(
    params: Parameters | None = None,
    filename: str = 'hamsys',
    author: str = '',
    fmt: str | None = None,
    **results,
) -> Path
```

Writes timestamped `metadata`, `params`, and `results` to a `.mat` or `.npz` file (inferred from `filename` extension if `fmt` is `None`; defaults to `'mat'`) and returns the saved `Path`.

---

### `Parameters`

```python
@dataclass
class Parameters:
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
    backend: str = 'numpy'   # 'numpy', 'numba', 'jax', or 'cupy'
```

Integration configuration dataclass. Exposes a per-instance `logger` attribute (excluded from `dataclasses.asdict`) backed by the standard `"pyhamsys"` package logger.

---

### `OdeSolution`

Subclass of `scipy.optimize.OptimizeResult` with compact `summary()` and `__str__()` formatting.

Common attributes:
- `t`: 1-D `float64` array of evaluation times.
- `y`: trajectory array of shape `(state_dim, n_points)`.
- `step`: adjusted integration step size (negative for backward integration).
- `solver`: solver name string (set by `HamSys.integrate`).
- `cpu_time`, `wall_time`: elapsed CPU and wall-clock durations in seconds.
- `k`: auxiliary energy variable trajectory (when `check_energy=True` and time-dependent).
- `err`: maximum absolute energy drift (when `check_energy=True`).
- `invariants_err`: `dict[str, float]` of maximum drifts (when `hs.invariants` is non-empty).
- `projection`, `proj_dist`: active projection mode (`'none'`, `'midpoint'`, `'symmetric'`) and maximum copy distance (extended phase space only).
- `t_events`, `y_events`: event times and states (when `events` is provided).

---

## Integrators & Splitting Builders

### `SymplecticIntegrator`

```python
class SymplecticIntegrator(
    name: str,
    step: float,
    processor: Callable | None = None,
    processor_inv: Callable | None = None,
)
```

- `SymplecticIntegrator.from_coefficients(alpha_s, step=1.0, name='custom', processor=None, processor_inv=None, validate_sum=True) -> SymplecticIntegrator`
- `integrator.with_step(step: float) -> SymplecticIntegrator`

### `ImplicitSymplecticIntegrator`

```python
class ImplicitSymplecticIntegrator(
    name: str,       # 'IM2', 'GL4', or 'GL6'
    step: float,
    tol: float = 1e-12,
    max_iter: int = 50,
)
```

- `integrator.with_step(step: float) -> ImplicitSymplecticIntegrator`

### Splitting & Acceleration Helpers

- `BACKENDS`: `('numpy', 'numba', 'jax', 'cupy')`
- `available_backends() -> dict[str, bool]`
- `make_separable_chi(dT_dp, dV_dq, dV_dt=None, order='drift-kick') -> tuple[Callable, Callable]`
- `make_verlet_corrector(dT_dp, dV_dq) -> tuple[Callable, Callable]`
- `make_numba_symplectic_stepper(integrator, chi_njit, chi_star_njit) -> Callable`
- `make_numba_separable_stepper(integrator, dT_dp, dV_dq, dV_dt=None, order='drift-kick') -> Callable`
- `make_numba_sympext_stepper(integrator, y_dot, m, k_dot=None, yk_dot=None, ...) -> Callable`
- `make_jax_symp_solver(integrator, chi, chi_star, eval_indices, nstep, store_trajectory=True) -> Callable`
- `make_jax_sympext_solver(integrator, hs, m, eval_indices, nstep, ...) -> Callable`
- `chi_potential(h, t, x, p, k=None, dvdx=None, dvdt=None)`
- `chi_potential_star(h, t, x, p, k=None, dvdx=None, dvdt=None)`

---

## Standalone Solver Functions

- `adjust_step(t_span: tuple, step: float, t_eval: ArrayLike | None = None) -> tuple[int, float]`
- `solve_ivp_symp(chi, chi_star, t_span, y0, t_eval=None, params=None, command=None, events=None, exact_t_eval=False, store_trajectory=True) -> OdeSolution`
- `solve_ivp_sympext(hs, t_span, y0, params, t_eval=None, command=None, events=None, exact_t_eval=False, store_trajectory=True) -> OdeSolution`
- `solve_ivp_symp_implicit(y_dot, t_span, y0, params, t_eval=None, command=None, events=None, exact_t_eval=False, store_trajectory=True) -> OdeSolution`

---

## Diagnostics, Utilities, Plotting & Backend

### Diagnostics ([diagnostics.py](file:///Users/c.chandre/Documents/GitHub/pyhamsys/src/pyhamsys/diagnostics.py))
- `check_symplecticity(step_map, t, y, h, btype='pq', eps=1e-7) -> float`: computes $\max |M^T J M - J|$ via centered finite differences.
- `estimate_order(error_fn, steps) -> tuple[NDArray[np.float64], float]`: returns pairwise log-log convergence slopes and their mean.

### Utilities ([utils.py](file:///Users/c.chandre/Documents/GitHub/pyhamsys/src/pyhamsys/utils.py))
- `compute_msd(sol, plot_data=False, output_r2=False)`: FFT-accelerated $O(n_t \log n_t)$ mean-squared displacement with linear diffusion and power-law $(a t)^b$ fits.
- `antiderivative(vec, N=None, axis=-1) -> NDArray[np.float64]`: spectral periodic antiderivative on $[0, 2\pi)$ for arbitrary even or odd array lengths.
- `cart2sph(state, dim=2) -> NDArray[np.float64]`: canonical 2-D/3-D Cartesian-to-spherical transformation (with singularity warnings at $r = 0$ or polar axis).
- `sph2cart(state, dim=2) -> NDArray[np.float64]`: inverse canonical 2-D/3-D spherical-to-Cartesian transformation.
- `rotating(state, angle, type='cartesian', dim=2) -> NDArray[np.float64]`: canonical rotation around the $z$-axis in Cartesian or spherical coordinates.
- `field_envelope(t, te_au, envelope='sinus') -> float | NDArray[np.float64]`: pulse envelopes (`'sinus'`, `'trapez'`, `'const'`).
- `padwrap(vec)`, `make_array(data, shape, squeeze=True)`, `get_last_elements(a, axis=0)`, `format_duration(seconds)`.

### Visualization ([plotting.py](file:///Users/c.chandre/Documents/GitHub/pyhamsys/src/pyhamsys/plotting.py))
- `plot_phase_space(sol, dof=None, mod=None, ax=None, show=False, **kwargs) -> (fig, ax)`
- `plot_energy_error(sol, hs, ax=None, log=True, show=False, **kwargs) -> (fig, ax)`
- `plot_invariants(sol, hs, ax=None, log=True, show=False, **kwargs) -> (fig, ax)`
- `plot_wavefunction(sol, xgrid, mode='heatmap', snapshots=None, ax=None, show=False, **kwargs) -> (fig, ax)`

### Backend ([backend.py](file:///Users/c.chandre/Documents/GitHub/pyhamsys/src/pyhamsys/backend.py))
- `get_array_module(arr=None, backend=None) -> ModuleType`: resolves NumPy, CuPy, JAX, or Array API namespace.
- `to_numpy(arr) -> np.ndarray`: transfers device/array-like objects to host NumPy arrays.
