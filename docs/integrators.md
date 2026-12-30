# Symplectic Integrators Manual

pyHamSys implements four families of ODE solvers tailored to Hamiltonian dynamics:

1. **Explicit symplectic splitting integrators** (`METHODS` + `Yo#`) via `solve_ivp_symp`
2. **Extended phase-space explicit symplectic integrators** via `solve_ivp_sympext` (`extension=True`)
3. **Implicit Gauss–Legendre symplectic Runge–Kutta integrators** (`IMPLICIT_METHODS`: `IM2`, `GL4`, `GL6`) via `solve_ivp_symp_implicit`
4. **Classical adaptive IVP solvers** (`IVP_METHODS`) wrapping `scipy.integrate.solve_ivp`

---

## Which Integrator Should I Choose?

| System Structure | Recommended Method | Configuration |
|---|---|---|
| Separable $H = T(p) + V(q, t)$ | `BM4` (order 4) or `RKN6a` (order 6) | `hs.set_separable_splitting(...)`, `extension=False` |
| Near-integrable $H = A + \varepsilon B$ ($\varepsilon \ll 1$) | `ABA864`, `ABA1064`, or processed `Verlet` | `chi` applies $A$ first then $B$; or `make_verlet_corrector` |
| Non-separable $H(q, p, t)$ (explicit) | `BM4` / `BM6` with `extension=True` | `projection='symmetric'` (highest accuracy), `'midpoint'` (fast), or `omega=...` (Tao's restraint) |
| Non-separable / stiff / exact quadratic invariants | `GL4`, `GL6`, or `IM2` | `solver='GL6'`, `tol=1e-12` (no phase-space doubling) |
| Adaptive step size / quick exploration | `DOP853` or `RK45` | `solver='DOP853'`, `tol=1e-10` |

---

## 1. Explicit Splitting Integrators (`METHODS`)

### Operator Ordering Convention

A splitting integrator composes a basic first-order step $\chi(h, t, y)$ and its adjoint $\chi^*(h, t, y) = \chi(-h, \cdot)^{-1}$ symmetrically:

$$\Psi_h = \chi^*(\alpha_0 h) \circ \chi(\alpha_1 h) \circ \cdots \circ \chi^*(\alpha_1 h) \circ \chi(\alpha_0 h)$$

Because $\chi(\alpha_0 h)$ is applied **first** and $\chi^*(\alpha_0 h)$ is applied **last**, the sub-flow applied **first inside `chi`** becomes the outermost operator in the palindromic splitting:

- Under **state-map composition** $\chi(h, t, y) = \exp(h X_2)\exp(h X_1)y$:
  - $X_1$ is applied **first** to `y`, then $X_2$ is applied **second**.
  - `chi_star(h, t, y)` applies $X_2$ **first**, then $X_1$ **second**.
- For **non-autonomous** systems, `SymplecticIntegrator._integrate_onestep` calls:
  - `chi(h, t + h, y)` (time already advanced to end of substep `t + h`)
  - `chi_star(h, t, y)` (time at start of substep `t`, then advanced `t += h` afterward)

### Complete Pre-Defined Explicit Method Catalog

| Solver | Order | Half-stages (`len(alpha_s)`) | Target System | Required `chi` Order | Reference |
|---|---:|---:|---|---|---|
| `Verlet` | 2 | 1 | All-purpose | Any | Störmer–Verlet / Strang |
| `M2` | 2 | 2 | All-purpose | Any | McLachlan (1995) |
| `FR` | 4 | 3 | All-purpose | Any | Forest & Ruth (1990) |
| `Yo#` | even `# >= 2` | $3^{\#/2 - 1}$ | All-purpose | Any | Yoshida (1990) |
| `Yos6` | 6 | 7 | All-purpose | Any | Yoshida (1990), Table 1 Sol. A |
| `M4` | 4 | 5 | All-purpose | Any | McLachlan (1995) |
| `EFRL` | 4 | 4 | $H = A + B$ | Any | Omelyan et al. (2002) |
| `PEFRL` | 4 | 4 | $H = A(p) + B(q)$ | $A$ first, then $B$ (`exp(h X_B) exp(h X_A)`) | Omelyan et al. (2002) |
| `VEFRL` | 4 | 4 | $H = A(p) + B(q)$ | $B$ first, then $A$ (`exp(h X_A) exp(h X_B)`) | Omelyan et al. (2002) |
| `BM4` | 4 | 6 | All-purpose ($S_6$) | Any | Blanes & Moan (2002) |
| `BM6` | 6 | 10 | All-purpose ($S_{10}$) | Any | Blanes & Moan (2002) |
| `RKN4b` | 4 | 6 | $H = A(p) + B(q)$ ($\text{SRKN}_6^b$) | $B$ first, then $A$ (`exp(h X_A) exp(h X_B)`) | Blanes & Moan (2002) |
| `RKN6b` | 6 | 11 | $H = A(p) + B(q)$ ($\text{SRKN}_{11}^b$) | $B$ first, then $A$ (`exp(h X_A) exp(h X_B)`) | Blanes & Moan (2002) |
| `RKN6a` | 6 | 14 | $H = A(p) + B(q)$ ($\text{SRKN}_{14}^a$) | $A$ first, then $B$ (`exp(h X_B) exp(h X_A)`) | Blanes & Moan (2002) |
| `ABA104` | $(10, 4)$ | 7 | $H = A + \varepsilon B$ | $A$ first, then $B$ (`exp(h X_B) exp(h X_A)`) | Blanes et al. (2013) |
| `ABA864` | $(8, 6, 4)$ | 7 | $H = A + \varepsilon B$ | $A$ first, then $B$ (`exp(h X_B) exp(h X_A)`) | Blanes et al. (2013) |
| `ABA1064` | $(10, 6, 4)$ | 8 | $H = A + \varepsilon B$ | $A$ first, then $B$ (`exp(h X_B) exp(h X_A)`) | Blanes et al. (2013) |

### Separable Splitting Helpers

For any separable Hamiltonian $H(q, p, t) = T(p) + V(q, t)$, use `hs.set_separable_splitting` or `make_separable_chi` instead of writing `chi`/`chi_star` by hand:

```python
hs = HamSys(
    ndof=1.5,
    hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0] - t)),
)
hs.set_separable_splitting(
    dT_dp=lambda p: p,
    dV_dq=lambda t, q: np.sin(q - t),
    dV_dt=lambda t, q: -np.sin(q - t),
    order="drift-kick",  # 'drift-kick' for BM4/PEFRL/RKN6a/ABA*; 'kick-drift' for VEFRL/RKN4b/RKN6b
)
sol = hs.integrate(
    np.array([1.2, 0.7]),
    np.linspace(0, 20, 201),
    Parameters(step=0.05, solver="RKN6a", extension=False, check_energy=True),
)
```

When `dV_dt` is supplied and `check_energy=True`, `HamSys.integrate` automatically appends $k(t_0) = 0$, integrates $\dot{k} = -\partial V / \partial t$, splits `sol.k`, and computes `sol.err`.

### Custom Splitting Coefficients & Processed Correctors

You can define custom symmetric splitting coefficients via `SymplecticIntegrator.from_coefficients(alpha_s, step)` (where `sum(alpha_s) == 0.5`) and pass the integrator object directly as `Parameters(solver=...)`:

```python
from pyhamsys import SymplecticIntegrator, make_verlet_corrector, Parameters

# Time-symmetric Wisdom-Holman corrector for near-integrable Verlet:
# Reduces O(eps * h^2) error to O(eps * h^4 + eps^2 * h^2) at Verlet runtime cost!
proc, proc_inv = make_verlet_corrector(dT_dp=lambda p: p, dV_dq=lambda t, q: eps * np.sin(q))
processed_verlet = SymplecticIntegrator("Verlet", step=0.1, processor=proc, processor_inv=proc_inv)

sol = hs.integrate(y0, t_eval, Parameters(step=0.1, solver=processed_verlet, check_energy=True))
```

For million-step low-DOF integrations where Python loop overhead dominates, compile the tight loop with Numba:

```python
from numba import njit
from pyhamsys import SymplecticIntegrator, make_numba_symplectic_stepper

@njit
def chi(h, t, y):
    q = y[0] + h * y[1]
    p = y[1] - h * np.sin(q)
    return np.array([q, p])

@njit
def chi_star(h, t, y):
    p = y[1] - h * np.sin(y[0])
    q = y[0] + h * p
    return np.array([q, p])

stepper = make_numba_symplectic_stepper(SymplecticIntegrator("BM4", 0.05), chi, chi_star)
y_final = stepper(0.0, np.array([1.2, 0.7]), 1_000_000)
```

---

## 2. Extended Phase-Space Symplectic Integrators (`extension=True`)

For **non-separable** Hamiltonians $H(t, q, p)$ where no explicit splitting exists, `solve_ivp_sympext` doubles the phase space to two copies $(y_1, y_2)$ with cross-symplectic form $dq_1 \wedge dp_2 + dq_2 \wedge dp_1$:

$$\bar{H}(t, k, y_1, y_2) = H(t, y_1) + H(t, y_2) + 2k + \frac{\omega}{2}\|y_1 - y_2\|^2$$

Three strategies keep the two copies synchronized on the physical diagonal $y_1 = y_2$:

| Mode | Parameters | Description |
|---|---|---|
| **Midpoint projection** (default) | `projection='midpoint'` (or `projection=None, omega=None`) | Averages $(y_1 + y_2)/2$ after each step (Pihajoki 2015). Very fast and robust. |
| **Symmetric projection** | `projection='symmetric', tol=1e-10, max_iter=100` | Solves $y_1 - y_2 + 2\mu = 0$ via fixed-point + Broyden fallback so the projected map remains time-reversible (Jayawardana & Ohsawa 2023). Works for both `'pq'` and complex `'psi'`. |
| **Restraint coupling** | `omega=20.0, projection=None` | Uses exact analytic harmonic coupling rotation with frequency $2\omega$ (Tao 2016). No projection needed; optionally add `diss > 0` for mild copy-difference damping. |

All coupling trigonometric/exponential factors and dissipation weights are precomputed once per unique stage step size, and stage updates reuse in-place scratch buffers for speed.

For non-canonical brackets (`btype` other than `'pq'` or `'psi'`), provide a custom `hs.coupling(h, y_ext, omega) -> y_ext` attribute.

---

## 3. Implicit Gauss–Legendre Symplectic Integrators (`IMPLICIT_METHODS`)

| Solver | Stages | Order | Properties |
|---|---:|---:|---|
| `IM2` | 1 | 2 | Implicit Midpoint; A-stable, symmetric, symplectic |
| `GL4` | 2 | 4 | 2-stage Gauss–Legendre collocation; A-stable, symmetric, symplectic |
| `GL6` | 3 | 6 | 3-stage Gauss–Legendre collocation; A-stable, symmetric, symplectic |

Key properties:
- **No phase-space doubling** — requires only `y_dot` (and `k_dot` if `check_energy=True` on a time-dependent system).
- **Exact conservation of all quadratic invariants** (such as harmonic oscillator energy, angular momentum $L_z = x p_y - y p_x$, or quantum probability norm $\|\psi\|^2$) to `tol` / machine precision.
- **Three-tier nonlinear solver**: fast fixed-point iteration first, automatically switching to simplified Newton with a single LU factorization of $I - h(A \otimes J)$ for stiff steps, with a final `scipy.optimize.root` fallback.

```python
sol = hs.integrate(
    y0,
    t_eval,
    Parameters(step=0.05, solver="GL6", tol=1e-13, check_energy=True),
)
```

---

## 4. Classical Adaptive IVP Solvers (`IVP_METHODS`)

Any SciPy `solve_ivp` method (`'RK23'`, `'RK45'`, `'DOP853'`, `'Radau'`, `'BDF'`, `'LSODA'`) can be used through the same `HamSys.integrate` interface. Extra SciPy keyword arguments (such as `dense_output=True`, `jac=...`, `first_step=...`) are validated via `clean_keywords` and forwarded automatically.
