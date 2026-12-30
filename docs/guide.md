# User Guide & Tutorials

## Integrator Selection Guide

1. **Separable Hamiltonians** $H(q, p, t) = T(p) + V(q, t)$:
   Use `hs.set_separable_splitting(dT_dp, dV_dq, dV_dt=...)` with `extension=False` and `BM4`, `BM6`, or `RKN6a`.
2. **Near-Integrable Hamiltonians** $H = A + \varepsilon B$:
   Use `ABA864` / `ABA1064` (with `A` applied first in `chi`), or `Verlet` with `make_verlet_corrector`.
3. **Non-Separable Hamiltonians** (explicit):
   Use `extension=True` with `BM4` and `projection='symmetric'` (highest accuracy), `projection='midpoint'` (default), or Tao's `omega` restraint.
4. **Stiff or Quadratic-Invariant Systems**:
   Use implicit Gauss–Legendre collocation (`IM2`, `GL4`, `GL6`), which is A-stable and preserves quadratic invariants (e.g., $|\psi|^2$ norm) to machine precision without doubling phase space.

---

## Tutorial 1: Poincaré Section via `events` (2-DOF Hénon–Heiles)

```python
import numpy as np
from pyhamsys import HamSys, Parameters, plot_phase_space

def y_dot(t, y):
    q1, q2, p1, p2 = y
    return np.array([p1, p2, -q1 - 2 * q1 * q2, -q2 - q1**2 + q2**2])

def hamiltonian(t, y):
    q1, q2, p1, p2 = y
    return 0.5 * (p1**2 + p2**2 + q1**2 + q2**2) + q1**2 * q2 - q2**3 / 3

def section_q1_zero(t, y):
    return y[0]
section_q1_zero.direction = 1  # p1 > 0 crossing

hs = HamSys(ndof=2, y_dot=y_dot, hamiltonian=hamiltonian)
sol = hs.integrate(
    np.array([0.0, 0.1, 0.3, 0.1]),
    np.linspace(0, 500, 1001),
    Parameters(step=0.05, solver="GL6", tol=1e-12, check_energy=True),
    events=section_q1_zero,
    store_trajectory=False,
)
print(sol)
```

## Tutorial 2: Parallel Ensemble Integration

```python
ics = [np.array([q0, 0.0]) for q0 in np.linspace(0.2, 2.8, 12)]
sols = hs.integrate_ensemble(ics, np.linspace(0, 20, 201), Parameters(step=0.05, solver="BM4", progress=True))
plot_phase_space(sols, show=True)
```

## Tutorial 3: Complex Quantum Dynamics (`btype='psi'`)

```python
import sympy as sp
from pyhamsys import HamSys, Parameters, plot_wavefunction

hs = HamSys(ndof=1, btype="psi", invariants={"norm": lambda t, psi: float(np.sum(np.abs(psi)**2))})
hs.compute_vector_field(lambda psi, psic, t: 1.5 * psi * psic)
sol = hs.integrate(np.array([1.0 + 0.0j]), np.linspace(0, 10, 201), Parameters(step=0.05, solver="GL4", check_energy=True))
print(sol)
```
