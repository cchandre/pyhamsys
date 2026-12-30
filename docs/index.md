# pyHamSys Documentation

**pyHamSys** (*Python Hamiltonian Systems*, v1.0) is an open-source Python library for modeling, analyzing, and numerically integrating autonomous and non-autonomous Hamiltonian systems with structure-preserving geometric integrators.

---

## Documentation Map

| Guide | Contents |
|---|---|
| **[Overview & Foundations](index.md)** | Mathematical conventions (`pq`, `psi`, extended $`(t, k)`$), installation, quickstart |
| **[Symplectic Integrators](integrators.md)** | Complete method catalog, operator ordering, separable splittings, extended phase space, Gauss–Legendre (`IM2`/`GL4`/`GL6`), correctors, and selection guide |
| **[User Guide & Tutorials](guide.md)** | Symbolic derivation, events & Poincaré sections, backward integration, streaming, Lyapunov spectra, ensembles, plotting, diagnostics, and 5 worked tutorials |
| **[API Reference](api.md)** | Exact signatures, parameter tables, return attributes, and exceptions for every public class and function |

---

## Mathematical Conventions

### 1. Real Canonical Coordinates (`btype='pq'`)

For an $n$-degree-of-freedom Hamiltonian $H(t, q, p)$ with state vector $y = (q_1, \dots, q_n, p_1, \dots, p_n) \in \mathbb{R}^{2n}$, Hamilton's equations are:

$$\dot{q} = \frac{\partial H}{\partial p}, \qquad \dot{p} = -\frac{\partial H}{\partial q}$$

The state vector `y` is a 1-D array of shape `(2 * ndof,)` where `q, p = np.split(y, 2)`.

### 2. Complex Canonical Coordinates (`btype='psi'`)

For complex wave variables $\psi = (q + i p)/\sqrt{2} \in \mathbb{C}^n$ (e.g., discrete Schrödinger or Gross–Pitaevskii equations), the canonical Poisson bracket yields the Wirtinger equation of motion:

$$\dot{\psi} = -i \frac{\partial H}{\partial \psi^*}$$

Here `y` is a 1-D complex array of shape `(ndof,)`.

### 3. Non-Autonomous Systems & Energy Conservation

When $H(t, y)$ depends explicitly on time, pass a **half-integer** `ndof = n + 0.5` to `HamSys`. pyHamSys automatically extends the system with a conjugate variable $k$ to time $t$:

$$\dot{t} = 1, \qquad \dot{k} = -\frac{\partial H}{\partial t}, \qquad k(t_0) = 0$$

The autonomous extended Hamiltonian $\tilde{H}(t, k, y) = H(t, y) + k$ is conserved along exact trajectories. Enabling `Parameters(check_energy=True)` integrates $k(t)$ and reports:

$$\text{sol.err} = \max_{t \in \text{sol.t}} \left| H(t, y(t)) + k(t) - H(t_0, y_0) \right|$$

### 4. Multiple Independent Trajectories

To integrate $N$ uncoupled 1-DOF trajectories simultaneously in a single vectorized NumPy pass, pack them into one state vector $y = (q_1, \dots, q_N, p_1, \dots, p_N)$ of length $2N$ with `ndof = N` (or `N + 0.5` if time-dependent) and total Hamiltonian $H_{\text{tot}}(t, y) = \sum_{i=1}^N h(t, q_i, p_i)$. Alternatively, use `hs.integrate_ensemble(z0_list, ...)` for parallel per-trajectory integration.

---

## Installation

Requires **Python >= 3.10**, `numpy`, and `scipy`.

```bash
# Core library (numpy + scipy)
python3 -m pip install pyhamsys

# With symbolic differentiation (sympy)
python3 -m pip install "pyhamsys[symbolic]"

# With plotting helpers (matplotlib)
python3 -m pip install "pyhamsys[plot]"

# Full installation (sympy + matplotlib)
python3 -m pip install "pyhamsys[all]"

# Development & documentation tools
python3 -m pip install "pyhamsys[dev,docs]"
```

---

## Quickstart

```python
import numpy as np
from pyhamsys import HamSys, Parameters, plot_phase_space

# 1. Define a Hamiltonian system (nonlinear pendulum: H = p^2/2 - cos(q))
hs = HamSys(
    ndof=1,
    y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
    hamiltonian=lambda t, y: float(y[1] ** 2 / 2 - np.cos(y[0])),
)

# 2. Configure fast separable splitting (no custom chi/chi_star boilerplate needed)
hs.set_separable_splitting(dT_dp=lambda p: p, dV_dq=lambda t, q: np.sin(q))

# 3. Integrate with 4th-order Blanes-Moan splitting and check energy
sol = hs.integrate(
    np.array([2.2, 0.4]),
    np.linspace(0.0, 50.0, 501),
    Parameters(step=0.05, solver="BM4", check_energy=True),
)

# 4. Inspect compact summary and plot phase portrait
print(sol)
plot_phase_space(sol, show=True)
```

Example output from `print(sol)`:

```text
OdeSolution(
  solver     = BM4
  t_span     = [0, 50] (501 points)
  y.shape    = (2, 501) (float64)
  step       = 0.05
  energy_err = 1.13e-09
  timing     = 34.20 ms wall / 33.91 ms cpu
)
```
