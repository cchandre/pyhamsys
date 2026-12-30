# pyHamSys

**pyHamSys** (*Python Hamiltonian Systems*) provides symplectic splitting integrators, extended phase-space integrators, implicit Gauss–Legendre symplectic Runge–Kutta solvers (`IM2`, `GL4`, `GL6`), symbolic equations-of-motion derivation (`btype='pq'` and `btype='psi'`), Lyapunov spectrum computation, invariant monitoring, and diagnostics.

## Quickstart

```python
import numpy as np
from pyhamsys import HamSys, Parameters

hs = HamSys(
    ndof=1,
    y_dot=lambda t, y: np.array([y[1], -np.sin(y[0])]),
    hamiltonian=lambda t, y: y[1]**2 / 2 - np.cos(y[0]),
)
hs.set_separable_splitting(dT_dp=lambda p: p, dV_dq=lambda t, q: np.sin(q))

sol = hs.integrate(
    np.array([2.0, 0.0]),
    np.linspace(0, 20, 401),
    Parameters(step=0.05, solver='BM4', check_energy=True),
)
print("Max energy error:", sol.err)
```
