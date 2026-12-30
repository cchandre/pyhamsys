#
# BSD 2-Clause License
#
# Copyright (c) 2026, Cristel Chandre
# All rights reserved.
#
# Example 3: 2-DOF Hénon-Heiles Poincaré section via `events`, streaming mode,
# and implicit Gauss-Legendre (`GL6`) integration.

import numpy as np
import matplotlib.pyplot as plt
from pyhamsys import HamSys, Parameters


def y_dot(t, y):
    q1, q2, p1, p2 = y
    return np.array([p1, p2, -q1 - 2 * q1 * q2, -q2 - q1 ** 2 + q2 ** 2])


def hamiltonian(t, y):
    q1, q2, p1, p2 = y
    return 0.5 * (p1 ** 2 + p2 ** 2 + q1 ** 2 + q2 ** 2) + q1 ** 2 * q2 - q2 ** 3 / 3.0


def section_q1_zero(t, y):
    return y[0]


section_q1_zero.direction = 1  # record crossings with p1 > 0

hs = HamSys(ndof=2, y_dot=y_dot, hamiltonian=hamiltonian)

# Sample several orbits on the E = 1/12 energy surface
E = 1.0 / 12.0
ics = []
for q2 in np.linspace(-0.25, 0.35, 8):
    v = 0.5 * q2 ** 2 - q2 ** 3 / 3.0
    p1_sq = 2.0 * (E - v)
    if p1_sq > 0:
        ics.append(np.array([0.0, q2, np.sqrt(p1_sq), 0.0]))

params = Parameters(step=0.05, solver='GL6', tol=1e-12, check_energy=True, progress=True)
sols = hs.integrate_ensemble(
    ics,
    np.linspace(0.0, 200.0, 201),
    params,
    events=section_q1_zero,
    store_trajectory=False,
)

for i, s in enumerate(sols):
    print(f"Orbit {i}: crossings={len(s.t_events[0])}, max |dH|={s.err:.2e}")

fig, ax = plt.subplots()
for s in sols:
    ye = s.y_events[0]
    if ye.size:
        ax.plot(ye[:, 1], ye[:, 3], '.', markersize=2)
ax.set_xlabel('$q_2$')
ax.set_ylabel('$p_2$')
ax.set_title('Hénon-Heiles Poincaré Section ($q_1 = 0, p_1 > 0, E = 1/12$)')
ax.grid(True, alpha=0.3)
plt.show()
