#
# BSD 2-Clause License
#
# Copyright (c) 2024, Cristel Chandre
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

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from pyhamsys import HamSys, Parameters

## Parameters
potential = lambda x: -1 / np.sqrt(x ** 2 + 1)
psi0 = lambda x: np.exp(-x ** 2 / 50)
tf, timestep = 50.0, 1e-2
L, N = 100, 2 ** 10

## Intermediate variables
xgrid = np.linspace(-L, L, N, endpoint=False, dtype=np.float64)
vgrid = potential(xgrid).astype(np.complex128)
dx = xgrid[1] - xgrid[0]


## Hamiltonian system and equations of motion
def y_dot(t, psi):
    psi_, _psi = np.roll(psi, 1), np.roll(psi, -1)
    lap_psi = (psi_ + _psi - 2 * psi) / dx ** 2
    return -1j * (-lap_psi / 2 + vgrid * psi)


hs = HamSys(
    ndof=N,
    btype='psi',
    y_dot=y_dot,
    invariants={'norm': lambda t, psi: float(np.sum(np.abs(psi) ** 2) * dx)},
)

## Integration (store 101 frames for smooth animation)
t_eval = np.linspace(0.0, tf, 101)
sol = hs.integrate(
    psi0(xgrid),
    t_eval,
    params=Parameters(step=timestep, extension=True, progress=True),
)
print(sol)

## Smooth FuncAnimation of |psi(x, t)|^2
fig, ax = plt.subplots()
line, = ax.plot(xgrid, np.abs(sol.y[:, 0]) ** 2, color='#003366', linewidth=2)
title = ax.set_title('$t = 0.0$', loc='right', pad=20)
ax.set_xlabel('$x$')
ax.set_ylabel(r'$\vert\psi (x,t)\vert^2$')
ax.set_ylim((-0.1, 3.5))


def _update(frame):
    line.set_ydata(np.abs(sol.y[:, frame]) ** 2)
    title.set_text(f'$t = {sol.t[frame]:.1f}$')
    return line, title


anim = FuncAnimation(fig, _update, frames=len(sol.t), interval=40, blit=False)
plt.show()
