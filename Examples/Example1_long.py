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
from pyhamsys import HamSys, Parameters, plot_phase_space

## Parameters
epsilon = 0.027                     # parameter of the Hamiltonian system
N = 50                              # number of trajectories
nf = 1000                           # number of points on the Poincaré section per trajectory

params = Parameters(                # integration parameters
    step=2 * np.pi / 50,            # integration step size
    extension=True,                 # use extended phase space integration
    check_energy=True,              # check energy conservation
    projection='symmetric',         # projection method used for extended phase space split integration
    progress=True,                  # show inline progress bar
)

## Hamiltonian system and equations of motion
def y_dot(t, y):
    x, p = y[:N], y[N:]
    return np.concatenate((p, epsilon * (np.sin(x - t) + np.sin(x))))


def yk_dot(t, y):
    x, p = y[:N], y[N:]
    sin_xt = np.sin(x - t)
    return np.concatenate((p, epsilon * (sin_xt + np.sin(x)))), -epsilon * float(np.sum(sin_xt))


def hamiltonian(t, y):
    x, p = y[:N], y[N:]
    return np.sum(p ** 2 / 2 + epsilon * (np.cos(x - t) + np.cos(x)))


hs = HamSys(ndof=N + 0.5, y_dot=y_dot, yk_dot=yk_dot, hamiltonian=hamiltonian)

## Initial conditions
x0 = 2 * np.pi * np.random.random(N)
p0 = np.random.random(N)
y0 = np.concatenate((x0, p0), axis=None)

## Integration
sol = hs.integrate(y0, 2 * np.pi * np.arange(nf + 1), params=params)
print(sol)

## Plot of the Poincaré section
plot_phase_space(sol, mod=2 * np.pi, linestyle='none', marker='.', color='b', show=True)
