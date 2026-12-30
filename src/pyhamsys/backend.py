#
# BSD 2-Clause License
#
# Copyright (c) 2023, Cristel Chandre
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

"""Array backend utilities for NumPy, CuPy, JAX, and Python Array API arrays."""

import importlib
import logging
from types import ModuleType
from typing import Any

import numpy as np

_logger = logging.getLogger("pyhamsys")


def get_array_module(arr: Any = None, backend: str | None = None) -> ModuleType:
    """
    Return the array namespace module for `arr` or explicit `backend`.

    Supports `'numpy'`, `'cupy'`, `'jax'`, or automatic detection from `arr`
    via `__array_namespace__()` / module inspection. Defaults to `numpy`.
    """
    if backend is not None:
        name = backend.lower()
        if name == 'numpy':
            return np
        if name == 'cupy':
            return importlib.import_module('cupy')
        if name == 'jax':
            return importlib.import_module('jax.numpy')
        raise ValueError(f"Unsupported backend '{backend}'. Expected 'numpy', 'cupy', or 'jax'.")

    if arr is None:
        return np

    mod_name = type(arr).__module__
    if mod_name.startswith('cupy'):
        return importlib.import_module('cupy')
    if mod_name.startswith('jax'):
        return importlib.import_module('jax.numpy')
    if hasattr(arr, '__array_namespace__') and not isinstance(arr, np.ndarray):
        try:
            return arr.__array_namespace__()
        except (AttributeError, TypeError, NotImplementedError) as exc:
            _logger.debug("Falling back to numpy after __array_namespace__ failed: %s", exc)
    return np


def is_immutable_array(arr: Any) -> bool:
    """Return True for immutable functional arrays (e.g., JAX arrays)."""
    return type(arr).__module__.startswith('jax')


def to_numpy(arr: Any) -> np.ndarray:
    """Convert a NumPy, CuPy, JAX, or array-like object to a host `numpy.ndarray`."""
    if isinstance(arr, np.ndarray):
        return arr
    if hasattr(arr, 'get') and callable(arr.get):
        return np.asarray(arr.get())
    return np.asarray(arr)
