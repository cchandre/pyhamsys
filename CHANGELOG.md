# Changelog

## [1.0] - 2026-12-30

### Added
- **Implicit Gauss–Legendre symplectic integrators**: `IM2` (order 2), `GL4` (order 4), `GL6` (order 6), `ImplicitSymplecticIntegrator`, and `solve_ivp_symp_implicit`.
- **Custom & processed symplectic integrators**: `SymplecticIntegrator.from_coefficients`, `.with_step`, `processor` / `processor_inv` hooks, and `make_verlet_corrector` (time-symmetric Wisdom–Holman corrector).
- **Zero-boilerplate separable splittings**: `make_separable_chi` and `HamSys.set_separable_splitting` (with automatic `k` energy tracking for non-autonomous systems and automatic separability detection in `compute_vector_field`).
- **Backward time integration (`tf < t0`)** across `adjust_step`, `solve_ivp_symp`, `solve_ivp_sympext`, `solve_ivp_symp_implicit`, and `HamSys.integrate`.
- **Event detection (`events`)** for symplectic solvers (scalar and 1-D vectorized per-trajectory events with Brent root refinement and strict chronological terminal-event ordering).
- **Streaming & exact evaluation modes**: `store_trajectory=False` (memory-bounded streaming) and `exact_t_eval=True` (fractional substeps for exact non-uniform timestamps).
- **General invariant monitoring**: `HamSys(..., invariants=...)` reporting maximum drift in `sol.invariants_err`.
- **Symbolic `btype='psi'` & vectorized compilation**: Wirtinger derivatives in `compute_vector_field`, `vectorized=True` multi-trajectory compilation, and `compute_jacobian=True` for Lyapunov computation.
- **General multi-DOF & symplectic Lyapunov spectrum**: `HamSys.compute_lyapunov(..., coupled=True)` and optional symplectic tangent propagation.
- **Diagnostics & backend helpers**: `check_symplecticity`, `estimate_order`, `get_array_module`, `to_numpy`, `.npz` export in `save_data`, PEP 561 `py.typed`, benchmarks, MkDocs configuration, and GitHub Actions CI & PyPI release workflows.

### Changed
- Modularized `src/pyhamsys` into `integrators.py`, `solvers.py`, `hamsys.py`, `utils.py`, `diagnostics.py`, and `backend.py` (with backwards-compatible re-exports in `pyhamsys.py`).
- Precomputed stage coupling/dissipation factors and slice-based updates in `solve_ivp_sympext`, and replaced the $O(n_t^2)$ lag loop in `compute_msd` with $O(n_t \log n_t)$ FFT autocorrelation.
- Trimmed core dependencies in `pyproject.toml` to `numpy` and `scipy` (moved `sympy` and `matplotlib` to optional extras; removed `scikit-learn`).

### Fixed
- Honored `params.projection` (enabling `'symmetric'` projection in `solve_ivp_sympext`) and fixed `_fast_mu` / `_refine_mu` for integer and complex states.
- Fixed shape mismatch in `_compute_energy` and `_chi_ext_star` for scalar `hamiltonian`/`k_dot` from `compute_vector_field`.
- Fixed `compute_lyapunov` normalization divisor (`t` instead of `tf`) and sort axis (`axis=0` instead of `axis=-1`).
- Fixed `save_data` serialization failure caused by `logging.Logger` in `asdict(params)`, and isolated per-instance `Parameters` display logging.
- Fixed `rotating(..., type='spherical', dim=3)` missing `dim=dim`, `antiderivative` default `N` and odd-length `irfft`, `compute_msd` lag shift when `t[0] != 0`, `adjust_step` step inflation, `t_eval` `NaN` corruption and $O(\text{nstep}^2)$ lookup, integer `y0` handling, `chi_potential`/`chi_potential_star` time convention, `METHODS` placeholder and `is_yoshida_format` validation, singularity guards in `cart2sph`/`sph2cart`, `field_envelope` zero-ramp warnings, `Example1_short.py`, and `README.md` operator ordering.
