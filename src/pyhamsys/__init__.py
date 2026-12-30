__version__ = "1.0"
__date__ = "2026-12-30"

from .backend import get_array_module, to_numpy
from .diagnostics import check_symplecticity, estimate_order
from .hamsys import HamSys
from .integrators import (
    ALL_METHODS,
    IMPLICIT_METHODS,
    IVP_METHODS,
    METHODS,
    ImplicitSymplecticIntegrator,
    SymplecticIntegrator,
    chi_potential,
    chi_potential_star,
    make_separable_chi,
    make_verlet_corrector,
)
from .solvers import (
    OdeSolution,
    Parameters,
    adjust_step,
    solve_ivp_symp,
    solve_ivp_symp_implicit,
    solve_ivp_sympext,
)
from .utils import (
    antiderivative,
    cart2sph,
    compute_msd,
    field_envelope,
    get_last_elements,
    make_array,
    padwrap,
    rotating,
    sph2cart,
)

__all__ = [
    "__date__",
    "__version__",
    "ALL_METHODS",
    "IMPLICIT_METHODS",
    "IVP_METHODS",
    "METHODS",
    "HamSys",
    "ImplicitSymplecticIntegrator",
    "OdeSolution",
    "Parameters",
    "SymplecticIntegrator",
    "adjust_step",
    "antiderivative",
    "cart2sph",
    "check_symplecticity",
    "chi_potential",
    "chi_potential_star",
    "compute_msd",
    "estimate_order",
    "field_envelope",
    "get_array_module",
    "get_last_elements",
    "make_array",
    "make_separable_chi",
    "make_verlet_corrector",
    "padwrap",
    "rotating",
    "solve_ivp_symp",
    "solve_ivp_symp_implicit",
    "solve_ivp_sympext",
    "sph2cart",
    "to_numpy",
]
