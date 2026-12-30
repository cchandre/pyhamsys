# pyHamSys
pyHamSys (short for Python Hamiltonian Systems) is an open-source Python library for scientific computing involving Hamiltonian systems. It provides tools to model, analyze, and simulate Hamiltonian systems. In particular, the library offers a streamlined and user-friendly environment for implementing and running symplectic-split integrators. These specialized numerical methods are designed to preserve the geometric structure of Hamiltonian systems, ensuring accurate and stable simulations of their dynamics over long time periods. 

![PyPI](https://img.shields.io/pypi/v/pyhamsys)
![License](https://img.shields.io/badge/license-BSD-lightgray)
[![SWH](https://archive.softwareheritage.org/badge/swh:1:dir:ee0bf7bb42dc8bba132eb67175cfb384be7c9f3d/)](https://archive.softwareheritage.org/swh:1:dir:ee0bf7bb42dc8bba132eb67175cfb384be7c9f3d;origin=https://github.com/cchandre/pyhamsys;visit=swh:1:snp:37db4c3c24cb9f94211881570756d4265235afe8;anchor=swh:1:rev:bcf5c7d9174d7401ec40b6abeb6d8fe689fca26c)

## Installation 
Installation within a Python virtual environment: 
```
python3 -m pip install pyhamsys
```
Optional extras are available for symbolic differentiation (`sympy`) and plotting (`matplotlib`):
```
python3 -m pip install "pyhamsys[all]"
```
For more information on creating a Python virtual environment, click [here](https://realpython.com/python-virtual-environments-a-primer/). For a summary with the main steps, click [here](https://github.com/cchandre/HamLorenz/wiki/Python-Virtual-Environment-Primer).


## Symplectic Integrators

pyHamSys features a dedicated class, `SymplecticIntegrator`, which provides a comprehensive implementation of symplectic-split integrators. These integrators are designed specifically for the numerical integration of Hamiltonian systems, ensuring the preservation of the symplectic structure of phase space—a key property that underpins the stability and accuracy of long-term simulations of such systems.
Symplectic-split integrators decompose the Hamiltonian into subcomponents that are individually solvable, allowing for efficient and accurate integration. This decomposition is particularly effective for complex or high-dimensional systems, as it minimizes numerical drift and conserves critical invariants like energy over extended time intervals.
The `SymplecticIntegrator` class offers a variety of splitting methods, enabling users to select the most appropriate scheme for their specific Hamiltonian system and computational requirements. Each integrator is implemented to handle both autonomous and non-autonomous systems, supporting applications in classical mechanics, molecular dynamics, astrophysics, and quantum mechanics.

Pre-defined integrators are:

- `Verlet` (order 2, all-purpose), also referred to as Strang or Störmer-Verlet splitting 
- From [Forest, Ruth, Physica D 43, 105 (1990)](https://doi.org/10.1016/0167-2789(90)90019-L): 
    - `FR` (order 4, all-purpose)
- From [Yoshida, Phys. Lett. A 150, 262 (1990)](https://doi.org/10.1016/0375-9601(90)90092-3):
    - `Yo#`: # should be replaced by an even integer, e.g., `Yo6` for 6th order symplectic integrator (all-purpose)
    - `Yos6`: (order 6, all-purpose) optimized symplectic integrator (solution A from Table 1)
- From [McLachlan, SIAM J. Sci. Comp. 16, 151 (1995)](https://doi.org/10.1137/0916010):
    - `M2` (order 2, all-purpose)
    - `M4` (order 4, all-purpose)
- From [Omelyan, Mryglod, Folk, Comput. Phys. Commun. 146, 188 (2002)](https://doi.org/10.1016/S0010-4655(02)00451-4): 
    - `EFRL` (order 4) optimized for *H* = *A* + *B*
    - `PEFRL` and `VEFRL` (order 4) optimized for *H* = *A*(*p*) + *B*(*q*). Under state-map composition (*chi*(*h*, *t*, *y*) = exp(*h* X<sub>2</sub>) exp(*h* X<sub>1</sub>) *y*, applying *X*<sub>1</sub> first then *X*<sub>2</sub>): for `PEFRL`, *chi* should apply *A* first then *B*, i.e., exp(*h* X<sub>B</sub>)exp(*h* X<sub>A</sub>); for `VEFRL`, *chi* should apply *B* first then *A*, i.e., exp(*h* X<sub>A</sub>)exp(*h* X<sub>B</sub>).
- From [Blanes, Moan, J. Comput. Appl. Math. 142, 313 (2002)](https://doi.org/10.1016/S0377-0427(01)00492-7):
    - `BM4` (order 4, all-purpose) refers to S<sub>6</sub> 
    - `BM6` (order 6, all-purpose) refers to S<sub>10</sub>
    - `RKN4b` (order 4) refers to SRKN<sub>6</sub><sup>*b*</sup> optimized for *H* = *A*(*p*) + *B*(*q*). Here *chi* should apply *B* first then *A*, i.e., exp(*h* X<sub>A</sub>)exp(*h* X<sub>B</sub>).
    - `RKN6b` (order 6) refers to SRKN<sub>11</sub><sup>*b*</sup> optimized for *H* = *A*(*p*) + *B*(*q*). Here *chi* should apply *B* first then *A*, i.e., exp(*h* X<sub>A</sub>)exp(*h* X<sub>B</sub>).
    - `RKN6a` (order 6) refers to SRKN<sub>14</sub><sup>*a*</sup> optimized for *H* = *A*(*p*) + *B*(*q*). Here *chi* should apply *A* first then *B*, i.e., exp(*h* X<sub>B</sub>)exp(*h* X<sub>A</sub>).
- From [Blanes, Casas, Farrés, Laskar, Makazaga, Murua, Appl. Numer. Math. 68, 58 (2013)](http://dx.doi.org/10.1016/j.apnum.2013.01.003):
    - `ABA104` (order (10,4)) optimized for *H* = *A* + &epsilon; *B*. Here *chi* should apply *A* first then *B*, i.e., exp(*h* X<sub>B</sub>)exp(*h* X<sub>A</sub>).
    - `ABA864` (order (8,6,4)) optimized for *H* = *A* + &epsilon; *B*. Here *chi* should apply *A* first then *B*, i.e., exp(*h* X<sub>B</sub>)exp(*h* X<sub>A</sub>).
    - `ABA1064` (order (10,6,4)) optimized for *H* = *A* + &epsilon; *B*. Here *chi* should apply *A* first then *B*, i.e., exp(*h* X<sub>B</sub>)exp(*h* X<sub>A</sub>).
- Implicit Gauss–Legendre symplectic Runge–Kutta methods (`IMPLICIT_METHODS`, A-stable, exact preservation of quadratic invariants, no phase-space doubling):
    - `IM2` (1-stage Implicit Midpoint, order 2)
    - `GL4` (2-stage Gauss–Legendre, order 4)
    - `GL6` (3-stage Gauss–Legendre, order 6)
- Custom splitting coefficients and processed integrators:
    - `SymplecticIntegrator.from_coefficients(alpha_s, step, processor=..., processor_inv=...)` can be passed directly as `params.solver`.
    - `make_verlet_corrector(dT_dp, dV_dq)` provides a time-symmetric Wisdom–Holman corrector for processed `Verlet`. 
    
All-purpose integrators are for any splitting of the Hamiltonian *H*=&sum;<sub>*k*</sub> *A*<sub>*k*</sub> in any order of the functions *A*<sub>*k*</sub>. Otherwise, the order of the operators is specified for each integrator. These integrators are used in the functions `solve_ivp_symp` and `solve_ivp_sympext` by specifying the entry `method` (default is `BM4`). 

----
## HamSys class   
The `HamSys` class provides a robust framework for defining and integrating Hamiltonian systems. It allows users to specify the number of degrees of freedom, coordinate representations, and key attributes like the Hamiltonian and associated equations of motion.

### Parameters
- `ndof` : integer or half-integer, optional   
       	The number of degrees of freedom in the Hamiltonian system. Half integers denote an explicit time dependence. Default is 1.  
- `btype` : str, optional
  	Information on the Poisson bracket used in the equations of motion. For btype='pq', a canonical Poisson bracket in (p,q) is used, i.e., the dynamical variables (*q*, *p*) are real and canonically conjugate. If btype='psi', the dynamical variables are (&psi;, &psi;<sup>*</sup>) where $\psi=(q + i p)/\sqrt{2}$. Default is 'pq'. For other btypes, the function `coupling` should be specified for the element of the class `HamSys`. 

### Parameters and Attributes
- `y_dot` : callable, optional   
  	A function of (*t*, *y*) which returns {*y*,*H*(*t*,*y*)} where *y* is the state vector and *H* is the Hamiltonian. In (real) canonical coordinates where *y* = (*q*, *p*), this function returns (&part;*H*/&part;*p*, -&part;*H*/&part;*q*). In complex coordinate &psi;, this function returns -i &part;*H*/&part;&psi;<sup>*</sup>. For practical implementation, the state vector *y* should be represented as a one-dimensional array with a shape of (*n*,), where *n* denotes the total number of dynamical variables in the system. This ensures compatibility with numerical solvers and facilitates efficient computation of the system's evolution.  
- `k_dot` : callable, optional   
	A function of (*t*, *y*) which returns {*k*,*H*(*t*,*y*)} = -&part;*H*/&part;*t* where *k* is canonically conjugate to *t* and *H* is the Hamiltonian.
- `chi` and `chi_star` : callable, optional   
    Functions of (*h*, *t*, *y*) which returns, respectively, exp(*h* X<sub>N</sub>)...exp(*h* X<sub>1</sub>)*y* and exp(*h* X<sub>1</sub>)...exp(*h* X<sub>N</sub>)*y* at time *t* for its use in symplectic-split integration (without phase space extension). See [2] for more details.     
- `hamiltonian` : callable, optional   
	A function of (*t*, *y*) which returns the Hamiltonian *H*(*t*,*y*) where *y* is the state vector.
- `coupling` (for exended phases space with the restraint as in [3]) : callable, optional   
  	A function of (*h*, *y*, &omega;) which advances *y* from time *t* to *t*+*h* for the coupling Hamiltonian $\omega (y - \bar{y})^2/2$. This function is already computed for the types btype='pq' and 'psi'. For any other type, it should be provided. 

- `invariants` : dict or sequence of callables of (*t*, *y*), optional
  Additional conserved quantities (e.g., angular momentum, $\|\psi\|^2$, Casimirs) whose maximum drift is tracked and reported in `sol.invariants_err`.

### Functions
- `compute_vector_field` : from a callable function (Hamiltonian in canonical `'pq'` or complex `'psi'` coordinates) written with symbolic variables ([SymPy](https://www.sympy.org/en/index.html)), computes the vector fields, `y_dot` and `k_dot`.

	Determine Hamilton's equations of motion from a given scalar function &ndash;the Hamiltonian&ndash; *H*(*q*, *p*, *t*) where *q* and *p* are respectively positions and momenta. However, it is preferrable to code explicitly and optimize `y_dot` and `k_dot`. For systems with *n* degrees of freedom, the Hamiltonian should be of the form $$H(q_1,\ldots,q_n,p_1,\ldots,p_n,t)$$ (see [Example 1](./Examples/Example1_short.py)).

	#### Parameters
	- `hamiltonian` : callable   
		Function *H*(*q*, *p*, *t*) &ndash;the Hamiltonian expressed in symbolic variables&ndash;, expressed using [SymPy](https://www.sympy.org/en/index.html) functions.
	- `output` : bool, optional   
		If True, displays the equations of motion. Default is False.
	- `check_energy` : bool, optional
		If True and the system is explicitly time-dependent, computes `k_dot` = -&part;*H*/&part;*t*. Default is True.
	- `compute_jacobian` : bool, optional
		If True, also computes `y_dot_lyap` symbolically for use in `compute_lyapunov`. Default is False.
	- `vectorized` : bool, optional
		If True, compiles a 1-DOF symbolic Hamiltonian *H*(*q*, *p*, *t*) into vectorized NumPy callables broadcast across multiple trajectories. Default is False.
	
	The function `compute_vector_field` determines the HamSys function attributes `y_dot` and `k_dot` (and automatically configures `chi` and `chi_star` when *H* is separable in (*q*, *p*)).

- `set_separable_splitting` : configures `chi` and `chi_star` for separable Hamiltonians *H*(*q*, *p*, *t*) = *T*(*p*) + *V*(*q*, *t*) from gradients (`dT_dp`, `dV_dq`, and optional `dV_dt`) so `integrate(..., extension=False)` works without writing custom splitting wrappers.

- `compute_lyapunov` : computes Lyapunov exponents via periodic QR re-orthonormalization for either `n` uncoupled 1-DOF trajectories (`coupled=False`, default) or a general coupled multi-DOF system (`coupled=True`).

- `save_data` : saves metadata, integration parameters, and results to `.mat` (default) or `.npz` (`fmt='npz'` or `.npz` filename extension).

- `integrate` : callable   
    Integrate the Hamiltonian system using either a pre-defined **symplectic solver** (see above for a complete list) or a **standard IVP solver** ('RK23', 'RK45', 'DOP853', 'Radau', 'BDF', 'LSODA'). Supports optional *symplectic extension* and *energy conservation checks*.

   - **z0** (`array_like`)  
  Initial condition(s) of the system.
   - **t_eval** (`array_like`)  
  Times at which the solution is evaluated and stored (strictly increasing for forward integration or strictly decreasing for backward integration).
   - **params** (`Parameters`)   
  Parameters for the integration of the Hamiltonian system. Step must be provided. 
   - **command** (void function of (*t*, *y*), optional)    
	Void function to be run at each step size (e.g., plotting an observable associated with the state vector *y*, modify global or mutable variables, or register specific events).
   - **events** (callable or list of callables of (*t*, *y*), optional)
	Event functions with optional `.terminal` and `.direction` attributes (supported by both IVP and symplectic solvers, populating `sol.t_events` and `sol.y_events`). Also supports 1-D vector-valued event functions for per-trajectory Poincaré sections.
   - **exact_t_eval** (`bool`, optional, default=`False`)
	If `True`, evaluates non-uniform `t_eval` points at exact timestamps via temporary fractional symplectic steps without perturbing the uniform main grid.
   - **store_trajectory** (`bool`, optional, default=`True`)
	If `False`, runs in memory-bounded streaming mode (keeping only initial and final states while still executing `command`, `events`, energy checks, and `invariants`).

   #### Parameters
  The integration parameters are defined through an element **params** of the dataclass `Parameters` of `pyHamSys`. See examples for its usage. Below are all the possible parameters to tune.   
  - **step** (`float`)  
  Fixed integration step size used in symplectic solvers, and maximium step size in variable step size methods for IVP solvers.   
  - **solver** (`str`, optional, default=`"BM4"`)  
  Solver method. Must be a member of `METHODS` (symplectic solvers), or  `IVP_METHODS` (classical IVP solvers).
  - **extension** (`bool`, optional, default=`False`)  
  If `True`, use a symplectic extension method in phase space.
  - **tol** (`float`, optional, default=`1e-8`)  
  Absolute and relative tolerance for IVP solvers.
  Also, tolerance for the implict determination of the symmetric projection.
  - **display** (`bool`, optional, default=`True`)  
  If `True`, prints runtime information such as CPU time, error in energy, and copy distance (if available).      
  - **check_energy** (`bool`, optional, default=`False`)  
  If `True`, appends an auxiliary variable to track the Hamiltonian. Requires `hamiltonian` and `k_dot` to be defined.
  - **projection** (`str`, optional, default=None)   
  If specified, uses the 'midpoint' or 'symmetric' projection to move from the extended phase space to the true phase
  space. Possibilities include `symmetric` and `midpoint`. 
   - **omega** (`float`, optional, default=None)  
  Restraint parameter for symplectic extension solvers as in [4].
   - **diss** (`float`, optional, default=`None`)   
  Dissipative coefficient for improved accuracy when time steps are too large.
  - **max_iter** (`int`, optional, default=100)   
  Maximum number of iterations for the implict determination of the symmetric projection.
  
  
    #### Returns
   - **sol** (`object`)  
    Solution object. Its attributes depend on the solver used:
     - `y` : state trajectory  
     - `t` : time points  
     - `step` : integration time step  
     - `cpu_time` : total CPU time used  
     - `err` : (if `check_energy`=True) maximum error in energy   
     - `projection` : Type of projection successfully used in the computation (only for `extension`=True)   
     - `proj_dist` : Maximum distance between the two copies of the state in the extended phase space (only for `extension`=True)    

    #### Notes
    - **Symplectic solvers (`METHODS`)**  
    If `extension=False`, requires `chi` and `chi_star` to be defined. If `extension=True`, requires `y_dot` to be defined.   
    Preserves geometric properties of Hamiltonian flows.  
    - **IVP solvers (`IVP_METHODS`)**  
    Require `y_dot` (and `k_dot` if `check_energy`=True). Allow adaptive step sizes bounded by `step`.  
    - **Energy checking**  
    When `check_energy`=True, an auxiliary variable is added and the error in Hamiltonian is computed relative to its initial value. 


### Remarks:   
  - Use `extension=False` if the Hamiltonian can be split and if each partial operator exp(*h* X<sub>*k*</sub>) can be easily and explicitly expressed/computed. Otherwise use `extension=True`.  
  - The step size is slightly readjusted so that the final time *t*<sub>f</sub> corresponds to an integer number of step sizes. The step size used in the computation is recorded in the solution as `sol.step`.   
  - For integrating multiple trajectories at the same time, extend phase space and define a state vector y = (y<sub>1</sub>, y<sub>2</sub>,...y<sub>N</sub>) where N is the number of trajectories. The Hamiltonian is given by $H(t,\mathbf{y})=\sum_{i=1}^N h(t, y_i)$.   

### References:  
  - [1] Hairer, Lubich, Wanner, 2003, *Geometric Numerical Integration: Structure-Preserving Algorithms for Ordinary Differential Equations* (Springer)  
  - [2] McLachlan, R., *Tuning symplectic integrators is easy and worthwhile*, Commun. Comput. Phys. 31, 987 (2022); [arxiv:2104.10269](https://arxiv.org/abs/2104.10269)   
  - [3] Pihajoki, P., *Explicit methods in extended phase space for inseparable Hamiltonian problems*, Celest. Mech. Dyn. Astron. 121, 211 (2015)   
  - [4] Tao, M., *Explicit symplectic approximation of nonseparable Hamiltonians: Algorithm and long time performance*, Phys. Rev. E 94, 043303 (2016)   
  - [5] Jayawardana, B., Ohsawa, T. *Semiexplicit symplectic integrators for non-separable Hamiltonian systems*, Math. Comp. 92.339, 251 (2023)   

### Example

```python
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from pyhamsys import HamSys, Parameters

hs = HamSys()
hamiltonian = lambda q, p, t: p**2 / 2 - sp.cos(q)
hs.compute_vector_field(hamiltonian, output=True)
y0 = np.asarray([3, 0])
t_eval = np.linspace(0, 20, 2**9)
params = Parameters(step=1e-1, extension=True, check_energy=True)
sol = hs.integrate(y0, t_eval, params=params)
plt.plot(sol.y[0], sol.y[1])
plt.show()

```
For more examples, click [Examples](./Examples), and see [benchmarks/benchmark_integrators.py](./benchmarks/benchmark_integrators.py) for integrator accuracy/speed comparisons and diagnostic helpers (`check_symplecticity`, `estimate_order`).

---

This work has been carried out within the framework of the French Federation for Magnetic Fusion Studies (FR-FCM).

---
For more information: <cristel.chandre@cnrs.fr>
