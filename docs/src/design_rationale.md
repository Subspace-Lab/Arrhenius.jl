# Numerical design rationale

This page records numerical choices visible in audited Arrhenius.jl and Cantera source paths, the reasons available in source history, and tests identified by the audits. It is a source comparison, not a claim that the solvers produce identical solutions.

**Scope.** Arrhenius.jl refers to audited source snapshot `78ab438`, flame mode `discretization=:finite_difference`, except where point APIs/reactors are named. Cantera refers to 4.0 development source at commit [`726522be4e2a13454d8415b7ef799d621f665cf3`](https://github.com/Cantera/cantera/tree/726522be4e2a13454d8415b7ef799d621f665cf3), with mixture-averaged transport and no Soret/radiation by default. Cross-code survey: 2026-10-16. “Identical” means same rule/constants in the audited mode, not bitwise equality; “different” describes implementation, not merit. All comparison code references below are public.

Many original Cantera constants predate surviving issue/PR records. Where motivation cannot be established, it is stated as unknown rather than inferred. Cantera's original 1-D solver cites Kee, Coltrin, and Glarborg’s *Chemically Reacting Flow* ([publisher record](https://onlinelibrary.wiley.com/doi/book/10.1002/0471461296)). Cantera line links are pinned to the source SHA. Tests are those identified in the audits; “none found” means no dedicated test was located.

## Two-point continuation on the unstable branch

Cantera's Python sample adapts the decrement using the absolute change in peak temperature and checks the strain tolerance only after a solver exception. This continuation logic dates to `38f03f4c8` and `7d51556fd`. The Cantera library supplies the controlled solve. At 10 atm the tutorial trace in live Cantera 4.0.0a2 jumps back to the hot branch at point 187. The tutorial appends duplicate rows after restored failures. The live comparison driver skips those duplicates and still records 247 accepted points versus 242 in Arrhenius with rejection disabled. The two solves terminate at different points after the jump. [Cantera continuation sample](https://github.com/Cantera/cantera/blob/25c1ab1c3/samples/python/onedim/diffusion_flame_continuation.py)

Arrhenius trades exact replication of the jump for robustness. Adaptive continuation rejects any rise in peak temperature once the previous strain is at most 98% of the running maximum. A jump can land at lower strain, and a reversal can begin with a rise below 1 K. The strain gate preserves temperature increases near the upper turning point. Use `reject_branch_reversal=false` for the tutorial policy. Scheduled replays bypass the guard. Each rejection counts toward `max_steps` and leaves its solve statistics available after rollback. A restart seeds the running maximum from its own initial strain.

## One-point continuation

One-point continuation puts a temperature pin in the pressure-curvature row and releases one inlet flux. In fixed-fuel mode the fuel inlet supplies the axial mass-flux boundary condition, and each continuity interval contributes to its right node. At the oxidizer inlet the solved axial flux also supplies the species flux. The three coupled modes introduce an algebraic auxiliary flux with a reservoir-density or user-prescribed flux ratio. All three keep the original nearest-neighbor stencil. This layout follows one-point flame control described by Nishioka, Law and Takeno and the CHEMKIN one-point extinction method. [Nishioka et al. (1996)](https://doi.org/10.1016/0010-2180(95)00132-8). [CHEMKIN theory](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/chemkin_th.html).

Cantera's weighted damped-correction criterion remains available via `cantera_compatible=true`. A steady one-point solution also certifies the raw residual below `1e-8` and the realized coupled inlet relation at `1e-12` relative to its ratio scale. The added checks trade Newton work for a tighter temperature pin and inlet coupling. When the normal iteration budget is unlimited, one-point steady Newton stops at 100 iterations. It also stops after eight fresh-Jacobian polishing iterations without material residual improvement. The continuation driver then restores the last accepted state and can reduce the temperature increment. [Cantera MultiNewton](https://github.com/Cantera/cantera/blob/25c1ab1c3/src/oneD/MultiNewton.cpp).

Mesh adaptation keeps the control node and omits purely algebraic curvature and auxiliary flux rows from refinement indicators. In the twin symmetry case the plane energy row enforces zero temperature gradient, while the pressure-curvature row pins the temperature at the plane. Together those equations fix the final two nodal temperatures. For a smooth resolved extremum the plateau's local approximation error scales with the square of the last cell size.

## 1. Unknowns and scaling

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Flow unknown, temperature | Free/burner FD uses mass flux `mdot`; temperature is kK. | Velocity `u`, temperature K; continuity uses `rho*u`. | PREMIX and Zero-RK use mass flux ([PREMIX](https://github.com/blurock/REACTION), [Zero-RK](https://github.com/LLNL/zero-rk)). | [Cantera continuity](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L535-L583); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L80-L90). | Different; changes Jacobian couplings, bounds, and norm weights. | Flame initial-state/residual tests; no exact parity test found. |
| Unknowns and row order | `T, Y₁…Yₖ, mdot`; no trivial components. | `U,V,T,Lambda,E,Uo,Y₁…Yₖ`; trivial components have identity residual rows. | OpenSMOKE++ [implementation](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer). | [Cantera offsets](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/include/cantera/oneD/Flow1D.h#L24-L33); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L80-L90). | Different; bandwidth, pivot order, and norm denominator differ. | Layout/residual tests; no cross-code matrix test. |
| Fixed-temperature anchor | Nearest existing node to `0.75 T_in + 0.25 T_eq`; no insertion. | May snap or insert the target node by interpolation, then relocates after regridding. | PREMIX accepts/inserts user location ([source](https://github.com/blurock/REACTION)). | [Cantera initialization](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/interfaces/cython/cantera/onedim.py#L792-L822), [Sim1D insertion](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Sim1D.cpp#L529-L617); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L88-L90). | Different rule; same anchor on audited default grids only. | Default-grid fixtures; arbitrary-grid parity not found. |
| Row/variable scaling | Species rows scaled `1e-4`; temperature uses kK and `1e-4` scaling. | Physical-unit residuals; step weights `rtol*mean(abs(x))+atol`. | TWOPNT family uses row scaling/componentwise tests ([Zero-RK](https://github.com/LLNL/zero-rk)). | [Cantera weighted norm](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/OneDim.cpp#L340-L371); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L700-L717). | Different; exact Newton step invariant, FP and residual stopping are not. | Residual tests; no saved-state cross-code norm fixture. |

## 2. Discretization

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Convection stencil | Backward difference, assumes positive flow. | First-order upwind by velocity sign for species, temperature, enthalpy. | Ember sign-aware upwind ([source](https://github.com/speth/ember)); Zero-RK centered/upwind options ([source](https://github.com/LLNL/zero-rk)). | [Cantera stencil](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/include/cantera/oneD/Flow1D.h#L799-L816); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L699-L706). History records a stability rationale; origin predates GitHub. | Different for nonpositive iterates; native flow bound usually keeps `mdot` positive. | No dedicated reversed-flow stencil test found. |
| Diffusion divergence/conduction | Centered face-flux differences. | Same centered divergence; equivalent two-face conduction form. | PREMIX/OpenSMOKE++ use face fluxes ([PREMIX](https://github.com/blurock/REACTION), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera energy/species rows](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L682-L696), [diffusion](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L778-L782); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L695-L717). | Same math; FP operation order differs. | Flame residual/transport tests; no global lockstep claim. |
| Diffusion basis/correction velocity | Mole-fraction gradients; correction uses left-node `Y_k`. | Same gradient basis and left-node correction. | PREMIX/OpenSMOKE++ commonly use face-averaged mass fractions ([PREMIX](https://github.com/blurock/REACTION), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera diffusion flux](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L416-L483); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L444-L485). | Identical formula in this mode. | Flame transport/flux tests; no dedicated symmetry test. |

## 3. Property updates and Jacobian

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Full residual property refresh | Thermo/rates at nodes, transport at nodes/faces. | Same for full residual. | Public implementations vary: [Cantera](https://github.com/Cantera/cantera/tree/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD), [Zero-RK](https://github.com/LLNL/zero-rk). | [Cantera update](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L345-L387); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L381-L487). | Identical sequence in audited mode. | Flame residual tests. |
| FD perturbation | Full FD; positive `h=1e-7*max(|x|, floor)` (T in kK). | One-sided `dx=1e-5|x|+1e-10`, divided by representable increment. | TWOPNT uses another square-root-epsilon scale ([source](https://github.com/pinebai/Combustion)). | [Cantera FD](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/include/cantera/numerics/SteadyStateSystem.h#L461-L489); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L765-L800). | Different size, sign, and division. | FD Jacobian tests; same-state comparison depends on Cantera mode. |
| Default Jacobian mode | FD path builds full FD Jacobian; analytic option is for conservative mode. | `auto` may use analytic species columns at interior nodes if available. | Zero-RK has banded FD and iterative options ([source](https://github.com/LLNL/zero-rk); [Lapointe et al.](https://doi.org/10.1016/j.combustflame.2019.02.030)). | [Cantera auto/analytic fill](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L1466-L1529); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L765-L768). | Different unless caller selects Cantera FD; caller selection unknown. | Jacobian tests; mode-matched comparison open. |
| Frozen transport in Jacobian | Recomputes perturbed thermo/rates, reuses base transport. | Local Jacobian eval reuses transport; trial residual refreshes it. | Modified Newton/Broyden vary; [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer). | [Cantera local eval](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L345-L386); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L776-L800). | Same frozen quantities in audited FD mode. | Jacobian/property tests; no lockstep test. |

## 4. Newton: norms, bounds, damping, convergence

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Damping schedule | Seven trials, factor `sqrt(2)`, accept `s1<1 || s1<s0`. | Same schedule and predicate. | TWOPNT halves ≤5 times and requires non-increasing max norm; Zero-RK may use no line search ([TWOPNT](https://github.com/pinebai/Combustion), [Zero-RK](https://github.com/LLNL/zero-rk)). | [MultiNewton](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/MultiNewton.cpp#L74-L188). Constants date to 2003; original rationale did not survive. Method reference: Kee et al. ([Wiley](https://onlinelibrary.wiley.com/doi/book/10.1002/0471461296)). | Identical rule in audited path. | No direct trial-count/factor/predicate test found. |
| Bounds | Small negative Y allowed; native T and positive bounded `mdot`. | T `[200,6000] K`, Y `[-1e-7,1e5]`; velocity unbounded. | PREMIX/OPPDIF differ; OpenSMOKE++ reflects at zero ([PREMIX](https://github.com/blurock/REACTION), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera bounds](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L69-L79), [step bound](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/MultiNewton.cpp#L48-L72); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L500-L553). | Different; Cantera bound tightened in 2016; motivation/test not found. | Indirect flame coverage; no dedicated edge-bound test. |
| Norm weights/denominator | Weight uses component mean magnitude plus atol; denominator counts native unknowns. | Same weights; denominator counts all unknowns including trivial variables. | TWOPNT/Chemkin use componentwise max-like criteria ([TWOPNT](https://github.com/pinebai/Combustion), [Chemkin manual](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/chemkin_th.html)). | [Cantera norm](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/OneDim.cpp#L340-L371); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L1010-L1047). | Different denominator; can shift decisions. | No saved-step cross-code norm fixture found. |
| Steady convergence/cap | Continues Newton after small correction; exits primarily on scaled residual `<1e-8` with floor fallback; cap 35. | Accepted damped correction norm `<1`; no matching 35-step cap. | Other codes use their own scales ([Zero-RK](https://github.com/LLNL/zero-rk), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera loop](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/MultiNewton.cpp#L190-L278); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L1020-L1085). | Different; can change fallback cadence. | Flame convergence tests; no single-step parity test. |
| Tolerances | Defaults match Cantera values; residual scaling differs. | `rtol=1e-4`; steady `atol=1e-9`, transient `atol=1e-11`. | PREMIX similar relative/absolute scale ([source](https://github.com/pinebai/Combustion)). | [Cantera defaults](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Domain1D.cpp#L44-L54); history says defaults loosened for typical convergence while retaining resolved results. | Values identical; stopping meaning differs. | Solver option and flame tests. |

## 5. Time stepping

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Hybrid path | Steady Newton, backward-Euler fallback, Newton retry; most cadence defaults match. | Same hybrid architecture. | PREMIX uses longer batches; OpenSMOKE++/Zero-RK premixed paths may start transient-first ([PREMIX](https://github.com/blurock/REACTION), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer), [Zero-RK](https://github.com/LLNL/zero-rk)). | [SteadyStateSystem](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/numerics/SteadyStateSystem.cpp#L80-L194); hybrid lineage [Grcar et al.](https://doi.org/10.1016/S0082-0784%2888%2980411-9). | Architecture/constants mostly same; steady-success and retry sequence differ. | Time-step/flame tests; decision-trace test not found. |
| Step size, batches, Jacobian age | `dt=1e-5`, batches of 10, growth 1.5 only if no new factorization, halve on failure, 500-step cap. | Same cadence; Jacobian age 20 and bounded forced reevaluations. | PREMIX has distinct batches/growth ([source](https://github.com/blurock/REACTION)). | [Cantera stepping](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/numerics/SteadyStateSystem.cpp#L35-L194); PR [#1907](https://github.com/Cantera/cantera/pull/1907) refactored; PR [#2074](https://github.com/Cantera/cantera/pull/2074) added timestep regridding/strategies. Earlier constants predate surviving issue records. | Core cadence same; regrid retry policy varies. | Cantera timestep-regrid tests; native indirect coverage. |
| Failure recovery | Separate clipped-species retry path. | Reduces `dt`; after repeated failures `resetBadValues` clips and renormalizes species. | Policies differ in [Zero-RK](https://github.com/LLNL/zero-rk), [Ember](https://github.com/speth/ember), and [PREMIX](https://github.com/blurock/REACTION). | [Cantera failure handling](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/numerics/SteadyStateSystem.cpp#L140-L194), [Flow1D reset](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L1140-L1165). | Different sequence; relevant near negative/trace species. | No dedicated native retry-sequence test found. |

## 6. Refinement and domain

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Refinement defaults | Ratio 3, slope .06, curve .12. | Ratio 10, slope .8, curve .8, value-range gate and midpoint insertion. | PREMIX/Zero-RK commonly use tighter gradient/curvature ([PREMIX](https://github.com/blurock/REACTION), [Zero-RK](https://github.com/LLNL/zero-rk)). | [Cantera criteria](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/refine.cpp#L120-L250), [defaults](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/include/cantera/oneD/refine.h#L185-L205); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L1340-L1395). | Different; grids/accuracy need separate comparison. | Cantera refine tests and native refinement tests. |
| Point changes and limits | May re-solve prune-only passes; checks proposed grid against max. | Stops when no additions; checks current count against limit. | PREMIX/OpenSMOKE++ surveyed paths are add-only ([PREMIX](https://github.com/blurock/REACTION), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera refine loop](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Sim1D.cpp#L628-L690); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L1435-L1490). | Different termination/check timing; prune cases differ. | Cantera refine/max-grid tests; native refine tests. |
| Auto stages/domain | Native retry/final stages; free flame can expand domain outside auto. | Auto staged retries; free-flame edge-gradient check doubles domain in auto mode. | Ember adjusts domain for transient flame solution ([source](https://github.com/speth/ember)). | [Cantera auto solve](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/interfaces/cython/cantera/_onedim.py#L740-L850), [domain check](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/interfaces/cython/cantera/onedim.py#L930-L970); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L1470-L1540). | Different solve paths; comparisons must match driver. | Cantera auto/domain tests; native free-flame tests. |

## 7. Trace and negative species

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Flame bounds/recovery | Signed species in ordinary residual; clipping only on retry. | Newton allows Y to `-1e-7`; repeated timestep failure triggers clip/renormalize. | Zero-RK signed residual with Jacobian floors; OpenSMOKE++ reflects at zero ([Zero-RK](https://github.com/LLNL/zero-rk), [OpenSMOKE++](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera bounds](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L69-L79), [recovery](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/Flow1D.cpp#L1140-L1165); native [Flames.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Flames.jl#L342-L393). | Ordinary residual similar; recovery/bounds differ. | Edge tests should include `0`, `1e-25`, `-1e-25`, `-1e-7`; missing-species restart parity not found. |
| Point transport/thermo floors | Transport X floor `1e-20`; thermo log floor `1e-300`. | Same floors in audited ideal-gas paths. | Cantera transport source [public](https://github.com/Cantera/cantera/tree/726522be4e2a13454d8415b7ef799d621f665cf3/src/transport). | [MixTransport](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/transport/MixTransport.cpp#L175-L198), [IdealGasPhase](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/thermo/IdealGasPhase.cpp#L65-L98); native [Transport.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Transport.jl#L145-L156), [Thermo.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Thermo.jl#L20-L48). | Identical floors in these point paths. | Point tests; exact-zero tests not found. |
| Reactor kinetics composition | Ideal-gas reactor clips negative Y before concentrations; flame RHS stays signed. | Signed, unnormalized composition reaches thermo/kinetics. | Cantera reactor source [public](https://github.com/Cantera/cantera/tree/726522be4e2a13454d8415b7ef799d621f665cf3/src/zeroD). | [Cantera reactor](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/zeroD/IdealGasReactor.cpp#L35-L55); native [Reactors.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Reactors.jl#L130-L175). | Different; creates a kink at zero and changes trace rates. | Reactor RHS tests; signed-state cross-code fixture not found. |

## 8. Kinetics, thermo, and transport point evaluation

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Rate coverage/arithmetic | Exported Arrhenius, falloff, PLOG, Blowers–Masel, LinearBurke; some reverse/negative-state handling differs. | Broader native rate implementation. | OpenSMOKE++ detailed-kinetics framework ([paper](https://doi.org/10.1016/j.cpc.2015.02.014), [code](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)). | [Cantera kinetics](https://github.com/Cantera/cantera/tree/726522be4e2a13454d8415b7ef799d621f665cf3/src/kinetics); native [Kinetics.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Kinetics.jl). | Different for unsupported formats, negative-state rules, arithmetic order. | Point tests by rate family; chemically activated/negative-input gaps remain. |
| Thermo polynomials/reference pressure | NASA7/NASA9/Shomate; arithmetic may differ; entropy reference shifted to 1 atm on load. | NASA polynomials and standard-state evaluation in thermo classes. | OpenSMOKE++ thermo code [public](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer). | [Cantera NASA7](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/include/cantera/thermo/NasaPoly2.h#L90-L125), [IdealGasPhase](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/thermo/IdealGasPhase.cpp#L65-L98); native [IdealGasThermo.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Thermo/IdealGasThermo.jl). | Mostly equivalent equations; arithmetic, region, and reference-pressure details differ. | Thermo point tests; no blanket parity claim. |
| Mixture transport/pure state | Wilke rules and mixture-averaged diffusion; some pure-state fallback/sum details differ. | Same broad model with pure-species guards. | Zero-RK alternative [source](https://github.com/LLNL/zero-rk). | [Cantera MixTransport](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/transport/MixTransport.cpp#L35-L198), [GasTransport](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/transport/GasTransport.cpp#L75-L194); native [Transport.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Transport.jl#L120-L192). | Different pure-dominant fallback/floored sums; ordinary cases mostly same formulas. | Transport tests; pure/trace edge parity tests not found. |

## 9. Reactors

| Choice | Arrhenius.jl (mode) | Cantera | Other public codes | Why / source | Status | Test that pins it |
|---|---|---|---|---|---|---|
| Reactor state and integrator | Ideal-gas state `[Y;T]`; example uses OrdinaryDiffEq QNDF; core accepts integrators. | Constant-volume state `[m,V,T,Y]`; CVODES BDF in audited network path. | OpenSMOKE++ framework ([paper](https://doi.org/10.1016/j.cpc.2015.02.014), [code](https://github.com/acuoci/OpenSMOKEpp_KineticOptimizer)); Ember transient splitting ([paper](https://doi.org/10.1016/j.combustflame.2018.05.001), [code](https://github.com/speth/ember)). | [Cantera state](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/zeroD/IdealGasReactor.cpp#L16-L29), [network integrator](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/zeroD/ReactorNet.cpp#L150-L180); native [Reactors.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Reactors.jl#L80-L110), [example](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/example/reactors/ode_solver.jl#L100-L120). | Different state/integrator; error norms and counts are not directly comparable. | Validation uses nominal common tolerances; no same-integrator test. |
| RHS, energy, negative species | Species/energy equations algebraically equivalent for nonnegative ideal-gas states; negative Y clipped before kinetics. | Signed composition reaches kinetics; mass/volume variables are part of state. | OpenSMOKE++ framework paper ([DOI](https://doi.org/10.1016/j.cpc.2015.02.014)). | [Cantera RHS](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/zeroD/IdealGasReactor.cpp#L70-L120); native [Reactors.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Reactors.jl#L135-L185). | Same algebra in ordinary states; negative species and integrated variables differ. | Reactor RHS/case tests; no negative-state cross-code fixture. |
| Equilibrium algorithm | One native method with its own initialization and bounded outer temperature solve. | `auto` dispatch tries ChemEquil, then VCS, then Gibbs minimization. | Cross-code equilibrium was outside the 1-D survey. | [Cantera dispatch](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/thermo/ThermoPhase.cpp#L1324-L1371); native [Equilibrium.jl](https://github.com/Subspace-Lab/Arrhenius.jl/blob/78ab438/src/Equilibrium.jl#L200-L280). | Different algorithms/stopping criteria; no general equivalence claim. | Native equilibrium tests; Cantera's multiple paths complicate comparison. |

## Premixed burner boundary derivatives

Cantera's localized Jacobian evaluation omits adjacent-species derivatives in burner
boundary rows. The compatibility preset reproduces this omission to preserve fixed-temperature
burner solver counts. Native Newton retains the full burner boundary blocks because omitting
them increased the adaptive H₂/O₂ burner solve from 52 to 2,354 Jacobian evaluations in the
boundary-block ablation. Free flames retain the Cantera endpoint approximation in `:auto` mode.
See [PR #73 (ce6eb0ac)](https://github.com/Subspace-Lab/Arrhenius.jl/pull/73) and
[Cantera OneDim::evalJacobian](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/OneDim.cpp).

### Counterflow diffusion automatic recovery

The automatic solve first uses mixture-averaged transport with Soret diffusion
disabled, then restores the requested transport for the final solve and refinement.
Each candidate initial grid must pass its own refinement stage. Failed solves can
retry on a refined grid with separate budgets for initialization and refinement.
The final transport solve accepts a converged state without an extinction check.
See [Cantera's automatic solve](https://github.com/Cantera/cantera/blob/25c1ab1c3/interfaces/cython/cantera/_onedim.py#L1449-L1589)
and [per-call regrid budget](https://github.com/Cantera/cantera/blob/25c1ab1c3/src/oneD/Sim1D.cpp#L346-L374).

Arrhenius preserves the supplied grid and state on the first attempt, including
when a caller provides a continuation seed. Cantera regenerates the first guess
for an ordinary, non-restart solve. If mixture-averaged staging exhausts the
ladder, Arrhenius restores the initial grid, state, and anchor and retries with
the requested transport. This second ladder costs extra solves but can preserve
the burning range of multicomponent flames beyond mixture-averaged extinction.

### Counterflow pseudo-arclength continuation

Cantera's steady Newton solver limits Jacobian age, rebuilds on failed damping, and uses a weighted RMS correction. Arrhenius carries the unshifted band factorization across continuation steps with the existing age limit of five. Reusing this matrix saves flame Jacobian evaluations while allowing extra backsolves. Row scaling accounts for the large absolute roundoff residuals of high-pressure flame equations. Automatic certification combines this backward-error measure with a small weighted correction. Both the tangent norm and the hyperplane use a mean over state unknowns, so the physical interpretation of an arc step survives grid replication. The bordered corrector uses these policies on each mesh. [Cantera Newton implementation](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/src/oneD/MultiNewton.cpp) and [continuation criteria](counterflow_continuation.md).

The step controller targets eight corrector iterations when a Jacobian can be
reused and five for full Newton. Chord iterations generally converge more slowly
and cost less than building and factoring another Jacobian. A fresh trace allows
steps up to ten times its initial step, reducing the work needed to reach a fold
when the corrector can accept wider advances. Wider steps also reduce the
resolution of a turning point inferred from the signs of successive parameter
increments. The arclength controller is specific to Arrhenius. Cantera's
counterflow continuation example uses two-point temperature control.

The four spatial thresholds follow the [Cantera counterflow continuation example](https://github.com/Cantera/cantera/blob/726522be4e2a13454d8415b7ef799d621f665cf3/samples/python/onedim/diffusion_flame_continuation.py#L50-L51). Adaptive `two_point_control!` delegates refinement to the 40-pass loop in `solve!`. Adaptive `pseudo_arclength!` uses the same spatial criteria and defaults to one pass because each changed grid entails a bordered re-convergence and tangent solve. Successive accepted steps can finish resolving a steep front. `regrid_interval` controls the check frequency and `regrid_passes` caps the work per check. A zero-length arc correction permits the parameter to move at a fold. A fresh factorization checks the new state and supplies its oriented tangent. Only iterations on the advancing step determine the next step size. [Cantera progressive mesh refinement](https://cantera.org/stable/reference/onedim/grid-refinement.html) and [counterflow continuation controls](counterflow_continuation.md#Adaptive-grids).

## References

Publication records below are linked to DOI/publisher records and transcribed from DOI metadata. Code and PR links above evidence implementation; these papers provide algorithm lineage or software context.

- Grcar et al. 1988, [publisher DOI](https://doi.org/10.1016/S0082-0784%2888%2980411-9).
- Cuoci et al. 2015, [publisher DOI](https://doi.org/10.1016/j.cpc.2015.02.014).
- Long et al. 2018, [publisher DOI](https://doi.org/10.1016/j.combustflame.2018.05.001).
- Lapointe et al. 2019, [publisher DOI](https://doi.org/10.1016/j.combustflame.2019.02.030).
- Kee, Coltrin, Glarborg 2003, [Wiley record](https://onlinelibrary.wiley.com/doi/book/10.1002/0471461296).

```bibtex
@article{Grcar1988,
 author={Grcar, Joseph F. and Kee, Robert J. and Smooke, Mitchell D. and Miller, James A.},
 title={A hybrid {Newton}/time-integration procedure for the solution of steady, laminar, one-dimensional, premixed flames},
 journal={Symposium (International) on Combustion}, publisher={Elsevier BV}, year={1988},
 volume={21}, number={1}, pages={1773--1782}, doi={10.1016/S0082-0784(88)80411-9},
 url={https://doi.org/10.1016/S0082-0784%2888%2980411-9}
}
@article{Cuoci2015,
 author={Cuoci, A. and Frassoldati, A. and Faravelli, T. and Ranzi, E.},
 title={{OpenSMOKE++}: An object-oriented framework for the numerical modeling of reactive systems with detailed kinetic mechanisms},
 journal={Computer Physics Communications}, publisher={Elsevier BV}, year={2015}, volume={192}, pages={237--264},
 doi={10.1016/j.cpc.2015.02.014}, url={https://doi.org/10.1016/j.cpc.2015.02.014}
}
@article{Long2018,
 author={Long, Alan E. and Speth, Raymond L. and Green, William H.},
 title={Ember: An open-source, transient solver for {1D} reacting flow using large kinetic models, applied to strained extinction},
 journal={Combustion and Flame}, publisher={Elsevier BV}, year={2018}, volume={195}, pages={105--116},
 doi={10.1016/j.combustflame.2018.05.001}, url={https://doi.org/10.1016/j.combustflame.2018.05.001}
}
@article{Lapointe2019,
 author={Lapointe, Simon and Whitesides, Russell A. and McNenly, Matthew J.},
 title={Sparse, iterative simulation methods for one-dimensional laminar flames},
 journal={Combustion and Flame}, publisher={Elsevier BV}, year={2019}, volume={204}, pages={23--32},
 doi={10.1016/j.combustflame.2019.02.030}, url={https://doi.org/10.1016/j.combustflame.2019.02.030}
}
@book{Kee2003,
 author={Kee, Robert J. and Coltrin, Michael E. and Glarborg, Peter},
 title={Chemically Reacting Flow: Theory and Practice}, publisher={Wiley}, year={2003},
 isbn={9780471461296}, doi={10.1002/0471461296}, url={https://doi.org/10.1002/0471461296}
}
```
