# Hairdryer: 90,000 rpm numerical feasibility

Fixed Cartesian grid, moving immersed boundary, incompressible flow and constant Vreman SGS. This is a separate source snapshot; the 500 and 30,000 rpm archives are preserved.

## Result

The run reached 90,000 rpm and held it for **25.24 revolutions**. The last five-revolution outlet mean was **2.103 m/s**, or **76.90 L/min**; its change from the preceding five revolutions was **0.0082%**. The run was saved and stopped normally on 2026-12-14.

This is coarse-grid numerical feasibility, not resolved LES or product-performance validation. The original approximately 70 µm tip gap is unresolved (minimum spacing approximately 363 µm). Wall-interpolant errors and deliberate IBM-local numerical damping remain material limitations. See [summary](results/summary.json).

[![Comparison](media/analysis_poster.png)](media/30000_vs_90000rpm.mp4)

## Compile and check without private geometry

```sh
python tools/build_solver.py --source src --output build
python tools/test_motion.py --build build
python tools/run_kernel_checks.py
```

Requires Python 3 and gfortran with OpenMP. These commands build and test modules; they do not launch CFD. Original LICA copyright and noncommercial-use notices remain in force; see the repository NOTICE.

## Prepare an exact private replay

```sh
python tools/prepare_case.py --fixed /private/fixed.fn --rotor /private/rotor.fn --restart /private/accepted_30000rpm_checkpoint --output runs/replay --steps 30
```

The helper checks private geometry and restart hashes and preserves all three phase-continuous motion ramps. Review the prepared case before running it with eight OpenMP threads. No unattended solver or automatic RPM escalation is shipped. A different STL requires new preprocessing, geometry, wall-stencil and boundary validation; it is not a drop-in replacement.

## Numerical settings and next step

958,464 cells; constant Vreman C=0.035; CFL target 0.5; pressure RESID1=1e-7. The code uses scoped wall/fluid ghost reconstruction and wall-local dissipative transport. Source changes are recorded in [CHANGES](docs/CHANGES.md); transfer instructions are in [the agent prompt](docs/AGENT_PROMPT_KO.txt).

Commission a refined grid at lower RPM, verify moving-wall stencils, mass conservation and time-step behavior, then increase RPM in stages. At least four cells across the tip gap is an initial geometric-resolution requirement, not proof of mesh-independent LES. Wall and shear-layer resolution, temporal convergence and model/damping sensitivity still require separate assessment.

Only code, portable setup, aggregate results and geometry-free analysis media are public. Actual product CAD/STL, sampled geometry, detailed time histories, raw fields, checkpoints, executables and internal-report movies remain local. Pressure differences are sampled over fluid-only subsets across a rotor region including adjacent fixed structures; they are not isolated blade force or shaft power.
