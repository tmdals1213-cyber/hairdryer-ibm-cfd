# Hairdryer: 30,000 rpm numerical feasibility trial

Fixed Cartesian grid, moving immersed boundary, incompressible flow and constant Vreman SGS. This separate source version extends the completed 500 rpm example; the original archive remains unchanged.

## Build (no private geometry needed)

```sh
python tools/build_solver.py --source src --output build
python tools/test_motion.py --build build
python tools/run_kernel_checks.py
```

Requires Python 3 and gfortran with OpenMP. Building does not run CFD. See the repository NOTICE for original LICA copyright and noncommercial-use terms; this snapshot does not grant broader rights.

## Prepare an exact private replay

```sh
python tools/prepare_case.py --fixed /private/fixed.fn --rotor /private/rotor.fn --restart /private/accepted_10000rpm_checkpoint --output runs/replay --steps 30
```

Assets are intentionally absent. The helper verifies the geometry, grid/reference scale and accepted restart hashes, preserves both motion inputs and creates a fresh folder. Review the new run before executing the compiled solver there with 8 OpenMP threads. No unattended supervisor or automatic RPM escalation is shipped.

## Numerical scope

958,464 cells; original gap about 70 µm versus minimum spacing about 363 µm. The case tests moving-wall numerical feasibility, not resolved tip leakage, wall stresses, torque or quantitatively validated LES. Vreman SGS C=0.035; CFL target 0.5; pressure RESID1=1e-7. These reference inputs do not make the underresolved flow accurate.

The high-RPM version includes volume-weighted skew transport, conditional bounded wall/fluid ghost reconstruction and deliberately dissipative shared-face transport near IBM walls. The sparse ghost repair is explicitly scoped to the rotor/downstream region; a whole-geometry replacement has not been qualified. Neither velocity clipping nor a universal fluid-speed/tip-speed cap is used. See docs/CHANGES.md and docs/AGENT_PROMPT_KO.txt before porting.

Results and geometry-free analysis media are in results/ and media/. Actual product geometry, sampled surfaces, raw fields, checkpoints, executables and internal-report movies remain local. The 90,000 rpm case is a separate subsequent trial and is not presented here as a completed result.

## 20-revolution review

The last 5-revolution outlet mean is **0.694087m/s** (25.383L/min). The mean changed by0.0369% against the preceding 5 revolutions. See [summary](results/summary.json) for wall-interpolant error and limitations.

[![Analysis](media/analysis_poster.png)](media/10000_vs_30000rpm.mp4)
