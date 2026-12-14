# Changes relative to the500rpm demonstration

- The transport operator was made volume-weighted skew-adjoint. This spatial property alone is not a stability proof for the coupled moving-boundary time integrator.
- Unsafe or amplifying rotor/downstream ghost stencils use the actual wall value and a geometrically visible fluid donor with bounded coefficients. Sparse donor indices are consumed consistently by coupled target assembly and audits. Unsupported points fail visibly; coarse-grid repairs are not silently disabled solely because a mesh is finer.
- Shared-face wall-local dissipation with coefficient1 controls the remaining coarse IBM transport instability. This is intentional numerical damping and may suppress physical vortices. No claim of low-dissipation resolved LES is made.
- Motion inputs preserve phase AND angular velocity across2000→10000 and10000→30000rpm. Reference scales, physical viscosity, grid, geometry and pressure settings are preserved.
- Pressure residuals and global mass balance are necessary diagnostics, not validation of wall velocity, stresses or geometry resolution. Measured wall-interpolant error remains in the summary.

Relative to the 30,000 rpm snapshot, only mod_rotor_motion.f90 changes: it accepts an optional third phase- and speed-continuous 30,000 to 90,000 rpm ramp. All other 15 Fortran sources are byte-identical. The actual solver source was not changed for this finalization. No new physical or boundary model was introduced.
