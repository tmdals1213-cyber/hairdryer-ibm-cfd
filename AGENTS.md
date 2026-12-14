# Agent handoff

Select the requested version before changing or running anything:
- IBM_CFD-incomp_CPU-OpenMP_Fortran_Hairdryer-500rpm: completed demonstration; preserve its exact archive.
- IBM_CFD-incomp_CPU-OpenMP_Fortran_Hairdryer-30000rpm: coarse high-RPM numerical trial, separate16-source snapshot and conditional scoped ghost/transport changes.

- IBM_CFD-incomp_CPU-OpenMP_Fortran_Hairdryer-90000rpm: completed coarse numerical feasibility; three motion ramps and aggregate results, with unresolved gap and wall errors.

Read the selected README, setup/case.json, docs/AGENT_PROMPT_KO.txt and numerical limitations. Never substitute versions silently or call coarse results validated LES.
Keep original source bytes, copyright and noncommercial-use notices. Use fresh ignored build directories.
Do not commit private CAD/STL/FN, geometry arrays, native fields/checkpoints, internal movies, executables, credentials or machine-specific paths. Keep authorized private assets in ignored private/ and runs/ folders.
Compile, test the actual IBM module and motion functions before porting. Native preflight on a new geometry requires that private geometry and is not replaced by synthetic tests. Missing fluid donors must be reported, not hidden by clipping.
The geometry function, scoped repair region and boundary setup are case-specific. A new STL requires preprocessing and domain/kinematic/geometry validation. Do not automatically start CFD, overwrite checkpoints or increase RPM based on this document; use the user's current authorization.
