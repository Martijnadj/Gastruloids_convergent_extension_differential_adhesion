# Session Notes

## Summary
- Installed Miniconda-based workflows and built the Tissue Simulation Toolkit inside the `potts-env` Qt environment.
- Organized simulation outputs under `Simulations/` with per-run subfolders and ensured git ignores the generated artefacts.
- Documented all setup and modelling steps in `READ_ME.txt` for forward-modelling reproducibility.
- Tuned the gastruloid reference parameters to match the paper (T=50, λ_F=15, γ(c,M)=5, γ(1,2)=-4) and reran the 100k-MCS simulation into `Simulations/gastruloid-as-in-paper/output/`.

## Tests / Runs
- `QT_QPA_PLATFORM=offscreen ./ce ../Simulations/gastruloid-as-in-paper/ce.par` – regenerated 1000-frame trajectory with the paper-aligned parameters (no errors).

## TODO / Next Steps
- (Done) Visual QC of the new PNG sequence confirmed cohesive symmetry breaking and elongation.
- Optional: build an animation or compute LOCO-EFA coefficients for reporting.
- Plan the Compucell3D (or other 3D CPM) port to explore volumetric behaviour.
