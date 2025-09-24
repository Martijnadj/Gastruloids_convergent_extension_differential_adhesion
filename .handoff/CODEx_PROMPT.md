# CODEx Handoff Prompt

## Current Branch
- (Run `git branch --show-current` outside Codex to confirm.)

## Session Summary
- Built and configured the Qt-based Tissue Simulation Toolkit in the `potts-env` Conda environment.
- Structured simulation artefacts under `Simulations/` and updated `.gitignore` accordingly.
- Documented full environment + parameter workflow in `READ_ME.txt`.
- Adjusted gastruloid parameters to the paper-aligned values (`T=50`, `lambda_force=15`, custom `J_sameType.dat` with γ(c,M)=5, γ(1,2)=-4) and reran the 100k-MCS simulation.

## Outstanding Tasks
1. (Optional) Turn the verified PNG stack into an animation or extract LOCO-EFA metrics for documentation.
2. Begin planning a Compucell3D (or other 3D CPM) port to explore volumetric behaviour.

## Reference Notes
- Detailed session notes: `docs/SESSION_NOTES.md`.
- Updated runbook/documentation: `READ_ME.txt`.

## Next-Agent Instructions
- Start by reviewing `docs/SESSION_NOTES.md` for context.
- If additional analysis is required, activate the `gastrushape` env and reuse the scripts in `Analysis/Image_analysis/`.
- Keep the simulation outputs ignored by git; only version new parameter files or docs.
