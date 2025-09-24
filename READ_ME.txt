Gastruloids-POTTS_CE-DA Notes
=============================

This document captures the practical details we validated while setting up and
running the forward-modelling side of the gastruloid simulations.

1. Environment Setup
--------------------

* Install Miniconda (placed under `~/miniconda3`).
* Simulator environment (`potts-env`):
  `conda create -y -n potts-env -c conda-forge qt=5.15 libglu make pkg-config gxx_linux-64 xorg-libx11 xorg-libxext xorg-libxrender xorg-libsm mesa-libgl-devel-cos7-x86_64`
  Activate with `source ~/miniconda3/etc/profile.d/conda.sh && conda activate potts-env`.
  The `mesa-libgl*` packages plus a symlink from
  `$CONDA_PREFIX/x86_64-conda-linux-gnu/sysroot/usr/lib64/libGL.so` to
  `$CONDA_PREFIX/lib/libGL.so` avoid the missing `-lGL` linker error.
* Image-analysis environment (`gastrushape`):
  `conda create -y -n gastrushape -c conda-forge python=3.10 numpy scipy scikit-image matplotlib pandas imageio pillow tk nd2reader pims slicerator jupyterlab ipywidgets opencv`
  Activate with `conda activate gastrushape` before running scripts in
  `Analysis/Image_analysis/`.

2. Building the Tissue Simulation Toolkit (TST)
----------------------------------------------

```
conda activate potts-env
cd Tissue Simulation Toolkit
qmake CellularPotts2.pro
make -j$(nproc)
```

* Run headless or over SSH with `QT_QPA_PLATFORM=offscreen ./ce <par-file>`.
* The executable needs to be launched from inside `Tissue Simulation Toolkit`
  so it can load the shared `.dat` tables (adhesion matrices, colour tables).

3. Simulation Staging Area
--------------------------

* All runs are collected under `Simulations/`. Each simulation gets its own
  folder containing:
  - A copy of the parameter file (edited in-place to set `datadir` and `store`).
  - An `output/` directory where PNG snapshots and other artefacts land.
* `.gitignore` ignores every `Simulations/*/output/` to keep the repository
  clean while allowing parameter files to stay versioned.

4. Paper-Consistent Parameter Set
---------------------------------

To match the 2D simulations used in Fig. 2B and Fig. 4 of
de Jong et al. (2024, PLoS Comput Biol 20:e1011825), we updated
`Simulations/gastruloid-as-in-paper/ce.par` with the published values:

* Temperature `T = 50`.
* Pulling force `lambda_force = 15`.
* Adhesion matrix `J_sameType.dat` with entries:
  - `J(c,M) = 10` and `J(c,c) = 10` (surface tension γ(c,M) = 5).
  - Mixed-type entry `J(1,2) = 14` (surface tension γ(1,2) = -4).
  - These values were derived from Table 1 and the narrative around Eq. (4)
    in the manuscript.
* Other key parameters (target area/length, `lambda2 = 5`, `theta_max = 45`,
  `r_max = 2`, `t_interval = 20`, `memory = 0.99`, `frac_yellow = 0.5`) already
  matched the paper and were left unchanged.

The run produces 1,000 PNG frames (stride 100 over 100,000 MCS) in
`Simulations/gastruloid-as-in-paper/output/` while keeping the tissue cohesive.

5. Known Pitfalls & Tips
------------------------

* The repository’s default `ce.par` uses `T = 25`, `lambda_force = 20`, and
  the original `J.dat`. Those settings often fragment the tissue and deviate
  from the published benchmarks.
* The `neighbours` value in the parameter files is interpreted by TST’s
  internal mapping (`1..4 -> 4,8,20,24` neighbours). Using `neighbours = 2`
  therefore yields the intended Moore neighbourhood (8 neighbours), as
  specified in Table 1 of the paper.
* `graphics = true` simply enables the Qt pipeline; to stay headless keep
  exporting with `QT_QPA_PLATFORM=offscreen`.
* There is no 3D renderer in this code base. The single 3D result reported in
  the paper was produced with a separate implementation (their ref. [19]);
  reproducing it would require migrating these parameters into that 3D CPM
  or another tool such as CompuCell3D.

6. Post-Processing
------------------

* Convert PNG sequences to movies, e.g.
  `ffmpeg -pattern_type glob -i 'image*.png' -c:v libx264 -pix_fmt yuv420p gastruloid.mp4`.
* For shape analysis/LOCO-EFA, follow the code in
  `Analysis/Image_analysis/Gastruloid_shapes_figures.html` or port the cells
  into a new Jupyter notebook in the `gastrushape` environment.
