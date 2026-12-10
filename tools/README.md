# MIDAS tools

This folder holds companion files for building, running and post-processing MIDAS. None of them is needed to compile or run the Fortran solver.

| Folder | Contents |
|---|---|
| [`makefiles/`](makefiles/) | Makefiles for the JPL Gattaca, TACC Lonestar6 and TACC Stampede2 clusters |
| [`job_files/`](job_files/) | Example batch job scripts: Gattaca, LS6 and SKX/KNL queues, plus Valgrind and VTune profiling runs |
| [`analysis/`](analysis/) | MATLAB: plots of the per-incident-direction efficiency factors (`Q_files/Qidtable_*.dat`), in 2D and on the particle geometry (`main_plot.m`, `plot_MIDAS_Qid_fromSimPath.m`) |
| [`orientation_averaging/`](orientation_averaging/) | MATLAB: orientation-averaged 4×4 Mueller matrix from the `S_files/` of a run, on the ADDA scattering-angle axis, with built-in validation checks. See its [README](orientation_averaging/README.md) |
