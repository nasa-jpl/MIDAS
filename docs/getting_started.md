# Getting Started with MIDAS

This section helps the user install and set up the MIDAS code and run their first simulation. The user can also start with the file [MIDAS_Overview_5-2026.pdf](../userguides/MIDAS_Overview_5-2026.pdf) under [`userguides/`](../userguides/) for a general overview of MIDAS, its installation and start-up examples.  

## Prerequisites
- FORTRAN compiler (Intel `ifort`/`ifx` recommended)
- MPI library (e.g., Intel MPI, OpenMPI)
- MATLAB (optional — needed only for input preparation and output visualization)

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/nasa-jpl/MIDAS.git
   ```

2. Select the makefile for your cluster from [`tools/makefiles/`](../tools/makefiles/) (JPL Gattaca, TACC Lonestar6, TACC Stampede2), copy it to the [`src/`](../src/) folder, and update the compiler and MKL library paths for your system.

3. Load the required compiler and MPI modules. The names depend on the cluster, for example:
   ```bash
   module load comp/intel/2021.7.0
   module load mpi/impi/2021.7.0
   ```

4. Compile the FORTRAN code and build the `midas` executable, as shown below with the Gattaca makefile. The `modules` target compiles the Fortran modules first:
   ```bash
   cd MIDAS/src
   make -f Makefile_Gattaca clean
   make -f Makefile_Gattaca modules
   make -f Makefile_Gattaca
   ```

5. Copy the executable to an example run directory and submit its job script (SLURM):
   ```bash
   cp midas ../examples/Run_Sims_<name>/
   cd ../examples/Run_Sims_<name>
   sbatch job_MIDAS_compute        # job_MIDAS_JPL_compute in Run_Sims_Sphere
   ```

## Running the Examples

A set of `Run_Sims_*` folders is provided in the [`examples/`](../examples/) directory to help first-time users get started. Each example folder contains a ready-to-use input set.

The submitted job will use the input files in the following structure:

```
Run_Sims_<name>/
├── midas                    ← compiled executable
├── job_MIDAS_compute        ← job submission script
└── inputs/
    ├── Simulation_data.dat  ← main configuration file
    ├── shape.dat            ← particle geometry (if applicable)
    └── diel/
        └── <m_files>        ← refractive index files
```

More example job files, for the JPL Gattaca, TACC Lonestar6 and TACC Stampede2 (SKX/KNL) clusters, are available under [`tools/job_files/`](../tools/job_files/).
See the [Usage](usage.md) page for a detailed description of each input file.
