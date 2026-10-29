# TP-GURIS

**TP-GURIS** (*Test Particle Guiding-center Unified Relativistic Integrator for MHD Simulations*) is a Fortran code for test-particle transport in prescribed three-dimensional electromagnetic fields. The current implementation follows guiding-center variables, not the full gyromotion around the magnetic field.

This document describes the code as it exists now, including the recent reconstruction of the electric field from the plasma velocity and `curl(B)`.

## 1. What the program does

The executable reads a Fortran namelist, creates or loads a uniformly spaced Cartesian grid, initializes an ensemble of particles, and advances every active particle with a second-order Runge-Kutta guiding-center step.

The particle state is

```text
x, y, z, vpar, mu, active
```

where `vpar` is the parallel velocity and `mu` is the magnetic moment. The diagnostic energy is

```text
E_kin = 0.5 * m * vpar**2 + mu * |B|
```

The code does not resolve the cyclotron orbit. The word "relativistic" in the project name is historical; the present equations use the non-relativistic guiding-center expressions and only report speeds larger than the speed of light.

## 2. Execution pipeline

`src/main.f90` performs the following operations:

1. Read `input.nml`, or a different namelist passed as the first command-line argument.
2. Select a field source: `analytic`, `dipole`, `loop`, or `file`.
3. Compute grid diagnostics: `|B|`, the unit vector `bhat`, `grad(|B|)`, and the field-line curvature `kappa = (bhat . grad) bhat`.
4. Seed Fortran's random generator and initialize particles.
5. Compute initial energies and, when requested, open trajectory, energy-time, velocity-time, and field files.
6. Advance particles in parallel with OpenMP for `nsteps` steps.
7. Apply the selected boundary condition, recompute final diagnostics, report superluminal speeds, and write output tables.

The module responsibilities are:

| Module | Responsibility |
| --- | --- |
| `mod_config` | Namelist type, defaults, reading, and configuration report. |
| `mod_grid` | Base and derived grid storage and uniform coordinates. |
| `mod_fields_analytic` | Uniform, dipole, and loop analytic fields. |
| `mod_reader` / `mod_reader_txt` | Dispatch and loading of TXT/DAT field files. |
| `mod_derived_fields` | Grid derivatives, `|B|`, `bhat`, curvature, and an electric-field helper. |
| `mod_cic` | Trilinear Cloud-in-Cell sampling and in-cell derivatives. |
| `mod_particles` | Particle allocation and initial position/velocity distributions. |
| `mod_evolution_guiding_center` | Guiding-center velocities, mirror force, and RK2 integration. |
| `mod_boundary` | Periodic wrapping or particle removal at the domain boundary. |
| `mod_diagnostics` | Energies, total speeds, active-particle count, and superluminal report. |
| `mod_output` | Final tables, histograms, field dumps, and time evolution files. |

## 3. Physics implemented

At a sampled particle position, the code builds the electric field from the values loaded into the grid:

```text
E_ideal = -V_plasma x B
E_res   = eta_magnetic * curl(B)
E       = E_ideal + E_res
```

For `field_source = "file"`, the same reconstruction is performed at every
grid node before writing `gc_txt_fields.dat`. The particle sampler then
reconstructs the field at the particle position using interpolated `B` and
`V_plasma` and locally computed derivatives.

`mod_cic` interpolates `B` and the plasma velocity trilinearly, computes component derivatives inside the cell, and derives `curl(B)`, `grad(|B|)`, and `kappa`. The guiding-center velocity is the sum of the enabled components:

```text
v = v_parallel * bhat + v_ExB + v_gradB + v_curvature
```

The parallel acceleration is

```text
dvpar/dt = (q/m) * (E . bhat) - (mu/m) * (bhat . grad(|B|))
```

The terms can be independently enabled with `use_parallel_motion`, `use_exb_drift`, `use_gradb_drift`, `use_curvature_drift`, and `use_mirror_force`. `exb_factor` scales only the ExB drift.

## 4. Field sources

Set `field_source` in `input.nml` to one of these values:

| Value | Behavior |
| --- | --- |
| `analytic` | Constant `B` and `E` from `bx0...ez0`. |
| `dipole` | Analytic dipole centered at the center of the configured box, using `dipole_B0` and `dipole_rT`; `E` is set from `ex0...ez0`. |
| `loop` | Loop-like axial and azimuthal magnetic field using `B0_loop`, `L0`, and the two z regions; if `electric_loop` is true, `E = eta_magnetic * curl(B)`, otherwise it uses `ex0...ez0`. |
| `file` | Reads a complete uniform grid with `file_type = "txt"` or `"dat"`. |

### TXT/DAT input format

The reader requires exactly `nx * ny * nz` data rows. Blank lines and lines beginning with `#` are ignored. Rows must be ordered with x changing fastest, then y, then z:

```python
for z in zgrid:
    for y in ygrid:
        for x in xgrid:
            write(x, y, z, Bx, By, Bz, Vplasx, Vplasy, Vplasz)
```

`data_new.py` genera el archivo en este orden (`x` más rápido, después `y` y
finalmente `z`). El lector de GURIS también valida las coordenadas explícitas
de cada fila al asignarlas a la grilla, por lo que el resultado no depende de
que el archivo conserve ese orden.

The nine columns consumed by the Fortran reader are:

```text
x y z Bx By Bz Vplasx Vplasy Vplasz
```

The coordinate values in the rows are read but the grid coordinates are rebuilt from `xmin...zmax`. The three last columns are interpreted as plasma velocity in `m/s`, not as an externally supplied electric field. `E` is reconstructed later as described above. The helper script currently calls those columns `Ex Ey Ez`, so files generated by it are compatible by position but those values are treated by Fortran as `Vplasx Vplasy Vplasz`.

## 5. Particle initialization

`npart = 1` selects a deterministic calibration particle: for a dipole it starts at `4 * dipole_rT` on the equatorial plane; otherwise it starts at `(0.5, 0, 0)`, with speed `3.078e7 m/s` and pitch angle 30 degrees.

For `npart > 1`, `particle_position_mode` selects:

| Mode | Initial positions |
| --- | --- |
| `1` | Uniform random distribution in the whole Cartesian domain. |
| `2` | Uniform-in-volume cylinder centered in x-y, with radius `particle_cylinder_radius` and z limits `particle_cylinder_zmin/zmax`. If the limits are invalid or non-positive, the full grid z range is used. |

The thermal velocity width is `sqrt(2 * kb * temperature / m_particle)`. `vpar` and two perpendicular velocity components are sampled from Gaussian distributions; `mu` is then computed from the local magnetic field. The seed is controlled by `random_seed`.

## 6. Configuration reference

All runtime parameters belong to the `run_config` namelist in `input.nml`.

| Group | Parameters |
| --- | --- |
| Source | `field_source`, `file_type`, `field_file` |
| Grid | `nx`, `ny`, `nz`, `xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax` |
| Uniform field | `bx0`, `by0`, `bz0`, `ex0`, `ey0`, `ez0` |
| Dipole | `dipole_B0`, `dipole_rT` |
| Loop | `B0_loop`, `rho`, `phi`, `L0`, `E0_loop`, `electric_loop`, `eta_magnetic`, `loop_azimuthal_zmin_1`, `loop_azimuthal_zmax_1`, `loop_azimuthal_zmin_2`, `loop_azimuthal_zmax_2`, `loop_azimuthal_factor_1`, `loop_azimuthal_factor_2` |
| Particles | `q_particle`, `m_particle`, `kb`, `npart`, `nsteps`, `dt`, `temperature` |
| Injection | `particle_position_mode`, `particle_cylinder_radius`, `particle_cylinder_zmin`, `particle_cylinder_zmax` |
| Physics | `use_parallel_motion`, `use_exb_drift`, `use_gradb_drift`, `use_curvature_drift`, `use_mirror_force`, `exb_factor` |
| Boundaries | `boundary_condition` |
| Output | `output_dir`, `output_prefix`, `nbins_energy`, `random_seed` |
| Time series | `write_trajectories`, `trajectory_stride`, `trajectory_npart`, `trajectory_nids`, `trajectory_ids` |

`boundary_condition = "periodic"` wraps every coordinate back into the domain. Any other value uses removal behavior: a particle is marked inactive after it leaves the box. Time-series output tracks the first `trajectory_npart` particles unless `trajectory_nids > 0`, in which case the explicit entries in `trajectory_ids` are used.

## 7. Build and run

Requirements are GNU Fortran, GNU Make, Python 3, NumPy, and Matplotlib. `environment.yml` describes the Conda environment used by the project.

From the repository root:

```bash
# Build with OpenMP (default)
make

# The Makefile exposes OMP=0, but the current main program still links
# omp_lib unconditionally, so the serial variant currently fails at link time.

# Run the default namelist
./gc_particles

# Run another namelist
./gc_particles path/to/other_input.nml
```

The checked-in `input.nml` is configured for the external file
`../karampelas/karampelas_B_Vplas_data.txt`; that dataset is not included in this repository. Before running the default namelist, provide that file at the configured path or change `field_source` to an analytic source (or create a compatible local TXT file and update `field_file`).

The executable reports the maximum available OpenMP threads. Select the runtime thread count with, for example:

```bash
OMP_NUM_THREADS=8 ./gc_particles
```

The Makefile also provides:

```bash
make ufields     # creates fields/uniform.txt
make plotdipole  # plots fields/dipole.txt in 3D
make plotdipole2d
make plot         # runs plot_energy_loglog.py
make clean       # removes build/ and gc_particles
make distclean   # removes output/
```

The current `run` rule depends on a target named `fields`, but the Makefile defines `ufields` instead. Use the explicit commands above, or fix that target before relying on `make run`. Likewise, `OMP=0` is exposed by the Makefile but is not currently linkable because `main.f90` unconditionally uses `omp_lib`; OpenMP should be considered required until that code path is separated.

## 8. Output files

The program creates `output_dir` automatically. With the default prefix, the main files are:

| File | Columns |
| --- | --- |
| `gc_txt_particles_final.dat` | `id x y z vpar mu active` for active particles still inside the domain. |
| `gc_txt_energy_table.dat` | `id E_initial E_final active` for every particle. |
| `gc_txt_energy_histogram.dat` | `E_center(log) N_initial N_final`, with `nbins_energy` logarithmic bins. |
| `gc_txt_velocity_final.dat` | `id speed_final speed_over_c superluminal active`. |
| `gc_txt_fields.dat` | `x y z Bx By Bz Ex Ey Ez` for every grid point, when fields are written. |
| `gc_txt_trajectories.dat` | `step time id x y z vpar mu active`, when `write_trajectories` is true. |
| `gc_txt_energy_v_time.dat` | `id step time E_kin E_par E_perp E_drift`, when trajectories are enabled. |
| `gc_txt_velocity_v_time.dat` | `id step time vpar vexb vgradb vcurv vdrift vtotal`, when trajectories are enabled. |

The initial and final energies are the guiding-center diagnostic energy, not the kinetic energy reconstructed from the total drift velocity. The velocity diagnostic separately records ExB, grad-B, curvature, and total guiding-center speeds.

## 9. Python visualization tools

Run these commands from the repository root after generating compatible input/output files:

```bash
# Inspect available field files or plot a slice
python3 scripts/plot_field.py --list
python3 scripts/plot_field.py --file fields/dipole.txt --plane xz
python3 scripts/plot_field.py --file fields/dipole.txt --plane 3d --step3d 7

# Energy distributions and log-log distribution
python3 scripts/plot_energy_loglog.py

# Energy versus time; requires write_trajectories = .true.
python3 scripts/plot_energy_time.py --energy total --id 1

# Velocity and drift histories; requires velocity_v_time output
python3 scripts/plot_velocity.py --particle-id 1
```

Las vistas 2D (`xy`, `xz`, `yz`) se guardan automáticamente en `output/` como
dos figuras independientes: una para el campo magnético y otra para el campo
eléctrico. En el corte `xz`, `x` es el eje horizontal y `z` el vertical. Se
puede elegir la magnitud o una componente para cada campo:

```bash
python3 scripts/plot_field.py --file output/gc_txt_fields.dat --plane xz \
  --magnetic-quantity magnitude --electric-quantity z
```

La región de inyección se muestra por defecto y sus parámetros pueden ajustarse
con `--injection-radius`, `--injection-zmin` y `--injection-zmax`.

`plot_field.py` accepts nine-column field dumps (`x y z Bx By Bz Ex Ey Ez`) and eleven-column files that additionally contain `|B|` and `|E|`. The notebook `scripts/plot_particles_xyz.ipynb` reads `output/gc_txt_particles_final.dat` and plots final positions, projections, histograms, and projected densities. Open it from the `scripts/` directory and set its `data_dir` to `../output` as needed.

## 10. Limitations and extension points

* The Fortran reader assumes a regular Cartesian grid and exactly `nx * ny * nz` rows.
* CIC uses first-order trilinear interpolation and direct cell indexing; non-uniform grids require a different coordinate search.
* AMR data should be resampled onto a uniform Cartesian grid before entering this code.
* Field-file coordinates are not used to infer grid limits or spacing; those values come from the namelist.
* The full particle gyro-orbit, relativistic momentum, radiation losses, and collisions are not implemented.
* `compute_electric_field` exists as a grid-level helper, but the production particle sampling path computes the electric field inside `cic_sample_fields`.
* Verify units consistently. The default constants are SI; normalized or cgs input requires corresponding changes to `q_particle`, `m_particle`, `eta_magnetic`, fields, velocities, and domain coordinates.

## English summary

GURIS is an OpenMP-enabled Fortran guiding-center test-particle integrator. It supports analytic uniform, dipole, and loop fields plus uniform-grid TXT/DAT input. File input contains `x y z Bx By Bz Vplasx Vplasy Vplasz`; the electric field is reconstructed as `-Vplas x B + eta_magnetic curl(B)`. Particles are initialized thermally or in a deterministic calibration mode, advanced with RK2, sampled with trilinear CIC, and written to energy, velocity, trajectory, field, and final-state tables.

Build with `make`, run with `./gc_particles`, and pass a different namelist as the first argument when needed. Use `OMP_NUM_THREADS` to control parallel execution. Python scripts in `scripts/` provide field, energy, velocity, and particle-position visualizations. The main current caveats are the uniform-grid assumption, non-relativistic equations, and the stale `make run` dependency on an undefined `fields` target.
