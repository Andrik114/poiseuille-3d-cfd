# 3D Poiseuille Flow Numerical Simulation (Navier-Stokes)

A **Fortran 90** numerical solver for the 3D incompressible Navier-Stokes equations in a rectangular duct ($6 \times 1 \times 1$), implementing Chorin's projection method on a staggered grid ($150 \times 40 \times 40$), centered finite differences with a hybrid upwind scheme ($\gamma = 0.5$), and Successive Over-Relaxation (**SOR**, $\omega = 1.82$) for the pressure Poisson equation.

## Simulation Parameters
* **Spatial domain:** $L_x = 6.0$, $L_y = 1.0$, $L_z = 1.0$
* **Computational grid:** $150 \times 40 \times 40$ cells
* **Reynolds number:** $\text{Re} = 10$
* **Time stepping:** Adaptive CFL condition ($\tau = 0.5$) up to $t_{\text{end}} = 100.0$
* **Boundary conditions:** Uniform inflow ($u = 1.0$), zero-gradient outflow, and no-slip rigid walls

## Repository Structure
* `main.f90`: Main source code containing time integration, boundary conditions, the SOR pressure solver, and data export routines.
* `P.gnp`: Gnuplot script to visualize the 2D mid-plane velocity vector field, the 3D velocity surface $u(y, z)$, and compare transverse numerical profiles against the analytical Fourier series solution.
* `CITATION.cff`: Metadata for academic software citation.

## Compilation and Execution

### 1. Compile and Run the Solver
Using Intel Fortran Compiler (`ifx`):
```bash
ifx -O3 main.f90 -o sim_poiseuille
./sim_poiseuille
```

### 2. Generate Plots
gnuplot P.gnp

## How to Cite
@software{Larios_Arzaluz_Solucionador_Numerico_3D_2026,
  author       = {Larios Arzaluz, Andrik Ivan},
  title        = {{Solucionador Numérico 3D de Navier-Stokes para Flujo de Poiseuille en Ducto Rectangular}},
  year         = {2026},
  publisher    = {GitHub},
  version      = {1.0.0},
  url          = {[https://github.com/Andrik114/poiseuille-3d-cfd](https://github.com/Andrik114/poiseuille-3d-cfd)}
}
