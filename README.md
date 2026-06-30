# Fluid Simulation in MATLAB

This project is a 2D fluid simulation that models incompressible flow around obstacles using MATLAB. The simulation is based on the Navier-Stokes equations and incorporates viscous effects, pressure fields, and boundary conditions. It includes a graphical user interface (GUI) that allows users to interactively change parameters like grid size, obstacle size, angle of attack, and displacement.

## Features
- **User Interface (UI)**: Change simulation parameters like grid size, aspect ratio, obstacle size, angle of attack (AoA), and inflow velocity.
- **2D Fluid Dynamics Simulation**: Implements a fluid simulation using pressure, velocity, and boundary condition modeling.
- **Selectable Airfoils**: Choose the section from an **Airfoil** dropdown — the tabulated **SG6043** or any **NACA 4-digit** profile (`NACA0012`, `2412`, `4412`, `6412`, `8412`), generated analytically by `airfoilLibrary`.
- **Multiple Obstacles**: Single airfoil, a **tandem-wing** (fore + aft foil) configuration, or a **sphere** (2-D cylinder). The tandem **Gap can go negative**, overlapping the two elements into a slotted **multi-element (F1-style) wing** — pair it with Stagger and Aft AoA for a main plane + flap.
- **Adjustable Inflow Velocity**: Set the freestream speed `Uin` from the GUI.
- **Live Field Visualisation**: While running, switch the background between particles only, pressure, velocity magnitude, and vorticity.
- **Stop Button**: Cleanly stop the simulation while leaving the final frame on screen (the control GUI stays open so you can re-run).
- **Lift & Drag Coefficients**: Compute C_L / C_D from the flow field and compare an AoA sweep against published SG6043 airfoil data.
- **Customizable Parameters**: Users can modify the grid size, obstacle position, and more.
- **Adjustable Viscosity (Reynolds regime)**: A viscosity slider controls flow separation. Low viscosity → near-inviscid flow with heavy trailing-edge separation, vortex shedding and almost no lift; higher viscosity → an attached boundary layer, a Kutta-like trailing-edge condition and physical lift.
- **Exact Pressure Projection**: The pressure Poisson equation is solved with a cached sparse direct (Cholesky) factorisation, so the projection is fully converged every step — cleaner pressure/force fields than the old fixed-iteration Jacobi sweep, and faster on large grids.
- **Physical External-Flow Walls**: The pressure solve treats the top/bottom and inflow as Neumann (`∂p/∂n = 0`) walls and only the right edge as a Dirichlet `p = 0` outflow. The earlier all-Dirichlet `p = 0` walls pinned the pressure along the top and bottom and suppressed the pressure difference that makes lift — they cut the airfoil lift-curve slope to about a third of its physical value. The correct walls roughly triple the slope and recover the right `C_L`-vs-AoA shape (the absolute zero-lift angle is still under-predicted; see the comparison notes).

## Gallery

All figures below are produced headlessly by [`docs/makeReadmeFigures.m`](docs/makeReadmeFigures.m) — re-run it after changing the geometry, GUI or numerics to regenerate them.

**Geometry — selectable airfoils and a slotted multi-element wing.** SG6043, the strongly cambered NACA8412, and a negative-gap tandem whose aft element overlaps the fore one into an F1-style main-plane + flap.

![Geometry gallery](docs/images/geometry_gallery.png)

**Velocity magnitude with particle streaklines — SG6043 at AoA 8°, Uin = 1.5.** The tracer particles trace the streaklines, the suction side accelerates the flow, and the wake rolls up downstream.

![Velocity magnitude with streaklines](docs/images/airfoil_velocity.png)

**Pressure and vorticity for the same run.** Leading-edge stagnation pressure and the shear layers shed into the wake.

![Pressure and vorticity](docs/images/airfoil_fields.png)

**Tandem wing — a smaller second element, below and a little behind the main.** NACA6412 main element plus a 55%-chord secondary element (stagger −16, gap +14). Velocity magnitude and vorticity. (A negative gap instead overlaps the two into a slotted F1-style multi-element wing.)

![Tandem wing flow](docs/images/tandem_velocity.png)

**Flow past a sphere (2-D cylinder).** A clean von Kármán vortex street sheds behind the bluff body, alternating sign in the vorticity field.

![Flow past a sphere](docs/images/sphere_flow.png)

**Lift/drag AoA sweep vs the published SG6043 polar.** The simulated lift-curve *slope* tracks the reference; the absolute offset is the documented teaching-grade floor (see the Aero button note below).

![Lift and drag polar versus SG6043 reference](docs/images/cl_polar.png)


---

## Table of Contents
1. [Installation](#installation)
2. [GUI and Parameters](#gui-and-parameters)
3. [How the Code Works](#how-the-code-works)


---

## Installation

1. **Clone the Repository**
   To get started, clone the repository to your local machine:
   ```bash
   git clone https://github.com/TomyCabrer/GridBasedFluidSimulation
   

2. **Open in MATLAB**
   Open MATLAB and navigate to the folder where you cloned the repository.
   Ensure that all necessary .m files and the GUI scripts are available in MATLAB's path.

3. **Running the Main Script**
   Set your MATLAB working directory to the `GridBasedFluidSimulation` folder, then run the `Main.m` script (it adds the `GUI` subfolder to the path automatically). Adjust the parameters as shown in the [GUI and Parameters](#gui-and-parameters), then press **Start Simulation**. To stop the code, close the simulation figure window.

---

   ## GUI and Parameters

The simulation includes a user-friendly graphical interface that allows you to customize the behavior of the simulation. Here’s a breakdown of the key GUI components:

1. **Angle of Attack (AoA) Slider**
   - **Function**: Adjusts the angle at which the airfoil or obstacle interacts with the incoming fluid flow.
   - **Usage**: Slide to increase or decrease the angle from -45° to 45°. A higher AoA can simulate more lift (up to stall) but may cause more drag or flow separation.

2. **Disp Up Slider**
   - **Function**: Change airfoil vertical position within the grid.
   - **Usage**: Use the slider to move the obstacle up from 0 to 60.

3. **Disp Right Slider**
   - **Function**: Change airfoil horizontal position within the grid.
   - **Usage**: Use the slider to move the object horizontally across the simulation grid from 0 to 20. 

3b. **Inflow Velocity (Uin) Slider**
   - **Function**: Sets the freestream inflow speed imposed on the left edge of the domain (grid cells per step).
   - **Usage**: Slide from 0.2 to 3. Higher values drive a faster flow; `Uin` is also used to non-dimensionalise the lift/drag coefficients.

3b2. **Viscosity Slider**
   - **Function**: Sets the kinematic viscosity, i.e. the Reynolds regime of the flow.
   - **Usage**: Slide from 0.002 to 0.2 (default `0.03`). **Low** viscosity makes the flow nearly inviscid: the boundary layer is unresolved, the flow separates massively at the trailing edge, sheds an alternating vortex street, and produces almost no lift. **Higher** viscosity thickens the boundary layer, attaches the flow, enforces a Kutta-like trailing-edge condition, and yields a physical, monotonic `C_L`-vs-AoA curve. (The explicit diffusion is stable up to `0.25`; the slider is clamped below this.)

3b3. **Airfoil Dropdown**
   - **Function**: Selects the airfoil section used by the `airfoil` and `tandem` shapes.
   - **Usage**: Pick `SG6043` (tabulated UIUC coordinates) or a NACA 4-digit section (`NACA0012`, `2412`, `4412`, `6412`, `8412`). The NACA profiles are generated analytically from the MPXX code (max camber / camber position / thickness), so the strongly cambered ones (e.g. `NACA8412`) make handy high-downforce elements for the tandem multi-element wing.

3c. **Shape Dropdown**
   - **Function**: Selects the obstacle: `airfoil` (single foil), `tandem` (fore + aft foils), or `sphere` (2-D cylinder).
   - **Usage**: The **Tandem wing** panel (Gap, Stagger, Aft AoA, Aft Size) applies when `tandem` is selected. **Aft Size** sets the second element's chord as a fraction of the main element's, so you can place a smaller secondary element below (negative Stagger) and behind (positive Gap) the main — or set a **negative Gap** to overlap the two into a slotted multi-element (F1-style) wing. The fore chord is automatically reduced to fit the domain width if needed (a warning is printed); if an element is still placed off-grid its mask is empty and a `buildObstacle:emptyMask` warning is printed. For `sphere`, the radius is derived from the obstacle size and clamped to the grid.

4. **Grid Size Dropdown**
   - **Function**: Selects the number of grid points used in the simulation representing the spatial domain.
   - **Usage**: Larger grid sizes increase the resolution of the simulation, leading to more accurate results but at the cost of more computational resources.

5. **Aspect Ratio Dropdown**
   - **Function**: Adjusts the ratio of the simulation area’s width to its height.
   - **Usage**: Choose different aspect ratios to simulate flow in differently shaped domains. For example, a higher aspect ratio allows you to simulate a longer simulation domain.

6. **Obstacle Size Dropdown**
   - **Function**: Adjusts the size of the obstacle or airfoil in the simulation.
   - **Usage**: Choose the size of the obstacle to see how different-sized objects affect the fluid flow.

7. **Simulation Preview**
   -   Displays a real-time preview of the simulation environment, reflecting any changes you make to the parameters. As you modify parameters in the GUI, the preview will update accordingly, giving you immediate feedback on how the changes will affect the simulation.

8. **Start Simulation Button**
   - **Function**: Runs the fluid simulation with the current parameters set in the GUI.
   - **During the run**: a **Display** dropdown (top-left of the simulation window) switches the background field between *Particles only*, *Pressure*, *Velocity magnitude*, and *Vorticity*; a **Stop** button (top-right) ends the run cleanly. The simulation title reports the maximum velocity and the per-body lift/drag coefficients.

9. **Aero: C_L/C_D vs SG6043 Button**
   - **Function**: Runs an angle-of-attack sweep for a single airfoil, computes the lift and drag coefficients from the flow field, and plots them against published SG6043 reference data (XFOIL, Re = 200,000).
   - **Note**: The coefficients are **qualitative**. The pressure solve now uses the physical external-flow walls (Neumann top/bottom/inflow, Dirichlet outflow), which gives a physical `C_L`-vs-AoA *slope* (roughly 3× the old all-Dirichlet-wall result). But the staircased obstacle mask and the unresolved (1-cell) boundary layer still under-capture the airfoil camber, so the zero-lift angle is shifted toward 0° and the absolute lift is low. Use the plot for relative trends (lift-curve slope, drag bucket), not absolute numbers; it will not match XFOIL.

---

   ## How the Code Works

   **Grid Initialization** 
   -   A grid of size 's x (s * ar)' is created where 's' is the grid size, and 'ar' is the aspect ratio (the ratio of width to height). The grid represents the spatial domain in which the fluid flow will be simulated.

   **Initialize Fields**
   -   The pressure 'p' and velocity fields 'u' (horizontal) and 'v' (vertical) are initialized as zero matrices of size '(s x (s * ar))'. These fields will be updated as the simulation proceeds.

   **Obstacle Definition**
   -   The obstacle is defined as a boolean matrix where each 'true' value represents a point that is part of the obstacle. The obstacle shape is derived from the airfoil coordinates, which are adjusted by the Angle of Attack (AoA) and displacement values.

   **Main Simulation Loop**
   -   The simulation runs in a loop, updating the velocity and pressure fields in each iteration. The loop continues as long as the figure window is open.

  1. **Viscous Effects (Laplacian Operator)**
  -  The Laplacian operator (∇²) is a second-order differential operator that measures how a function (in this case, the velocity field) differs from its average value in the surrounding points. In the **Navier-Stokes equations**, the Laplacian term `ν∇²u` represents **viscous forces**. The kinematic viscosity `ν` controls how fast momentum diffuses across the fluid. Higher viscosity leads to smoother flow and slower changes in velocity.
In 2D, the Laplacian of a scalar field `f(x, y)` is defined as:

            ∇²f = ∂²f/∂x² + ∂²f/∂y²

  - In the simulation, the Laplacian operator is applied to the velocity fields `u` and `v` to model viscous diffusion, making the fluid flow more realistic by reducing sharp changes in velocity. Since the simulation operates on a **discrete grid**, the Laplacian must be approximated using finite differences. The discrete form of the Laplacian at a point `(i, j)` in the grid is computed using neighboring points as follows.
 
2. **Obstacle Boundary Conditions**
  - Ensure no fluid flow through the obstacle by setting velocities and pressure to zero inside the obstacle.

3. **Solve Pressure (Direct Poisson Solve)**
  - To enforce incompressibility (a divergence-free velocity) the solver computes a pressure field satisfying the **Poisson equation** `∇²p = ∇·u`. Two things matter here:
    - **Boundary conditions.** This is an *external* flow, so the top/bottom and the inflow are treated as solid/zero-gradient boundaries with a homogeneous **Neumann** condition (`∂p/∂n = 0`), and only the right edge — the **outflow** — is held at the Dirichlet datum `p = 0`. The earlier code used `p = 0` on **all four** walls (the zero-padded stencil). Pinning the pressure along the top and bottom suppresses the pressure difference that produces lift, and it cut the airfoil lift-curve slope to about a third of its physical value. Switching the walls to Neumann roughly **triples the slope** and recovers the correct `C_L`-vs-AoA shape.
    - **Convergence.** Earlier the system was approximated with a fixed number of **Jacobi** sweeps; 100 sweeps do not converge across a domain hundreds of cells wide, leaving a large residual divergence that pollutes the pressure field and the computed forces. The code now assembles the sparse 5-point Laplacian (with the boundary conditions above) once, factorises it (Cholesky, cached per grid size), and **solves the system exactly every step** — a fully divergence-free projection, and faster than 100 sweeps on the larger default grid. (A boundary-condition-consistent Jacobi fallback remains if the direct solve is unavailable.)
  
4. **Velocity Update**
  - Use pressure gradients to update the velocity field to maintain incompressibility.
 
5. **Runge-Kutta Advection**
  - In fluid dynamics, **advection** refers to the transport of fluid properties (such as velocity, temperature, or particles) by the flow. It describes how quantities are carried by the motion of the fluid. In this simulation, particles are advected through the velocity field, and the velocity field itself is advected over time. Accurately modeling advection is essential for capturing the realistic movement of fluid and particles. The **4th-order Runge-Kutta method (RK4)** is used in the simulation to solve the advection equations. This method strikes a balance between accuracy and computational efficiency, making it suitable for fluid dynamics simulations. In the code, the RK4 method is applied to advect both particles and the velocity field, ensuring accurate particle motion and proper propagation of the velocity across the simulation grid.

6. **Lift and Drag Coefficients**
  - `computeAeroForces` integrates the surface **pressure** and **viscous skin friction** over the obstacle's boundary faces to obtain the force on the body, then non-dimensionalises it into the lift coefficient `C_L = F_y / (½ ρ U² c)` and drag coefficient `C_D = F_x / (½ ρ U² c)`, where `c` is the reference chord in grid cells, `ρ = 1`, and `U = Uin`. Surface pressure is read from the adjacent fluid cell (pressure is pinned to zero inside the body). `compareToAirfoilData` sweeps the angle of attack, time-averages the coefficients, and plots them against `sg6043Reference` (the published SG6043 polar). These coefficients are **qualitative trend indicators only** — see the caveat under the Aero button above.
  - **If `C_L` looks too small / the wake keeps shedding alternating vortices:** that is the near-inviscid regime. Lift requires circulation, and circulation is set by viscosity enforcing the Kutta condition at the trailing edge — at very low viscosity the flow simply separates and sheds instead. Raise the **Viscosity** slider (try `0.03`–`0.06`) to attach the flow and grow the lift, and use a **taller grid / smaller obstacle** so the body does not block the channel (a chord that nearly spans the domain height destroys the lift). The defaults (grid 60×300, chord 90, viscosity 0.03) are chosen to give attached flow and a sane lift slope.

### Module Overview
| File | Role |
| --- | --- |
| `Main.m` | Entry point: initialises geometry/parameters and opens the GUI. |
| `Geometry.m` | Sets the default `sim_params` and loads the default foil via `airfoilLibrary`. |
| `airfoilLibrary.m` | Named airfoil coordinates (SG6043 + NACA 4-digit generator); also feeds the GUI Airfoil dropdown. |
| `GUI/createUI.m` | Builds the control panel and routes every control through `updateSimParams`. |
| `GUI/updateSimParams.m` | Validates and stores one parameter, then refreshes the preview. |
| `GUI/updateSimulationPreview.m` | Builds and draws the obstacle preview (figure 2). |
| `buildObstacle.m` | Rasterises the obstacle mask for `airfoil` / `tandem` / `sphere` and returns per-body metadata. |
| `fluidStep.m` | One step of the semi-Lagrangian projection solver. |
| `computeLaplacian.m`, `computeDivergence.m` | Finite-difference operators used by the solver. |
| `Runge_Kutta.m` | RK4 advection of particles and the velocity field. |
| `Main_fun.m` | Animation loop, live field display, Stop button, and CL/CD readout. |
| `computeAeroForces.m` | Lift/drag coefficients from the flow field. |
| `computeVorticity.m` | Vorticity field for visualisation. |
| `sg6043Reference.m` | Published SG6043 reference polar. |
| `compareToAirfoilData.m` | AoA sweep and comparison plot. |

---

## References

**Airfoil geometry & data**
- SG6043 coordinates — UIUC Applied Aerodynamics Group, Selig airfoil database: <https://m-selig.ae.illinois.edu/ads/coord/sg6043.dat>
- SG6043 reference polar (XFOIL, Ncrit = 9, Re = 200,000) — AirfoilTools.com: <http://airfoiltools.com/polar/details?polar=xf-sg6043-il-200000>
- NACA 4-digit thickness & camber equations — Abbott, I. H. & von Doenhoff, A. E., *Theory of Wing Sections*, Dover, 1959 (original: Jacobs, Ward & Pinkerton, *NACA Report No. 460*, 1933).

**Numerical method**
- Semi-Lagrangian advection ("stable fluids") — J. Stam, *Stable Fluids*, SIGGRAPH 1999.
- Projection method for incompressible Navier–Stokes — A. J. Chorin, *Numerical Solution of the Navier–Stokes Equations*, Mathematics of Computation **22** (1968), 745–762.

> The simulated coefficients are qualitative (teaching-grade); the references are for the geometry, the published reference polar, and the underlying numerical schemes — not a validation claim. See the Aero button note above.





          

      





