# Robust Trajectory Generation and Control for Flapping-Wing Micro Aerial Vehicles With Dynamic Constraints

<p>
  <a href="https://doi.org/10.1109/TRO.2026.3766753"><img src="https://img.shields.io/badge/IEEE%20T--RO-2026-00629B.svg" alt="IEEE T-RO 2026" height="20"></a>
  <a href="https://doi.org/10.1109/TRO.2026.3766753"><img src="https://img.shields.io/badge/DOI-10.1109%2FTRO.2026.3766753-007ec6.svg" alt="DOI" height="20"></a>
  <!-- Uncomment the Video badge below once the YouTube flight video is uploaded:
  <a href="https://youtu.be/YOUR_VIDEO_ID"><img src="https://img.shields.io/badge/Video-Flight%20Demo-FF0000.svg?logo=youtube&logoColor=white" alt="Flight Demo Video" height="20"></a>
  -->
  <a href="https://www.mathworks.com/products/matlab.html"><img src="https://img.shields.io/badge/MATLAB-R2021b%2B-orange.svg" alt="MATLAB R2021b+" height="20"></a>
  <a href="https://web.casadi.org/"><img src="https://img.shields.io/badge/CasADi-3.5.5%2B-blue.svg" alt="CasADi 3.5.5+" height="20"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-green.svg" alt="License: MIT" height="20"></a>
</p>

**Authors:** Yuting Liu, Zhijie Liu\*, Zhongqi Lu, Wei He\*, and Chenguang Yang (*\*Corresponding authors*)

Official MATLAB implementation of **"Robust Trajectory Generation and Control for Flapping-Wing Micro Aerial Vehicles With Dynamic Constraints"** (*IEEE Transactions on Robotics*, 2026; DOI: [`10.1109/TRO.2026.3766753`](https://doi.org/10.1109/TRO.2026.3766753)).

This repository provides an integrated wingbeat-aware aerodynamic modeling, differential-flatness trajectory generation, and disturbance-observer-based nonlinear model predictive control (**DOB-NMPC**) framework enabling agile, wind-resilient autonomous flight for a dual-motor, four-wing tailless flapping-wing micro aerial vehicle (FWMAV) of the [Flapper Nimble+](https://flapper-drones.com/) class ($m = 102.6\text{ g}$, wingspan $0.490\text{ m}$).

<!-- Flight Demo Video Slot:
     In the GitHub web editor, drag and drop the lightweight (<10 MB) sped-up 3-way gate-crossing MP4 clip here to embed a native inline video player, and optionally add a YouTube full-video link below it. -->

<p align="center">
  <img src="docs/experiment_arena.jpg" alt="Real-World Ring-Gate Traversal Arena" width="80%">
</p>

<p align="center">
  <img src="docs/framework.png" alt="Integrated Modeling, Trajectory Generation, and Physical-Input DOB-NMPC Framework" width="100%">
</p>

---

## Key Highlights

- **Control-Oriented Aerodynamic & Dynamic Model**: Establishes a wingbeat-resolved quasi-steady blade-element model (BEM) for independently driven left and right wing pairs. Phase averaging over each wing pair yields a six-component actuation map $\boldsymbol\Gamma_6(\boldsymbol u)$ to the mean aerodynamic wrench—retaining transverse aerodynamic forces—paired with a motion-induced wrench $\boldsymbol w_m^B$ and a lumped residual wrench $\boldsymbol w_D^B$.
- **Differential-Flatness Trajectory Generation**: Exploits the differential flatness of a reduced-order cycle-averaged model to jointly optimize 3-D position, heading, and segment durations as Bernstein polynomials under kinodynamic, actuator, and obstacle constraints.
- **Physical-Input DOB-NMPC with ISpS Guarantee**: Directly optimizes the four physical actuator commands $\boldsymbol u = [f_L, f_R, \delta_p, \delta_y]^\top$ through $\boldsymbol\Gamma_6(\boldsymbol u)$, while a generalized-momentum observer estimates the lumped residual wrench online to compensate unmodeled aerodynamics, parameter perturbations, and external wind disturbances.
- **Unified Closed-Loop Benchmark**: Provides a reproducible $0.5\text{ ms}$ wingbeat-resolved simulation environment evaluating **PID**, **LTV-MPC**, **NMPC**, and **DOB-NMPC** across obstacle-avoidance and agile-maneuver scenarios under periodic airflow, step gusts, sensor noise, and model mismatch.

---

## Repository Structure

```text
fwmav-robust-nmpc/
├── setup.m                     # Configure MATLAB paths and verify dependencies
├── run_benchmarks.m            # Reproduce the 4x4 benchmark table and figures
├── CITATION.cff                # Machine-readable citation metadata
├── LICENSE                     # MIT License
├── docs/                       # Architecture diagram and result previews
├── data/                       # Actuator bounds and effectiveness calibration tables
│   ├── derived_limits.csv
│   └── calibration/
├── planner/                    # Differential-flatness Bernstein trajectory generator
│   ├── run_all.m               # Unit tests + all trajectory generation cases
│   ├── planner_config.m        # Vehicle limits, obstacle geometry, and NLP weights
│   ├── seeds/                  # Reference warm-start seeds for obstacle scenarios
│   └── results/                # Precomputed reference trajectories (*_trajectory_final.csv)
└── simulation/                 # Wingbeat-resolved plant, observer, controllers, and plotting
    ├── paper_configuration.m   # Exact option set reproducing the paper's benchmarks
    ├── simulation_config.m     # Shared physical, aerodynamic, and cost parameters
    ├── run_tracking_simulation.m
    ├── make_planner_figures.m
    ├── make_tracking_summary.m
    ├── make_tracking_figures.m
    └── aero/                   # Six-component actuation map Gamma6 LUT and +fwmav BEM package
```

---

## Prerequisites & Setup

| Dependency | Version | Purpose |
| :--- | :--- | :--- |
| [MATLAB](https://www.mathworks.com/products/matlab.html) | R2021b or newer | Core runtime (`arguments` blocks and string arrays) |
| [CasADi](https://web.casadi.org/get/) | 3.5.5 or newer | Symbolic NLP construction, SQP, and bundled [IPOPT](https://coin-or.github.io/Ipopt/) solver |
| Optimization Toolbox | — | `lsqnonlin` trim solver and `quadprog` for the LTV-MPC baseline |
| Control System Toolbox | — | `dare` for computing the NMPC terminal weight matrix $\boldsymbol P$ |
| C Compiler *(optional)* | — | Enables CasADi C codegen JIT acceleration (`casadi_codegen_jit = true`) |

1. Download the CasADi MATLAB binary archive for your platform from the [CasADi download page](https://web.casadi.org/get/) and extract it locally (IPOPT is bundled with CasADi).
2. Clone this repository and initialize the MATLAB environment from the repository root:

```matlab
setup('/path/to/casadi-matlab');
```

If CasADi is already on your MATLAB path, simply run `setup()`.

---

## Quick Start

### 1. Trajectory Generation

Run the planner unit tests and generate the spherical-obstacle, open-wall, and ring-gate reference trajectories:

```matlab
run_all
```

This verifies the Bernstein derivative/time-scaling operators, solves the trajectory optimization problems under the kinodynamic and clearance bounds in `planner/planner_config.m`, and writes the verified outputs to `planner/results/`. Precomputed reference trajectories (`*_trajectory_final.csv`) are included in `planner/results/`, so you may proceed directly to closed-loop tracking if desired.

### 2. Single Closed-Loop Tracking Simulation

Run any scenario–controller pair using the exact benchmark configuration reported in the paper:

```matlab
options = paper_configuration("figure8", "DOBNMPC", 31031);
result  = run_tracking_simulation("figure8", "DOBNMPC", options);
fprintf('Position RMSE = %.4f m | Attitude RMSE = %.2f deg\n', ...
    result.metrics.position_rmse_m, result.metrics.attitude_rmse_deg);
```

| Parameter | Available Values | Correspondence in Paper |
| :--- | :--- | :--- |
| `scenario` | `"sphere"`, `"wall"`, `"figure8"`, `"spiral"` | Spherical Obstacle (Fig. 8), Open-Wall Obstacles (Fig. 9), 8-Shaped (Fig. 10), Spiral Ascent (Fig. 11) |
| `controller` | `"DOBNMPC"`, `"NMPC"`, `"MPC"`, `"PID"` | Proposed DOB-NMPC and comparative baselines |

- `paper_configuration` supplies the benchmark settings from Section VI of the article (prediction horizon $N_p = 20$, sampling period $T_s = 50\text{ ms}$, inner-loop gains, wingbeat notch filters, actuator slew limits, frequency margin, and disturbance profile).
- Calling `run_tracking_simulation(scenario, controller)` without `options` uses the baseline defaults defined in `simulation/simulation_config.m`.
- To enable optional C-compiler JIT acceleration for the CasADi predictor graph, set `options.casadi_codegen_jit = true`.

### 3. Reproducing the Full Comparison & Paper Figures

To reproduce all 16 benchmark runs (4 scenarios $\times$ 4 controllers), index the saved results, and generate the trajectory-generation (`Fig. 6`–`Fig. 7`) and tracking-comparison (`Fig. 8`–`Fig. 11`) figures:

```matlab
summary_table = run_benchmarks("GenerateFigures", true);
```

You can also invoke figure generation independently once the runs are stored under `simulation/results/`:

```matlab
make_planner_figures();
make_tracking_summary();
make_tracking_figures('simulation/results/summary_tracking.csv');
```

---

## Modeling & Control Overview

- **Wingbeat-Resolved Plant**: Integrates the 6-DoF rigid-body dynamics coupled with the quasi-steady blade-element model (`simulation/aero/+fwmav/`) via fourth-order Runge–Kutta at $h = 0.5\text{ ms}$ with independent left and right wingbeat phases $(\chi_L, \chi_R)$. The body frame $S_B$ uses $x_B$ right, $y_B$ forward, and $z_B$ up.
- **Physical Actuator Command**:
  $$\boldsymbol u = [f_L,\, f_R,\, \delta_p,\, \delta_y]^\top \in \mathcal U$$
  where $f_L, f_R \in [1.53, 17.48]\text{ Hz}$ are the left and right flapping frequencies and $\delta_p, \delta_y \in [-45^\circ, 45^\circ]$ are the pitch and yaw wing-root deflections.
- **Cycle-Averaged Prediction & Residual Compensation**: The outer-loop predictive controller runs at $20\text{ Hz}$ ($T_s = 50\text{ ms}$, $N_p = 20$) using the tabulated six-component cycle-averaged actuation map $\boldsymbol\Gamma_6(\boldsymbol u)$ (`simulation/aero/Gamma6_LUT_wide45_chordneg.mat`) and the motion-induced wrench $\boldsymbol w_m^B$. A generalized-momentum observer estimates the lumped residual wrench $\hat{\boldsymbol w}_D^B$—capturing omitted unsteady aerodynamic effects, parameter mismatch, and external wind disturbances—and feeds it forward into the NMPC prediction model.
- **Fair Baseline Comparison**: All four controllers share the same reference trajectory, state estimate, actuator calibration, saturation limits, $0.5\text{ ms}$ attitude/rate inner loop, and coupled disturbance realization (low-frequency periodic airflow of $0.15\text{ m/s}$, superposed step gusts, Gaussian measurement noise, and up to $8\%$ mass/inertia/aerodynamic parameter perturbations).

---

## Benchmark Results

### Simulation Comparison (Paper Table III)

Quantitative tracking accuracy and computational efficiency across the four simulation scenarios under coupled periodic airflow, step gusts, measurement noise, and parameter perturbations:

| Scenario | Metric | PID | MPC | NMPC | **DOB-NMPC (Ours)** |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Spherical Obstacle** | Position RMSE (m) | 0.2855 | 0.2103 | 0.2100 | **0.0906** |
| | Mean Proc. Time / Step (ms) | 0.17 | 24.76 | 39.04 | **40.91** |
| **Open-Wall Obstacles** | Position RMSE (m) | 0.2064 | 0.2594 | 0.2191 | **0.0707** |
| | Mean Proc. Time / Step (ms) | 0.14 | 29.34 | 42.38 | **42.93** |
| **8-Shaped** | Position RMSE (m) | 0.2816 | 0.1894 | 0.2230 | **0.0725** |
| | Mean Proc. Time / Step (ms) | 0.26 | 25.95 | 44.65 | **45.27** |
| **Spiral Ascent** | Position RMSE (m) | 0.3605 | 0.2099 | 0.2782 | **0.0781** |
| | Mean Proc. Time / Step (ms) | 0.13 | 25.13 | 43.55 | **46.81** |

Across all four scenarios, **DOB-NMPC** maintains position RMSE below $0.10\text{ m}$ (reducing position RMSE by **56.8%–72.7%** relative to MPC and NMPC) while keeping mean per-step solve time within the $50\text{ ms}$ control interval.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="docs/tracking_sphere.png" alt="Spherical Obstacle Tracking" width="100%"><br>
      <sub><b>Spherical Obstacle Avoidance (Fig. 8a)</b></sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/tracking_figure8.png" alt="3-D Figure-Eight Tracking" width="100%"><br>
      <sub><b>3-D Figure-Eight Maneuver (Fig. 10a)</b></sub>
    </td>
  </tr>
</table>

### Real-World Flight Validation (Paper Table IV)

The proposed framework is validated in real-world indoor flights inside a $120\text{ Hz}$ multicamera motion-capture arena under continuous wind gusts. Whereas standard NMPC drifted laterally and contacted a circular gate edge under gusts, **DOB-NMPC** cleared all three circular gates cleanly and substantially improved tracking precision in both tasks:

| Task | Metric | PID | MPC | NMPC | **DOB-NMPC (Ours)** |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Ring-Gate Traversal** | Position RMSE (m) | 0.9350 | 0.7294 | 0.5329 | **0.4840** |
| | Heading RMSE (deg) | 27.59 | 68.47 | 17.85 | **14.05** |
| **Spiral Ascent** | Position RMSE (m) | 1.1510 | 1.3182 | 0.6276 | **0.4536** |
| | Heading RMSE (deg) | 10.42 | 28.12 | 22.47 | **11.84** |

<table>
  <tr>
    <td align="center" width="50%">
      <img src="docs/real_flight_gate_crossing.jpg" alt="Real-World Ring-Gate Traversal under Wind Gusts" width="100%"><br>
      <sub><b>Ring-Gate Traversal under Wind Gusts (Fig. 14a)</b></sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/real_flight_spiral_ascent.jpg" alt="Real-World Agile Spiral Ascent under Wind Gusts" width="100%"><br>
      <sub><b>Agile Spiral Ascent under Wind Gusts (Fig. 15a)</b></sub>
    </td>
  </tr>
</table>

---

## Citation

If you find this codebase or the accompanying article useful in your research, please cite:

```bibtex
@article{liu2026robust,
  author  = {Liu, Yuting and Liu, Zhijie and Lu, Zhongqi and He, Wei and Yang, Chenguang},
  title   = {Robust Trajectory Generation and Control for Flapping-Wing Micro Aerial Vehicles With Dynamic Constraints},
  journal = {IEEE Transactions on Robotics},
  year    = {2026},
  doi     = {10.1109/TRO.2026.3766753}
}
```

Machine-readable citation metadata is also provided in [`CITATION.cff`](CITATION.cff) (supported directly by GitHub's *"Cite this repository"* button).

---

## Acknowledgements

The nonlinear optimization problems are formulated and solved using [CasADi](https://web.casadi.org/) and [IPOPT](https://coin-or.github.io/Ipopt/).

## License

This project is released under the [MIT License](LICENSE).
