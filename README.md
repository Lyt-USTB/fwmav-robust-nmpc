# Robust Trajectory Generation and Tracking Control for Flapping-Wing Micro Aerial Vehicles

[![MATLAB](https://img.shields.io/badge/MATLAB-R2021b%2B-orange.svg)](https://www.mathworks.com/products/matlab.html)
[![CasADi](https://img.shields.io/badge/CasADi-3.6%2B-blue.svg)](https://web.casadi.org/)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

MATLAB code accompanying the paper *Robust Trajectory Generation and Tracking
Control for Flapping-Wing Micro Aerial Vehicles With Dynamic Constraints*
(IEEE Transactions on Robotics).

The repository provides a trajectory generator that respects the actuator and
kinematic limits of a flapping-wing platform, a wingbeat-resolved simulation
model of that platform, and four tracking controllers, including the proposed
nonlinear model predictive controller with a generalized-momentum disturbance
observer.

The vehicle is a tailless two-motor four-wing flapping-wing micro aerial
vehicle of the [Flapper Drones Nimble+](https://flapper-drones.com/) class,
mass 0.1026 kg.

---

## Contents

| Path | Contents |
| --- | --- |
| `planner/` | Bernstein-polynomial trajectory generation with obstacle and dynamic constraints |
| `simulation/` | Plant, prediction model, disturbance observer, controllers, closed-loop driver |
| `simulation/aero/` | Cycle-averaged wrench map and its interpolation |
| `simulation/aero/+fwmav/` | Blade-element aerodynamic model of the flapping wings |
| `data/` | Calibration tables, and the actuator envelope the figures draw as bounds |
| `planner/results/` | Reference trajectories produced by the generator |

---

## Requirements

| Dependency | Version | Notes |
| --- | --- | --- |
| [MATLAB](https://www.mathworks.com/products/matlab.html) | R2021b or newer | `arguments` blocks and string arrays are used |
| [CasADi](https://web.casadi.org/get/) | 3.6 or newer | MATLAB binaries; not bundled here |
| Optimization Toolbox | — | `fmincon` in the trajectory generator, `quadprog` in the MPC baseline |
| Control System Toolbox | — | `dare`, for the terminal weight the predictive controllers use |
| C compiler | optional | only for `casadi_codegen_jit` (see below) |

CasADi ships as a self-contained MATLAB package. Download the archive for your
platform from the [CasADi download page](https://web.casadi.org/get/), unpack
it, and add it to the MATLAB path:

```matlab
addpath('/path/to/casadi-3.6.x-matlab');
import casadi.*
```

The interior-point solver used by the trajectory generator
([IPOPT](https://coin-or.github.io/Ipopt/)) is included in the CasADi
distribution; no separate installation is required.

The predictor graphs can be JIT-compiled, which speeds up the predictive
controllers. It needs a C compiler on the path and is off by default; enable it
per run with

```matlab
options = paper_configuration("figure8","DOBNMPC",31031);
options.casadi_codegen_jit = true;
```

Compiling changes the arithmetic in the last digits: the figure-eight DOB-NMPC
run returns 0.072517 m compiled and 0.072408 m interpreted. The table at the
end of this file was produced with compilation on, except for the framed-wall
DOB-NMPC entry.

---

## Getting started

Download the repository, make its root folder the MATLAB working directory,
and add the source folders to the path:

```matlab
addpath(genpath('planner'));
addpath(genpath('simulation'));
```

### 1. Trajectory generation

```matlab
run_all
```

Solves the spherical-obstacle case, the framed-wall case and the gate
sequence, writes the sampled trajectories to `planner/results/`, and checks
each one against the speed, acceleration, jerk, tilt, thrust and heading-rate
limits it was solved under, which are set in `planner/planner_config.m`.

Pre-computed references are included, so this step can be skipped.

### 2. Closed-loop tracking

```matlab
options = paper_configuration("figure8","DOBNMPC",31031);
result  = run_tracking_simulation("figure8","DOBNMPC",options);
fprintf('position RMSE = %.4f m\n', result.metrics.position_rmse_m);
```

| Argument | Values |
| --- | --- |
| reference | `sphere`, `wall`, `figure8`, `spiral` |
| controller | `DOBNMPC`, `NMPC`, `MPC`, `PID` |

The references are listed in the order the paper's figures take them: `sphere`
is Fig. 8, `wall` Fig. 9, `figure8` Fig. 10 and `spiral` Fig. 11.

The returned structure carries the state history, the reference, the applied
inputs and the tracking metrics.

`paper_configuration` returns the settings the reported runs used: the
prediction horizon, the inner-loop gains, the three wingbeat notch filters, the
input-rate limits, the frequency margin, the warm-start policy, the disturbance
amplitudes and the stopping rules. Called without an options struct,
`run_tracking_simulation` falls back to its own defaults, which are a plain
starting point for your own experiments rather than the configuration behind
the numbers below.

### 3. Figures

The trajectory-generation figures need only the stored references:

```matlab
make_planner_figures
```

Each tracking figure draws all four controllers together, so the sixteen runs
have to exist before they can be drawn. The loop under
[Reproducing the comparison](#reproducing-the-comparison) produces exactly
those; with them saved under `simulation/results/`:

```matlab
make_tracking_summary
make_tracking_figures('simulation/results/summary_tracking.csv')
```

`make_tracking_summary` indexes what is in the results folder and writes the
table the second command reads. Drawing before all sixteen are there stops with
a message naming the missing run.

---

## Model

The plant integrates a wingbeat-resolved blade-element model with independent
wing phases at a fixed 0.5 ms step. The controller runs at 20 Hz on the
cycle-averaged state and predicts with a cycle-averaged wrench map
`Gamma6(u)` tabulated over the actuator inputs

```
u = [f_L, f_R, delta_p, delta_y]
```

where `f_L` and `f_R` are the left and right flapping frequencies, `delta_p`
the dihedral command and `delta_y` the yaw linkage command. Body axes are
`x_B` to the right, `y_B` forward and `z_B` up.

All four controllers share the same 0.5 ms attitude and rate inner loop, so
the comparison isolates the outer loop. The baseline denoted `PID` is an outer
cascaded PID driving that same inner loop.

The proposed controller adds a generalized-momentum disturbance observer whose
estimate enters the prediction model. The cycle-averaged map carries no
body-velocity argument, so velocity-dependent aerodynamic effects appear as a
residual that the observer absorbs.

---

## Reproducing the comparison

The paper compares the four controllers on four references under one
disturbance set applied to every run: periodic airflow, a gust over part of
each task, measurement noise, and parameter mismatch on the predictor and
observer only.

```matlab
scenarios   = ["sphere" "wall" "figure8" "spiral"];
controllers = ["PID" "MPC" "NMPC" "DOBNMPC"];

for s = scenarios
    for c = controllers
        options = paper_configuration(s,c,31031);
        r = run_tracking_simulation(s,c,options);
        fprintf('%-8s %-8s %.4f m\n', s, c, r.metrics.position_rmse_m);
    end
end
```

The scene supplies the rest: its own duration, control-step count and gust
window all come from the reference trajectory, so they cannot drift from it.

Position RMSE in metres over the whole task, which is what
`r.metrics.position_rmse_m` returns:

| Reference | PID | MPC | NMPC | DOB-NMPC |
| --- | ---: | ---: | ---: | ---: |
| Spherical obstacle | 0.2855 | 0.2103 | 0.2100 | **0.0906** |
| Framed wall | 0.2064 | 0.2594 | 0.2191 | **0.0707** |
| Figure eight | 0.2816 | 0.1894 | 0.2230 | **0.0725** |
| Spiral climb | 0.3605 | 0.2099 | 0.2782 | **0.0781** |

These are the values reported in the paper.

---

## Citation

```bibtex
@article{fwmav_robust_nmpc,
  title   = {Robust Trajectory Generation and Tracking Control for
             Flapping-Wing Micro Aerial Vehicles With Dynamic Constraints},
  journal = {IEEE Transactions on Robotics},
  year    = {2026}
}
```

---

## License

Released under the [MIT License](LICENSE).

## Acknowledgements

The optimization problems are assembled and solved with
[CasADi](https://web.casadi.org/) and [IPOPT](https://coin-or.github.io/Ipopt/).
