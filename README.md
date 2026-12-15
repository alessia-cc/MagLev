# MagLev — Magnetic Levitation Control - Semester Project

Control of a single-electromagnet magnetic levitation system (Inteco MagLev) developed for the Mechatronics laboratory at Politecnico di Milano.
A steel ball is levitated below an electromagnet. Its vertical position is measured by an optical sensor, and the coil is driven by a PWM control signal.

The repository contains the identified model of the plant, a family of controllers (gain-scheduled LQR, LQR with state observers, fixed-gain PID), and the Simulink models used both in simulation and on the physical test bench. The full description of the project is in [`Report_MagLev.pdf`](Report_MagLev.pdf), while the file [`Slides_MagLev.pptx`](Report_MagLev.pptx) contains a shorter overview and the videos of several tests performed.

---

## Repository structure

The `LQR/` and `PID/` folders are **self-contained**: each one includes the identified coefficients, the identification data and script, and the controller files, so it can be run on its own.

```
.
├── LQR/
│   ├── Coefficients/                   # Identified model parameters
│   │   ├── line_coeffs.mat             # ki, ci     -> coil current vs. control input
│   │   ├── poly_coeffs.mat             # p          -> dL/dx(x), 4th-order polynomial
│   │   └── L_poly_coeffs.mat           # p_L, R_est -> L(x), 5th-order polynomial, coil resistance
│   ├── Current_transient_measurements/ # Coil current transients for the identification of L(x)
│   │   └── fi_induttanza1.mat ... fi_induttanza5.mat
│   ├── Noise_measurements/             # Sensor noise recordings (ball at rest)
│   │   ├── noise_analysis.m            # Noise analysis script
│   │   ├── sensor_noise2.mat
│   │   └── sensor_noise3.mat
│   ├── parameter_estimation.m          # Parameter identification script
│   ├── LQR_controller.m                # Equilibria, linearization, LQR, EKF and observer setup, plots
│   ├── LQR_gainsched.slx               # Gain-scheduled LQR
│   ├── LQR_EKF_gainsched.slx           # Gain-scheduled LQR + Extended Kalman Filter
│   └── LQR_LUENBERGER_gainsched.slx    # Gain-scheduled LQR + Luenberger observer
├── PID/
│   ├── Coefficients/                   # Same identified parameters as LQR/Coefficients
│   ├── Current_transient_measurements/ # Same identification data as LQR/
│   │   └── fi_induttanza1.mat ... fi_induttanza5.mat
│   ├── parameter_estimation.m          # Parameter identification script
│   ├── PID_controller.m                # Fixed-gain PID design around a single equilibrium
│   └── PID_simple.slx                  # PID Simulink model
├── Report_MagLev.pdf                   # Project report
├── .gitignore
└── README.md
```

---

## Plant model

State vector: `x = [x1; x2; x3]` = [ball position (m, measured downward from the electromagnet), velocity (m/s), coil current (A)].
Input: `u ∈ [0.06, 1]` (PWM duty cycle, dimensionless).

```
x1_dot = x2
x2_dot = g - (1/(2m)) * x3^2 * dL/dx(x1)
x3_dot = (ki*u + ci - x3) * R / L(x1)
```

| Symbol | Meaning | Source |
|---|---|---|
| `m = 0.06158 kg` | ball mass | measured |
| `h = 0.096 m`, `d = 0.061 m`, `xd = h - d` | geometry, free gap | measured |
| `ki`, `ci` | linear map `i = ki*u + ci` | `Coefficients/line_coeffs.mat` |
| `p` | polynomial of `dL/dx(x)` | `Coefficients/poly_coeffs.mat` |
| `p_L`, `R_est` | polynomial of `L(x)`, coil resistance | `Coefficients/L_poly_coeffs.mat` |

The coefficients are obtained with `parameter_estimation.m` from the current transients in `Current_transient_measurements/`.

**Equilibria.** At equilibrium the magnetic force balances gravity, so `i_eq = sqrt(2*m*g / dL/dx(x_eq))` and `u_eq = (i_eq - ci)/ki`.
The LQR script uses 25 equilibrium points in the range **x ∈ [0.010, 0.022] m** with a 0.5 mm resolution. It also compares them with experimental take-off values (`x_exp`, `u_exp`).

---

## Controllers

### Gain-scheduled LQR — `LQR/`
- The model is linearized at each equilibrium point (`A`, `B` stored in `A_cell` / `B_cell`), and controllability and observability are checked.
- One LQR gain is computed per equilibrium with Bryson-like weights:
  `Q = diag(1/xd^2, 1/0.09^2, 1/2.37^2)`, `R = 1/u_max^2`.
- Gain scheduling: at run time, a MATLAB Function selects the row of `K_mat` closest to the current (estimated) position. A 1-D lookup table provides the feedforward `u_eq(x)`.
- Control law: `u = u_eq(x̂) + K(x̂) * (x_ref - x̂)`, saturated to `[u_min, u_max]`.

Three Simulink models share the same design script (`LQR_controller.m`):

| Model | State estimation |
|---|---|
| `LQR_gainsched.slx` | none (plain gain-scheduled LQR) |
| `LQR_EKF_gainsched.slx` | Extended Kalman Filter |
| `LQR_LUENBERGER_gainsched.slx` | Luenberger observer |

**Extended Kalman Filter**
- Only the position is used as a measurement (`H = [1 0 0]`).
- The measurement noise covariance `M` is computed from `Noise_measurements/sensor_noise2.mat`. The noise data are analysed with `Noise_measurements/noise_analysis.m`.
- The process noise is `W = diag(1e-11, 2.5e-7, 4e-6)`, and the initial covariance is `P0 = diag((1e-4)^2, (1e-3)^2, 0.03^2)`.
- At each step the filter corrects with the position measurement, then predicts with the nonlinear model (forward Euler with step `Ts`). The prediction respects the mechanical limits (magnet and support).

**Luenberger observer**
- A discrete observer (forward Euler) is designed by pole placement around the take-off point, with continuous-time poles `[-40 -50 -60] rad/s`.
- The script checks that the estimation error converges (spectral radius < 1) at every equilibrium point.

### PID — `PID/`
- A fixed-gain PID, without gain scheduling, designed around a single equilibrium point (`PID_controller.m`). It moves the ball from the support to a levitation set-point (`PID_simple.slx`).

---

## How to run

1. In MATLAB, set the current folder to `LQR/` or `PID/`. All data paths are relative to that folder.
2. Run the design script:
   - `LQR_controller.m` for the LQR-based models;
   - `PID_controller.m` for the PID model.

   The script prints the table of equilibrium points and loads every variable needed by Simulink into the workspace.
3. Choose the starting point (ball resting on the support) in the script section `STARTING POSITION OF THE BALL`. By default this is index 13 (`x_takeoff = x1(13)`). Do not go beyond about 0.017 m from the top, which is the measuring limit of the optical sensor.
4. Set the levitation reference directly in the Simulink reference block (Step / Chirp).
5. Open and run the corresponding `.slx` model in the same folder.

To repeat the identification, run `parameter_estimation.m`. It regenerates the `.mat` files in `Coefficients/`.

### Simulation vs. test bench
- **Simulation:** the plant is a MATLAB Function (`maglev_1em`) followed by a discrete-time integrator. White noise is added to the position.
- **Test bench:** replace the plant MATLAB Function and the integrator with the Inteco MagLev hardware block. Use the fixed-step discrete solver with `Ts = 0.01 s`, the same sample time as the hardware block.

---

## Requirements

- MATLAB and Simulink (the lab PC uses R2021b)
- Control System Toolbox (`ss`, `lqr`, `place`, `ctrb`, `obsv`, `bode`)
- For the test bench: the Inteco MagLev toolbox / real-time Simulink driver installed on the lab PC

---

## Authors

Caterina Brunetti, Alessia Cecchini, Federico Della Vittoria, Tareq El Kajjyouy (@tareq030303).

Politecnico di Milano — MSc Mechanical Engineering (Mechatronics and Robotics), Mechatronics laboratory project.
