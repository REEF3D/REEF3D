# CORAL: control/

Controllers and actuators.

## Content

* `coral_turbine_controller.h/.cpp`: wind turbine controller of the NREL 5 MW baseline type (Jonkman et al. 2009, the DISCON routine): first-order filter of the generator speed; variable-speed generator torque in regions 1, 1.5, 2 (k omega^2), 2.5 (induction-machine line through rated torque) and 3 (constant power, also with the pitch above a threshold), with a torque limit and a rate limit; gain-scheduled PI collective pitch (GK = 1/(1 + theta/theta_K)) with anti-windup, pitch limits and a rate limit; the NREL 5 MW's values as defaults; PI gains from the drivetrain inertia, rated speed and power sensitivity (`pi_gains`); `controller_load` runs it once per converged step in the model and sets the generator torque and the pitch command through functions (zero-order hold, as a controller DLL), so the controller does not depend on the rotor's implementation; its state for checkpoints; for floating turbines (`floating`) the part of the generator speed that the nacelle's fore-aft motion causes is taken out of the pitch loop's speed error (parallel compensation: a first-order drivetrain model driven by the hub's velocity along the shaft, from the rotor's dQ/dU and dQ/dOmega), so a pitch loop tuned as onshore does not give negative damping of platform pitch
* `coral_thrusters.h/.cpp`: thrusters of a ship: tunnel thrusters, azimuth thrusters with forbidden sectors, propellers with rudders. `thrust_allocation`:
  the thrusts that give the wanted forces and moment with the smallest sum of (T/T_max)^2 and the smallest changes, exactly (each convex piece of
  the thrusters' regions by a dual Newton method, the best of all pieces); what cannot be given is left out of surge and sway before yaw. `thruster_state`:
  lag, rate of the thrust, rate of the turn, losses with the ship's speed and near the wave surface (Minsaas), power (T^1.5)
* `coral_dp.h/.cpp`: dynamic positioning of a body (`dynamic_positioning`, keyword `dp`): observer with wave filter and bias (Fossen and Strand 1999), PID about
  the reference with the wind fed forward, reference model with speed limits, set points, tracks or a point of another body to follow, thruster failures, checkpoints. In static
  solutions a stiff spring holds the ship, whose force the integral then starts with

Keywords of dynamic positioning: `io/coral_input_dp.h`, with `dp_capability`, how much wind the thrusters hold from each direction. Validation: CORAL/validation/131.

Keyword `controller` (`io/coral_input.h`), with `tune`: the gains for any rotor from CORAL's steady BEM (`aero/coral_rotor_tune.h`), with `floating` also the drivetrain model of the compensation (`rotor_sensitivities`).

## Planned

* set-point smoothing and peak shaving (minimum pitch from a wind speed estimate), as ROSCO
* individual pitch control; ROSCO's floating feedback (nacelle velocity directly into the pitch) for comparison
* a Bladed-style DISCON interface to run ROSCO and other controller DLLs
* yaw control, brakes, start-up, shut-down and fault events
* structural control: tuned mass dampers
* wave energy controllers are in `pto/` (they act on the elements of the PTO): passive, tuned passive and reactive, latching, declutching, gain schedule, user library, model predictive control (`pto/coral_pto_controller.h`, `pto/coral_pto_wec_control.h`)

## May include from

`core`
