# Dynamics: validation

What ink-dynamics' answers (DYNAMICS.md) are checked against. Each
test named is a test in this folder, which holds the numbers; a test in
ink-dynamics (validation.rs) fails if a name here is not. The library tests
set their masses, so they check the dynamics apart from mass
measurement; the command-line tests use the masses ink measures.

## Inverse dynamics

Each reference problem is given its exact masses and held to 1e-6 of
its peak, or its reference's printed digits where coarser; the
couplings, to their calculation by hand.

| Case | Reference | Test |
|---|---|---|
| A bar pinned at one end: torque and pin force | closed form | `p1_compound_pendulum` |
| Crank-rocker four-bar at 10 rad/s | closed form | `p3_four_bar` |
| Belt carriage on a motor's line: belt force | closed form | `p4_belt_force` |
| Lead screw lifting 3 kg on a cycloid | closed form | `p5_lead_screw` |
| 50:1 geared arm, rotor and payload reflected | closed form | `p6_geared_arm` |
| Wheel spinning while it steers | gyroscopic I ω_s Ω | `p8_steered_wheel` |
| Plate turning about its diagonal: bearing couple | closed form | `p9_plate_on_its_diagonal` |
| 3-link chain with a tip wrench | Modern Robotics' values | `p10_modern_robotics_chain` |
| Belt, spur, bevel, rack and screw bearings | by hand | `a_belt_drives_pull_on_its_shafts_by_hand`, `a_spur_gear_pairs_bearings_by_hand`, `a_bevel_pairs_forces_by_hand`, `a_rack_and_pinions_force_by_hand`, `a_lead_screws_thrust_by_hand` |
| Lossy belt | its efficiency | `a_lossy_belt_drives_its_wheel_by_its_efficiency` |

A carried body's effort leaves out its section's offset round an arc,
about 2|e|/r + (e² + k²)/r² of a wrap's share (e the profile's centre
across the path, k its radius of gyration): 0.1% of a CoreXY belt's.

## Steps

| Case | Test |
|---|---|
| A limit dropping for 0.2 ms, 2e-10 s or 2e-12 s fails at the outage | `a_limits_own_jumps_are_steps` |
| A sprung drive's limit outage, in `ink effort`'s main answer too | `a_sprung_drives_limit_jumps_are_steps_too`, `a_sprung_drives_limit_outage_is_in_its_main_answer` |
| A hex shaft carrying a hub, sprocket and collar decides at 6000 rpm | `a_hub_sprocket_and_collar_riding_a_hex_shaft_decide_at_6000_rpm` |
| A CoreXY Lissajous resolves its rotors' spin | `p16_corexy_lissajous` |
| A motion at the step budget is read as `partial` | `a_loose_motion_is_read_by_every_aggregate_and_says_partial` |

## Modes

Each to 1e-9 against its closed form: `a_belt_axis_rings_at_its_two_mass_frequencies`,
`a_belt_axis_with_an_idler_rings_at_its_three_mass_frequencies`,
`a_rigid_belt_on_a_released_shaft_reflects_its_ratio`,
`a_rigid_line_ties_unequal_masses_together`,
`a_rigid_ratio_reflects_its_inertia`,
`a_joint_supporting_a_springs_end_is_released`.

A belt's stiffness is the EA a model states. Measured GT2 belts run
−12% to +43% of Gates' figure (RepRap wiki, Belt Compliance Measurement;
Wang et al., Robotics 7:75, 2018). A stepper's holding torque measured
with both phases at a per-phase peak current gives 1/√2 of ink's
stiffness; with one phase at a per-phase RMS current, √2 of it.

## Simulation

| Case | Reference | Test |
|---|---|---|
| Belt carriage at full voltage, hoist, a bar let go at 60° | closed forms, to 1e-6; energy to 1e-7 | `p4_simulated`, `p7_simulated`, `p1_released` |
| Lead screw raised at efficiency 0.49, 0.45, 0.35 | closed form | `a_self_locking_screw_lifts_by_its_efficiency_and_holds_by_friction` |
| Blocks on `th` and `(* 2 th)` fall at 3/5 g | closed form | `a_simulated_def_read_by_several_arguments_moves_them_all` |
| A lift held by friction stops, saying so | by hand | `a_simulation_names_friction_switches_and_negative_inertia` |
| 1 N for 0.1 s on 1 kg leaves 100 mm/s | impulse | `a_pulse_is_not_stepped_over` |
| Stiff and non-stiff motions cost what their integrator does | step counts | `a_non_stiff_ringing_costs_no_more_than_it_did`, `a_stiff_spring_the_motion_does_not_ring_on_takes_few_steps`, `a_moment_of_stiffness_is_stepped_past` |
| The masses' band against reruns at each moment's bounds | within 13% | `the_masses_band_is_what_each_measured_moment_moves_the_motion_by` |
| A mass on a spring rings at its mode, energy to 1.5e-5 | closed form | `a_mass_on_a_spring_rings_at_its_mode_and_keeps_its_energy` |
| A belt axis stepped 1.8° follows its two masses | closed form, to 9e-6 mm | `a_stepped_belt_axis_follows_its_two_mass_response` |
| A motor drags its sprung carriage behind | closed form, to 2e-6 mm | `a_commanded_motor_drags_its_sprung_carriage_behind` |
| A small ringing is kept, whatever the command's origin | closed form | `a_long_arms_small_ringing_is_kept`, `a_step_rings_alike_whatever_its_commands_origin` |
| The following error's band over 1000 periods | measured | `a_long_ringing_stays_within_its_widening_band`, `a_quiet_fast_mode_leaves_the_band_narrow` |

Why the integrator switches between Dormand–Prince and Radau IIA, and
what each costs: ink-dynamics/src/simulate/mod.rs.
