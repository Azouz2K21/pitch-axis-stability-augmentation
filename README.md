# Pitch-axis stability augmentation

[![tests](https://github.com/Azouz2K21/pitch-axis-stability-augmentation/actions/workflows/ci.yml/badge.svg)](https://github.com/Azouz2K21/pitch-axis-stability-augmentation/actions/workflows/ci.yml)

A nonlinear six-degree-of-freedom model of a 120 t twin-engine transport (the RCAM benchmark),
its trim and linearisation, and a pitch damper designed on the linear model and checked on the
nonlinear one. In MATLAB/Simulink, with an independent Python implementation.

Started as a graduate flight-control course project (AE8116, Toronto Metropolitan University,
2021). Corrected and completed in 2026.

![Response to an angle-of-attack disturbance, open loop and damped](docs/pitch_response.png)

## The design

The damper feeds pitch rate back to the elevator through a first-order actuator:

$$\delta_{e,cmd} = \delta_{e,trim} + K_q\,q, \qquad \dot{\delta}_e = 15\,(\delta_{e,cmd} - \delta_e), \qquad K_q = 0.4\ \text{s}$$

**Trim.** Newton's method finds the angle of attack, elevator and throttle that give zero
acceleration in level flight. At 85 m/s: 0.86°, −10.20° and 0.0821 per engine.

**Linearisation.** Central differences about the trim point give $\dot{x} = Ax + Bu$ for the four
longitudinal states $(V_T, \alpha, \theta, q)$.

## Results

Longitudinal modes, trimmed at 85 m/s:

| Mode | Open loop | With pitch damper |
| --- | --- | --- |
| Short period, damping ratio | 0.48 | 0.74 |
| Phugoid, damping ratio | 0.11 | 0.13 |

The same gain across airspeeds, trimmed at each:

| Airspeed (m/s) | 70 | 80 | 85 | 90 | 100 | 110 |
| --- | --- | --- | --- | --- | --- | --- |
| Short-period damping, open loop | 0.48 | 0.48 | 0.48 | 0.48 | 0.48 | 0.48 |
| Short-period damping, damped | 0.69 | 0.72 | 0.74 | 0.75 | 0.79 | 0.83 |

**On the nonlinear model**, with the elevator limits applied, the damped response differs from
the linear prediction by at most 0.3 % of peak pitch rate for a 2° disturbance and 1.5 % for 10°.

![Damping ratio against gain](docs/gain_sweep.png)

## Run it

Python 3.9 or newer:

```
pip install -r requirements.txt pytest
python python/report.py     # prints every number above and redraws the figures
pytest
```

MATLAB with the Control System Toolbox, or GNU Octave with the `control` package, from `matlab/`:

| Script | What it does |
| --- | --- |
| `GetLinearizedModel` | Builds the linear `A` and `B` matrices at the course operating point |
| `PitchDamper` | Compares the open-loop and damped responses |
| `ExportForCheck` | Saves the matrices so the tests can compare them with Python |
| `RunAircraftStabilityAxesModel` | Simulates the nonlinear Simulink model (needs Simulink) |

## How it is checked

On every push, [CI](.github/workflows/ci.yml) runs the MATLAB scripts in GNU Octave and the tests
compare their matrices with the Python ones, element by element. The tests also check the trim,
stability and added damping at each airspeed, the nonlinear against the linear response, and that
the actuator limits in the Simulink file match those in Python.

CI has no MATLAB, so the Simulink model itself is not simulated there.

## Corrections to the 2021 work

- **State order.** The linearisation script listed states and inputs in a different order from the
  model, so a 0.1 rad pitch attitude was applied as sideslip and the elevator deflection as
  aileron. That produced an unstable real pole (+0.042) that the report could not stabilise. In
  the correct order it is an ordinary, lightly damped phugoid.
- **Throttle limit.** Both throttle saturation blocks in the Simulink model capped at 1° instead
  of 10° (in the benchmark's radian units), so a commanded 0.08 was applied as 0.017. The blocks
  were corrected by editing the model file outside Simulink.
- **Operating point.** The course's nominal point is not a trim: the aircraft is decelerating and
  pitching there. The results above use a solved trim. The MATLAB scripts keep the course point.

The original 2021 controller studies used the faulty matrices and were removed. They remain in the
git history.

## Layout

```
matlab/     model, linearisation, Simulink model and pitch damper
python/     aircraft.py (model), design.py (trim, linearisation, damper), report.py
tests/      checks on the design and the MATLAB/Python comparison
docs/       figures
```

## Limitations

- Pitch-rate feedback only, with one fixed gain. The open-loop short period is already
  moderately damped, so this is a design exercise rather than a rescue.
- No sensor noise, wind, elevator rate limit or gain scheduling.
- Lateral-directional modes are not analysed.

## Credits

The aircraft model follows the GARTEUR RCAM benchmark. The Simulink model and linearisation
routine build on templates from the course.
