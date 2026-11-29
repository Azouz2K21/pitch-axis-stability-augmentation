# Pitch-axis stability augmentation

Nonlinear six-degree-of-freedom aircraft model in MATLAB/Simulink, numerical linearisation,
and a pitch damper designed on the result. The aircraft parameters are those of the RCAM
benchmark (a 120 t twin-engine transport).

Started as a graduate flight-control course project (AE8116, Toronto Metropolitan University,
2021). Corrected and completed in 2026.

![Simulink model with actuator saturation and rate limits](docs/simulink_model.png)

## Results

Longitudinal modes at the operating point (85 m/s, 0.1 rad pitch attitude, elevator -0.1 rad):

| Mode | Open loop | With pitch damper |
| --- | --- | --- |
| Short period, damping ratio | 0.48 | 0.74 |
| Phugoid, damping ratio | 0.09 | 0.13 |

The damper is `deltaE = 0.4 * q` through a `15 / (s + 15)` actuator.

![Open-loop and damped response](docs/pitch_response.png)

### Correction to the 2021 work

The 2021 linearisation script listed states and inputs in a different order from the model, so
the 0.1 rad pitch attitude was applied as sideslip and the elevator deflection as aileron. That
produced a pair of real longitudinal poles, one unstable (+0.042), which the original report
could not stabilise. With the order corrected, the pair is an ordinary lightly damped phugoid
(-0.009 &plusmn; 0.096j). `verification/verify.py` reproduces both cases.

## Run it

MATLAB with Simulink and the Control System Toolbox, from the `matlab/` folder:

| Script | What it does |
| --- | --- |
| `RunAircraftStabilityAxesModel` | Simulates the nonlinear model and plots states and inputs |
| `GetLinearizedModel` | Builds the linear `A` and `B` matrices |
| `PitchDamper` | Compares the open-loop and damped responses |

Without MATLAB, the Python check covers the model, linearisation and damper:

```
pip install numpy matplotlib
python verification/verify.py
```

The Python check has been run. `GetLinearizedModel.m` (as corrected) and `PitchDamper.m` have
not yet been re-run in MATLAB.

## Layout

```
matlab/            model, linearisation, simulation and pitch damper
verification/      independent Python port used to check the results
coursework-2021/   original controller studies, kept as submitted
docs/              figures
```

The files in `coursework-2021/` use matrices from before the correction, and their actuator
model has a pole at +1/15. Use `matlab/PitchDamper.m` for the current design.

## Limitations

- The operating point is the course's nominal condition, not a solved trim.
- The damper is designed and checked on the linear model only.

## Credits

The aircraft model follows the GARTEUR RCAM benchmark. The Simulink models build on templates
from the course.
