import re
import zipfile
from pathlib import Path

import numpy as np
import pytest

import design
import report
from aircraft import LIMITS, model

ROOT = Path(__file__).resolve().parents[1]
SPEEDS = report.SPEEDS


@pytest.mark.parametrize("speed", SPEEDS)
def test_trim_is_steady_level_flight_inside_the_actuator_limits(speed):
    x, u = design.trim(speed)
    assert np.max(np.abs(model(x, u))) < 1e-8  # every state rate, lateral ones included
    assert x[2] == x[1]                        # no climb: pitch attitude equals angle of attack
    for value, name in ((u[0], "throttle"), (u[3], "elevator")):
        low, high = LIMITS[name]
        assert low < value < high


def test_argument_order_error_of_2021_makes_an_unstable_pole():
    assert max(np.linalg.eigvals(report.old_ordering_error()).real) > 0.04
    corrected, _ = design.longitudinal(design.COURSE_STATE, design.COURSE_INPUT)
    assert max(np.linalg.eigvals(corrected).real) < 0


@pytest.mark.parametrize("speed", SPEEDS)
def test_damper_is_stable_and_adds_short_period_damping(speed):
    a, b = design.longitudinal(*design.trim(speed))
    closed = design.with_damper(a, b)
    assert max(np.linalg.eigvals(closed).real) < 0
    assert design.oscillatory_modes(closed)[0][1] > design.oscillatory_modes(a)[0][1] + 0.15


def test_nonlinear_model_agrees_with_linear_prediction():
    x0, u0 = design.trim(85.0)
    r = report.responses(x0, u0, 2.0, np.linspace(0, 10, 501))
    error = np.max(np.abs(r["damped"][:, 3] - r["linear"][:, 3]))
    assert error < 0.02 * np.max(np.abs(r["linear"][:, 3]))


def test_damper_reduces_pitch_rate_overshoot_in_the_nonlinear_model():
    x0, u0 = design.trim(85.0)
    r = report.responses(x0, u0, 2.0, np.linspace(0, 10, 501))
    after_dip = slice(50, 250)  # 1 s to 5 s
    assert r["damped"][after_dip, 3].max() < 0.5 * r["open"][after_dip, 3].max()


def test_elevator_stays_within_limits_after_a_large_disturbance():
    x0, u0 = design.trim(85.0)
    disturbance = np.zeros(9)
    disturbance[3] = np.radians(120)  # an extreme pitch rate, only to drive the actuator to its stop
    _, elevator = design.simulate_nonlinear(x0, u0, disturbance, np.linspace(0, 3, 151))
    low, high = LIMITS["elevator"]
    assert elevator.min() >= low and elevator.max() <= high
    assert elevator.max() > high - np.radians(0.5)  # the actuator lag approaches the stop gradually


def test_simulink_saturation_blocks_match_the_python_limits():
    with zipfile.ZipFile(ROOT / "matlab" / "AircraftStabilityAxesModel.slx") as archive:
        xml = archive.read("simulink/systems/system_root.xml").decode("utf-8")

    def value(text):
        return float(np.radians(float(re.fullmatch(r"(-?[\d.]+)\*\(pi/180\)", text).group(1))))

    found = {}
    for block in re.findall(r'<Block BlockType="Saturate" Name="([^"]+)".*?</Block>', xml, re.S):
        body = re.search(r'Name="%s".*?</Block>' % block, xml, re.S).group(0)
        upper = re.search(r'<P Name="UpperLimit">([^<]+)</P>', body).group(1)
        lower = re.search(r'<P Name="LowerLimit">([^<]+)</P>', body).group(1)
        found[block] = (value(lower), value(upper))

    expected = {"Saturation": "throttle", "Saturation1": "throttle", "Saturation2": "aileron",
                "Saturation3": "elevator", "Saturation4": "rudder"}
    assert sorted(found) == sorted(expected)
    for block, name in expected.items():
        assert found[block] == pytest.approx(LIMITS[name]), block


def test_matlab_code_gives_the_same_matrices_as_python():
    """matlab/ExportForCheck.m writes these files; CI runs it in GNU Octave first."""
    out = ROOT / "matlab" / "check"
    if not out.exists():
        pytest.skip("run matlab/ExportForCheck.m first")
    a, b = design.longitudinal(design.COURSE_STATE, design.COURSE_INPUT)
    closed = design.with_damper(a, b)
    for name, expected in (("A_long", a), ("B_elevator", b), ("A_closed", closed)):
        matlab = np.loadtxt(out / f"{name}.csv", delimiter=",")
        np.testing.assert_allclose(matlab, expected, rtol=1e-5, atol=1e-6, err_msg=name)
