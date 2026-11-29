"""Print every number in the README and redraw its figures.

    pip install -r requirements.txt
    python python/report.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import design

DOCS = Path(__file__).resolve().parents[1] / "docs"
SPEEDS = (70, 80, 85, 90, 100, 110)


def mode_row(title, a):
    short, phugoid = design.oscillatory_modes(a)[:2]
    print(f"  {title:24s} short period {short[1]:.2f} at {short[0]:.2f} rad/s, "
          f"phugoid {phugoid[1]:.3f} at {phugoid[0]:.3f} rad/s")


def old_ordering_error():
    """The vectors the 2021 script passed: theta landed in the sideslip slot and
    the elevator deflection landed in the aileron slot."""
    x = np.array([85, 0, 0, 0, 0.1, 0, 0, 0, 0.0])
    u = np.array([0.08, 0.08, -0.1, 0, 0.0])
    return design.longitudinal(x, u)[0]


def responses(x0, u0, alpha_step_deg, t):
    """Change from trim after an initial angle-of-attack disturbance."""
    disturbance = np.zeros(9)
    disturbance[1] = np.radians(alpha_step_deg)
    a, b = design.longitudinal(x0, u0)
    linear = design.simulate_linear(design.with_damper(a, b), np.append(disturbance[:4], 0), t)
    open_x, _ = design.simulate_nonlinear(x0, u0, disturbance, t, k_q=0.0)
    damped_x, elevator = design.simulate_nonlinear(x0, u0, disturbance, t)
    return {"linear": linear, "open": open_x - x0, "damped": damped_x - x0, "elevator": elevator}


def plot_response(x0, u0, path):
    t = np.linspace(0, 15, 751)
    r = responses(x0, u0, 2.0, t)
    fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    for ax, index, label in ((axes[0], 1, "angle of attack [deg]"), (axes[1], 3, "pitch rate [deg/s]")):
        ax.plot(t, np.degrees(r["open"][:, index]), label="nonlinear, open loop")
        ax.plot(t, np.degrees(r["damped"][:, index]), label="nonlinear, pitch damper")
        ax.plot(t, np.degrees(r["linear"][:, index]), "k--", lw=1, label="linear model, pitch damper")
        ax.set_ylabel(label)
    axes[2].plot(t, np.degrees(r["elevator"] - u0[3]), color="C1")
    axes[2].set_ylabel("elevator from trim [deg]")
    axes[2].set_xlabel("time [s]")
    for ax in axes:
        ax.grid(alpha=0.3)
    axes[0].legend()
    axes[0].set_title("2 deg angle-of-attack disturbance from trimmed level flight at 85 m/s")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_gain_sweep(x0, u0, path):
    a, b = design.longitudinal(x0, u0)
    gains = np.linspace(0, 1.0, 101)
    damping = []
    for k in gains:
        modes = design.oscillatory_modes(design.with_damper(a, b, k_q=k))
        damping.append((modes[0][1], modes[-1][1]) if len(modes) > 1 else (1.0, modes[-1][1]))
    damping = np.array(damping)
    fig, ax = plt.subplots(figsize=(8, 3.5))
    ax.plot(gains, damping[:, 0], label="short period")
    ax.plot(gains, damping[:, 1], label="phugoid")
    ax.axvline(design.K_Q, color="k", ls=":", lw=1)
    ax.text(design.K_Q + 0.01, 0.4, f"chosen gain {design.K_Q}")
    ax.set_xlabel("pitch-rate gain [s]")
    ax.set_ylabel("damping ratio")
    ax.set_title("Effect of the gain, trimmed at 85 m/s")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    print("Course operating point (85 m/s, theta 0.1 rad, elevator -0.1 rad, not trimmed)")
    old = old_ordering_error()
    print(f"  2021 ordering error: largest real part {max(np.linalg.eigvals(old).real):+.3f} (unstable)")
    a, b = design.longitudinal(design.COURSE_STATE, design.COURSE_INPUT)
    mode_row("corrected, open loop", a)
    mode_row("corrected, pitch damper", design.with_damper(a, b))
    xdot = design.model(design.COURSE_STATE, design.COURSE_INPUT)
    print(f"  not a trim: speed rate {xdot[0]:+.2f} m/s2, pitch acceleration {np.degrees(xdot[3]):+.1f} deg/s2")

    x0, u0 = design.trim(85.0)
    print("\nTrim, level flight at 85 m/s")
    print(f"  angle of attack {np.degrees(x0[1]):.2f} deg, elevator {np.degrees(u0[3]):.2f} deg, "
          f"throttle {u0[0]:.4f} per engine")
    a, b = design.longitudinal(x0, u0)
    mode_row("open loop", a)
    mode_row("pitch damper", design.with_damper(a, b))

    print("\nAcross airspeeds, trimmed at each (fixed gain)")
    for speed in SPEEDS:
        x, u = design.trim(speed)
        a, b = design.longitudinal(x, u)
        before = design.oscillatory_modes(a)[0][1]
        after = design.oscillatory_modes(design.with_damper(a, b))[0][1]
        print(f"  {speed:3d} m/s  alpha {np.degrees(x[1]):6.2f} deg  elevator {np.degrees(u[3]):6.2f} deg  "
              f"throttle {u[0]:.4f}  short-period damping {before:.2f} -> {after:.2f}")

    print("\nNonlinear run against the linear prediction (pitch rate, damper on, trimmed at 85 m/s)")
    t = np.linspace(0, 15, 751)
    for step in (2.0, 5.0, 10.0):
        r = responses(x0, u0, step, t)
        error = np.max(np.abs(r["damped"][:, 3] - r["linear"][:, 3]))
        peak = np.max(np.abs(r["linear"][:, 3]))
        print(f"  {step:4.0f} deg disturbance: largest difference {100 * error / peak:.1f} % of peak, "
              f"elevator moved {np.degrees(np.max(np.abs(r['elevator'] - u0[3]))):.1f} deg")

    DOCS.mkdir(exist_ok=True)
    plot_response(x0, u0, DOCS / "pitch_response.png")
    plot_gain_sweep(x0, u0, DOCS / "gain_sweep.png")
    print(f"\nfigures written to {DOCS.name}/")


if __name__ == "__main__":
    main()
