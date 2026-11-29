"""Independent Python check of the MATLAB model, linearisation and pitch damper.

    pip install numpy matplotlib
    python verification/verify.py

Ports matlab/StabilityAxesModel.m, linearises it by central differences,
prints the open- and closed-loop modes and writes docs/pitch_response.png.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

G = 9.81
RHO = 1.225
MASS = 120000.0
CBAR = 6.6
SPAN_REF = 6.6
S_WING = 260.0
S_TAIL = 64.0
L_TAIL = 24.8
ALPHA_L0 = np.radians(-11.5)

INERTIA = MASS * np.array([[40.07, 0, -2.0923], [0, 64, 0], [-2.0923, 0, 99.92]])
INERTIA_INV = (1 / MASS) * np.array(
    [[0.0249836, 0, 0.000523151], [0, 0.015625, 0], [0.000523151, 0, 0.010019]])
CG = np.array([0.23 * CBAR, 0, 0.1 * CBAR])
AERO_CENTRE = np.array([0.12 * CBAR, 0, 0])
ENGINE_1 = np.array([0, -7.94, -1.9])
ENGINE_2 = np.array([0, 7.94, -1.9])


def model(x, u):
    """State derivative. x = [VT, alpha, theta, q, beta, phi, p, r, psi],
    u = [throttle1, throttle2, aileron, elevator, rudder]."""
    vt, alpha, theta, q, beta, phi, p, r, _psi = x
    thr1, thr2, ail, elev, rud = u
    omega = np.array([p, q, r])
    v = vt * np.array([np.cos(alpha) * np.cos(beta), np.sin(beta), np.sin(alpha) * np.cos(beta)])
    qbar = 0.5 * RHO * vt ** 2
    downwash = 0.25 * (alpha - ALPHA_L0)
    alpha_tail = alpha - downwash + elev + 1.3 * q * L_TAIL / vt

    weight = MASS * G * np.array(
        [-np.sin(theta), np.cos(theta) * np.sin(phi), np.cos(theta) * np.cos(phi)])
    thrust1 = np.array([thr1 * MASS * G, 0, 0])
    thrust2 = np.array([thr2 * MASS * G, 0, 0])
    m_engines = np.cross(CG - ENGINE_1, thrust1) + np.cross(CG - ENGINE_2, thrust2)

    cl = 5.5 * (alpha - ALPHA_L0) + 3.1 * (S_TAIL / S_WING) * alpha_tail
    cd = 0.13 + 0.07 * (5.5 * alpha + 0.654) ** 2
    cy = -1.6 * beta + 0.24 * rud
    f_wind = qbar * S_WING * np.array([-cd, -cy, -cl])
    wind_to_body = np.array([
        [np.cos(alpha) * np.cos(beta), -np.cos(alpha) * np.sin(beta), -np.sin(alpha)],
        [np.sin(beta), np.cos(beta), 0],
        [np.sin(alpha) * np.cos(beta), -np.sin(alpha) * np.sin(beta), np.cos(alpha)]])
    f_aero = wind_to_body @ f_wind

    static = np.array([
        -1.4 * beta,
        -0.59 - 3.1 * (S_TAIL * L_TAIL) / (S_WING * SPAN_REF) * (alpha - downwash),
        (1 - alpha * 3.8197) * beta])
    rates = (SPAN_REF / vt) * np.array([
        [-11, 0, 5],
        [0, -4.03 * S_TAIL * L_TAIL ** 2 / (S_WING * SPAN_REF ** 2), 0],
        [1.7, 0, -11.5]])
    controls = np.array([
        [-0.6, 0, 0.22],
        [0, -3.1 * S_TAIL * L_TAIL / (S_WING * SPAN_REF), 0],
        [0, 0, -0.63]])
    m_ac = (static + rates @ omega + controls @ np.array([ail, elev, rud])) * qbar * S_WING * CBAR
    moment = m_engines + m_ac + np.cross(f_aero, CG - AERO_CENTRE)

    v_dot = (weight + thrust1 + thrust2 + f_aero) / MASS - np.cross(omega, v)
    vt_dot = v @ v_dot / vt
    alpha_dot = (v[0] * v_dot[2] - v[2] * v_dot[0]) / (v[0] ** 2 + v[2] ** 2)
    beta_dot = (vt * v_dot[1] - v[1] * vt_dot) / (vt ** 2 * np.sqrt(1 - (v[1] / vt) ** 2))
    omega_dot = INERTIA_INV @ (moment - np.cross(omega, INERTIA @ omega))
    euler = np.array([
        [1, np.sin(phi) * np.tan(theta), np.cos(phi) * np.tan(theta)],
        [0, np.cos(phi), -np.sin(phi)],
        [0, np.sin(phi) / np.cos(theta), np.cos(phi) / np.cos(theta)]])
    phi_dot, theta_dot, psi_dot = euler @ omega

    return np.array([vt_dot, alpha_dot, theta_dot, omega_dot[1], beta_dot,
                     phi_dot, omega_dot[0], omega_dot[2], psi_dot])


def linearise(x0, u0, h=1e-4):
    a = np.column_stack([(model(x0 + h * e, u0) - model(x0 - h * e, u0)) / (2 * h) for e in np.eye(9)])
    b = np.column_stack([(model(x0, u0 + h * e) - model(x0, u0 - h * e)) / (2 * h) for e in np.eye(5)])
    return a, b


def print_modes(title, a):
    print(title)
    for pole in sorted(np.linalg.eigvals(a), key=abs, reverse=True):
        if pole.imag < 0:
            continue
        damping = -pole.real / abs(pole)
        print(f"  {pole.real:+.4f} {pole.imag:+.4f}j   damping {damping:+.3f}")


def simulate(a, x0, t):
    """Exact response of x' = a x using the eigen decomposition."""
    values, vectors = np.linalg.eig(a)
    weights = np.linalg.solve(vectors, x0)
    return np.real(np.exp(np.outer(t, values)) * weights @ vectors.T)


def main():
    x0 = np.array([85, 0, 0.1, 0, 0, 0, 0, 0, 0.0])
    u0 = np.array([0.08, 0.08, 0, -0.1, 0.0])
    a, b = linearise(x0, u0)

    # The vectors the 2021 script passed: theta landed in the sideslip slot and
    # the elevator deflection landed in the aileron slot.
    x_old = np.array([85, 0, 0, 0, 0.1, 0, 0, 0, 0.0])
    u_old = np.array([0.08, 0.08, -0.1, 0, 0.0])
    a_old, _ = linearise(x_old, u_old)

    a_long, b_elev = a[:4, :4], b[:4, 3]
    k_q, tau = 0.4, 15.0
    a_cl = np.zeros((5, 5))
    a_cl[:4, :4] = a_long
    a_cl[:4, 4] = b_elev
    a_cl[4, 3] = tau * k_q
    a_cl[4, 4] = -tau

    print_modes("Longitudinal, 2021 ordering error:", a_old[:4, :4])
    print_modes("Longitudinal, corrected, open loop:", a_long)
    print_modes("Longitudinal, corrected, pitch damper:", a_cl)

    assert max(np.linalg.eigvals(a_old[:4, :4]).real) > 0
    assert max(np.linalg.eigvals(a_long).real) < 0
    assert max(np.linalg.eigvals(a_cl).real) < 0

    t = np.linspace(0, 15, 751)
    start = np.array([0, np.radians(2), 0, 0])
    y_open = simulate(a_long, start, t)
    y_closed = simulate(a_cl, np.append(start, 0), t)

    fig, axes = plt.subplots(2, 1, figsize=(8, 5), sharex=True)
    for ax, index, label in ((axes[0], 1, "angle of attack [deg]"), (axes[1], 3, "pitch rate [deg/s]")):
        ax.plot(t, np.degrees(y_open[:, index]), label="open loop")
        ax.plot(t, np.degrees(y_closed[:, index]), label="pitch damper")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0].legend()
    axes[0].set_title("Recovery from a 2 deg angle-of-attack disturbance (linear model)")
    axes[1].set_xlabel("time [s]")
    fig.tight_layout()
    fig.savefig(Path(__file__).resolve().parents[1] / "docs" / "pitch_response.png", dpi=130)


if __name__ == "__main__":
    main()
