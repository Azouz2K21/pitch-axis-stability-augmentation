"""Trim, linearisation, pitch damper and nonlinear simulation."""
import numpy as np

from aircraft import LIMITS, model  # noqa: F401  (model is also used by report.py)

K_Q = 0.4      # elevator per unit pitch rate [s]
TAU = 15.0     # elevator actuator bandwidth [rad/s]

# The operating point given by the course. It is not a trim condition.
COURSE_STATE = np.array([85, 0, 0.1, 0, 0, 0, 0, 0, 0.0])
COURSE_INPUT = np.array([0.08, 0.08, 0, -0.1, 0.0])


def linearise(x0, u0, h=1e-4):
    """Jacobians A = df/dx and B = df/du by central differences."""
    a = np.column_stack([(model(x0 + h * e, u0) - model(x0 - h * e, u0)) / (2 * h) for e in np.eye(9)])
    b = np.column_stack([(model(x0, u0 + h * e) - model(x0, u0 - h * e)) / (2 * h) for e in np.eye(5)])
    return a, b


def level_flight(alpha, elevator, throttle, speed):
    """State and input vectors for wings-level flight with no climb (theta = alpha)."""
    x = np.array([speed, alpha, alpha, 0, 0, 0, 0, 0, 0.0])
    u = np.array([throttle, throttle, 0, elevator, 0.0])
    return x, u


def trim(speed, iterations=30, tolerance=1e-10):
    """Solve for angle of attack, elevator and throttle that hold steady level flight.

    Newton's method on the three longitudinal accelerations (VT, alpha, q).
    """
    def residual(z):
        x, u = level_flight(*z, speed)
        return model(x, u)[[0, 1, 3]]

    z = np.array([0.05, -0.1, 0.08])
    for _ in range(iterations):
        r = residual(z)
        if np.max(np.abs(r)) < tolerance:
            return level_flight(*z, speed)
        jacobian = np.column_stack([(residual(z + 1e-6 * e) - residual(z - 1e-6 * e)) / 2e-6 for e in np.eye(3)])
        z = z - np.linalg.solve(jacobian, r)
    raise RuntimeError(f"no trim found at {speed} m/s")


def longitudinal(x0, u0):
    """4x4 longitudinal A (states VT, alpha, theta, q) and the elevator column of B."""
    a, b = linearise(x0, u0)
    return a[:4, :4], b[:4, 3]


def with_damper(a_long, b_elevator, k_q=K_Q, tau=TAU):
    """Closed loop with elevator = k_q * q through the actuator tau / (s + tau)."""
    a = np.zeros((5, 5))
    a[:4, :4] = a_long
    a[:4, 4] = b_elevator
    a[4, 3] = tau * k_q
    a[4, 4] = -tau
    return a


def oscillatory_modes(a):
    """(natural frequency, damping ratio) of each complex pole pair, fastest first.

    For this aircraft that is the short period and then the phugoid.
    """
    poles = [p for p in np.linalg.eigvals(a) if p.imag > 1e-9]
    return [(float(abs(p)), float(-p.real / abs(p))) for p in sorted(poles, key=abs, reverse=True)]


def simulate_linear(a, z0, t):
    """Exact response of z' = a z using the eigen decomposition."""
    values, vectors = np.linalg.eig(a)
    weights = np.linalg.solve(vectors, z0)
    return np.real(np.exp(np.outer(t, values)) * weights @ vectors.T)


def simulate_nonlinear(x0, u0, disturbance, t, k_q=K_Q, tau=TAU):
    """Fourth-order Runge-Kutta run of the full model with the damper and elevator limits.

    x0, u0 is the condition held by the controls, disturbance is added to the state at t = 0.
    k_q = 0 gives the open loop. Returns the states and the elevator position.
    """
    low, high = LIMITS["elevator"]

    def derivative(y):
        x, elevator = y[:9], y[9]
        u = u0.copy()
        u[3] = np.clip(elevator, low, high)
        command = np.clip(u0[3] + k_q * (x[3] - x0[3]), low, high)
        return np.append(model(x, u), tau * (command - elevator))

    y = np.append(x0 + disturbance, u0[3])
    out = [y]
    for dt in np.diff(t):
        k1 = derivative(y)
        k2 = derivative(y + dt / 2 * k1)
        k3 = derivative(y + dt / 2 * k2)
        k4 = derivative(y + dt * k3)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(y)
    out = np.array(out)
    return out[:, :9], np.clip(out[:, 9], low, high)
