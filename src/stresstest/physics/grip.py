"""Tyre grip kernel: normal load, friction circle, apex speed, combined slip.

Pure functions only (Rule 3: no I/O, no print, no plot). All quantities SI
unless stated. Curvature kappa is signed (sign = turn direction); only its
magnitude sets a speed limit, so lateral demand uses |kappa|.

Point-mass model (single friction circle), locked for v1; per-axle load
transfer deferred to Stage 4. Derivations and provenance:

  Normal load     N = m*g*cos(theta) + q_l*v^2
                    weight (Gillespie Ch.1) + downforce (Katz, Race Car Aero).
  Friction circle F_x^2 + F_y^2 <= (mu*N)^2   (Milliken RCVD Ch.2; Pacejka).
  Lateral demand  F_y = m*v^2*|kappa|          (centripetal).
  Apex speed      v_apex^2 = mu*m*g*cos(theta) / (m*|kappa| - mu*q_l)
                    from F_y = mu*N at the apex (F_x = 0). Denominator <= 0
                    => downforce-limited => no lateral speed cap (flat corner),
                    which is the H2 "not-flat-out" test dropping out of the EOM.

Parameters that are fitted downstream (Stage 3 aero+grip fit):
  mu   tyre-road friction coefficient            [-]      FITTED (C10.8.2)
  q_l  downforce group = 0.5*rho*C_lA            [kg/m]   FITTED
rho never appears alone here (immune to the rho scale, as with k_g in gearing).
"""

from __future__ import annotations

import numpy as np

# Standard gravity. PUBLIC physical constant (ISO 80000-3, rounded to 9.81 as
# used by the elevation module). Not an assumption.
G_STD = 9.81  # m/s^2


def normal_load(m, v, theta, q_l, g=G_STD):
    """Normal (road-perpendicular) tyre load for the point mass.

    N = m*g*cos(theta) + q_l*v^2

    theta : road grade angle [rad] (arctan of dz/ds); banking/camber ignored
            in v1 (longitudinal grade only, disclosed limit).
    Returns N in newtons. Vectorises over v / theta.
    """
    return m * g * np.cos(theta) + q_l * np.square(v)


def apex_speed(m, kappa, theta, mu, q_l, g=G_STD):
    """Grip-limited apex speed (pure lateral, F_x = 0).

    v_apex = sqrt( mu*m*g*cos(theta) / (m*|kappa| - mu*q_l) )

    Returns +inf where the corner is downforce-limited (denominator <= 0) or
    straight (kappa = 0): grip from downforce grows with v^2 at least as fast
    as centripetal demand, so there is no lateral speed cap. That +inf is the
    signal the corner is taken flat (H2). Vectorises over kappa / theta.
    """
    kappa_abs = np.abs(kappa)
    denom = m * kappa_abs - mu * q_l
    num = mu * m * g * np.cos(theta)
    # Evaluate the ratio only where denom > 0; elsewhere the corner is
    # downforce-limited and the apex speed is unbounded (+inf).
    limited = denom > 0.0
    safe_denom = np.where(limited, denom, 1.0)  # placeholder avoids 0-div
    v2 = np.where(limited, num / safe_denom, np.inf)
    return np.sqrt(v2)


def is_downforce_limited(m, kappa, mu, q_l):
    """True where the friction-circle apex speed is unbounded (flat corner).

    Condition: mu*q_l >= m*|kappa|  (denominator of the apex formula <= 0).
    Boolean diagnostic (Rule 12). Vectorises over kappa.
    """
    return mu * q_l >= m * np.abs(kappa)


def lateral_force(m, v, kappa):
    """Centripetal (lateral) tyre force demanded to hold the line.

    F_y = m*v^2*|kappa|. Vectorises.
    """
    return m * np.square(v) * np.abs(kappa)


def max_long_force(m, v, kappa, theta, mu, q_l, g=G_STD):
    """Longitudinal tyre force available after meeting the lateral demand.

    Combined slip on the friction circle:
        F_x,max = sqrt( (mu*N)^2 - F_y^2 ),  valid while F_y <= mu*N.

    Returns the non-negative magnitude usable for accel OR brake. Where the
    lateral demand already exceeds the grip circle (F_y > mu*N, i.e. the
    requested speed is infeasible at this point), returns 0.0. Use
    grip_feasible() to detect that case explicitly. Vectorises.
    """
    N = normal_load(m, v, theta, q_l, g)
    cap = mu * N
    F_y = lateral_force(m, v, kappa)
    feasible = F_y <= cap
    inside = np.clip(np.square(cap) - np.square(F_y), 0.0, None)
    return np.where(feasible, np.sqrt(inside), 0.0)


def grip_feasible(m, v, kappa, theta, mu, q_l, g=G_STD):
    """True where the point can be driven at speed v without exceeding grip.

    Condition: F_y <= mu*N. Boolean diagnostic (Rule 12). Vectorises.
    """
    N = normal_load(m, v, theta, q_l, g)
    return lateral_force(m, v, kappa) <= mu * N