"""Longitudinal equation of motion on arc length, plus resistive forces.

Pure functions only (Rule 3). Model-independent longitudinal dynamics; the
drive/brake tyre force is supplied by the caller (powertrain module, grip
envelope). Derivations and provenance:

  Arc-length EOM  m_eff*v*dv/ds = F_x,net
                    from Newton's 2nd law along the tangent with ds/dt = v, so
                    dv/dt = v*dv/ds. m*v*dv/ds = d/ds(1/2 m v^2): the net
                    tangential force is the rate of change of kinetic energy
                    per unit distance (work-energy theorem, differential form).
                    Standard lap-sim formulation: Brayshaw & Harrison 2005,
                    Proc. IMechE Part D 219(6); Casanova 2000 (Cranfield PhD).

  F_x,net = F_tyre_long - q_d*v^2 - C_rr*N - m*g*sin(theta)
              drive(+)/brake(-) tyre force; drag (Katz); rolling (Gillespie
              Ch.4); grade (Gillespie Ch.1, Rajamani Ch.4). Grade is signed:
              sin(theta) < 0 on a descent assists the car.

  Effective mass  m_eff = m*(1 + gamma)
              gamma = wheel-referred rotational inertia / (m*r^2), gear-
              dependent. No public inertia values => gamma = 0 for v1
              (m_eff = m), term kept so it is one switch to enable later. The
              few-% acceleration-phase error folds into the QSS budget (R3).

Fitted / assumed parameters used here:
  q_d  drag group = 0.5*rho*C_dA        [kg/m]  FITTED (coast-down)
  q_l  downforce group = 0.5*rho*C_lA   [kg/m]  FITTED (corner fit)
  C_rr rolling resistance coefficient   [-]     ASSUMED ~0.012 (Gillespie Ch.4)
rho never appears alone (rho-immune, as with k_g / aero groups).
"""

from __future__ import annotations

import numpy as np

from .grip import G_STD, normal_load

# Rolling resistance coefficient. ASSUMED: no public F1 value; 0.012 is a
# standard hard-tyre-on-smooth-track figure (Gillespie Ch.4). Small vs drag at
# F1 speeds (Rule 24: exposed knob, default stated). Sensitivity carried later.
C_RR_DEFAULT = 0.012


def effective_mass(m, gamma=0.0):
    """Rotational-inertia-inflated mass m_eff = m*(1 + gamma).

    gamma = 0 for v1 (default): m_eff = m. gamma > 0 reserved for the
    wheel-referred driveline + engine inertia once a value exists.
    """
    return m * (1.0 + gamma)


def resistive_force(m, v, theta, q_d, q_l, c_rr=C_RR_DEFAULT, g=G_STD):
    """Sum of speed/grade-dependent resistances opposing motion.

    F_resist = q_d*v^2 + c_rr*N + m*g*sin(theta)

    where N = m*g*cos(theta) + q_l*v^2 (rolling resistance acts on the full
    normal load, downforce included). Signed in the grade term, so a descent
    returns a smaller (or negative) resistance. Vectorises over v / theta.
    """
    N = normal_load(m, v, theta, q_l, g)
    drag = q_d * np.square(v)
    rolling = c_rr * N
    grade = m * g * np.sin(theta)
    return drag + rolling + grade


def dv_ds(v, f_tyre_long, f_resist, m_eff):
    """Right-hand side of the arc-length EOM: dv/ds.

    dv/ds = (F_tyre_long - F_resist) / (m_eff * v)

    f_tyre_long : longitudinal tyre force, drive(+)/brake(-) [N].
    f_resist    : resistive_force(...) [N].
    Singular at v = 0 (standstill); callers integrate from v > 0 apex/launch
    states, so v = 0 is handled by the initial condition, not here. Vectorises.
    """
    return (f_tyre_long - f_resist) / (m_eff * v)


def net_tangential_force(f_tyre_long, f_resist):
    """F_x,net = F_tyre_long - F_resist [N]. Convenience; vectorises."""
    return f_tyre_long - f_resist


def kinetic_energy_gradient(m_eff, v, dvds):
    """d/ds(1/2 m_eff v^2) = m_eff*v*dv/ds [N].

    Identity check hook: this must equal net_tangential_force(...) for the same
    state. Used by the work-energy consistency test. Vectorises.
    """
    return m_eff * v * dvds