"""Annual microlens parallax (Part D, branch C).

Geocentric formalism (Gould 2004, ApJ 606, 319): the lens-source offset in
units of theta_E is

  tau(t)  = (t - t0)/tE + pi_E . Ds(t)
  beta(t) = u0          + pi_E x Ds(t)

where Ds(t) is the position of the Sun as seen from Earth, projected on the
sky plane (North, East) at the event, minus its value and linear motion at a
fixed reference time t0par. With pi_E = (pi_EN, pi_EE):
  pi_E . Ds = pi_EN Ds_N + pi_EE Ds_E,   pi_E x Ds = pi_EN Ds_E - pi_EE Ds_N.
u0 can have either sign once parallax is on (the two signs are different
trajectories). The Earth ephemeris is astropy's built-in (ERFA) one.
"""
import numpy as np


def sun_offsets(t, ra_deg, dec_deg, t0par, dt=0.5):
    """Ds_N(t), Ds_E(t) [AU] for HJD array t (geocentric frame at t0par)."""
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    a, d = np.radians(ra_deg), np.radians(dec_deg)
    eN = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    eE = np.array([-np.sin(a), np.cos(a), 0.0])

    def sun_from_earth(tt):
        # HJD vs JD differ by < 8.3 min, negligible for the Sun's position here
        e = get_body_barycentric("earth", Time(np.atleast_1d(tt), format="jd", scale="tdb"))
        s = get_body_barycentric("sun", Time(np.atleast_1d(tt), format="jd", scale="tdb"))
        v = (s - e).xyz.to("AU").value.T            # (n, 3)
        return v @ eN, v @ eE

    sN, sE = sun_from_earth(t)
    (n0,), (e0,) = sun_from_earth(t0par)
    (np_,), (ep,) = sun_from_earth(t0par + dt)
    (nm,), (em,) = sun_from_earth(t0par - dt)
    vN, vE = (np_ - nm) / (2 * dt), (ep - em) / (2 * dt)
    dN = sN - n0 - vN * (t - t0par)
    dE = sE - e0 - vE * (t - t0par)
    return dN, dE


def magnification_par(t, t0, u0, tE, piEN, piEE, dN, dE):
    tau = (t - t0) / tE + piEN * dN + piEE * dE
    beta = u0 + piEN * dE - piEE * dN
    u2 = tau ** 2 + beta ** 2
    return (u2 + 2) / np.sqrt(u2 * (u2 + 4))


def flux_par(t, t0, u0, tE, f_bl, piEN, piEE, dN, dE, F_base=1.0):
    A = magnification_par(t, t0, u0, tE, piEN, piEE, dN, dE)
    return F_base * (f_bl * A + 1.0 - f_bl)
