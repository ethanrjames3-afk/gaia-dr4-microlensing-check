"""Core model code for the Gaia DR4 epoch refit (no astropy).

Time variable everywhere: t = BJD(TCB) - 2455197.5 (Gaia DR4 convention).
Sky frame: north/east tangent-plane components at the source position.

Conventions (DPAC DR4 doc 15.11.1, eqs 15.19-15.22, rederived and checked here):
  P(t) = (P_N, P_E) = parallactic displacement per unit parallax
       = -(observer barycentric position projected on the sky) in au
         (a star is displaced towards the Sun).
  Along-scan unit vector at scan angle psi (north through east):
       a = (N: cos psi, E: sin psi);  w_AL = sin(psi) dRA* + cos(psi) dDec ...
  so p_AL = cos(psi) P_N + sin(psi) P_E,  p_AC = sin(psi) P_N - cos(psi) P_E
  (the AC sign that makes DPAC's eq. 15.19/15.20 a projection of P).
  Heliocentric microlensing trajectory, phi = PA of pi_E vector (N->E):
       u(t) = -[ tau(t) phihat + u0 phiperp + pi_E * P(t) ]
       phihat = (cos phi, sin phi), phiperp = (-sin phi, cos phi)
  which is algebraically identical to DPAC's u_N, u_E built from tau_a, beta_a.
  u is source-minus-lens; centroid shift = theta_E * u / (u^2 + 2).
"""
import numpy as np

JD0 = 2455197.5
KAPPA = 8.144  # mas / Msun


def sun_geocentric(t):
    """Low-precision geocentric Sun (Astronomical Almanac), equatorial J2000-ish, au.
    Good to ~0.01 deg in longitude for 1950-2050. t = BJD-2455197.5."""
    n = np.asarray(t, float) + JD0 - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360.0)
    g = np.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
    R = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g)
    eps = np.radians(23.439 - 0.0000004 * n)
    # precession of the equinox of date to J2000: longitude of date minus general precession
    lam = lam - np.radians(1.396971e-2 / 365.25 * n)  # 50.29"/yr ; ~0.01 deg over 2015-2020
    X = R * np.cos(lam)
    Y = R * np.cos(eps) * np.sin(lam)
    Z = R * np.sin(eps) * np.sin(lam)
    return np.stack([X, Y, Z], -1)


def sky_basis(ra_deg, dec_deg):
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    e = np.array([-np.sin(a), np.cos(a), 0.0])
    nvec = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return nvec, e


def parallax_NE(t, ra, dec, gaia_factor=1.01):
    """(P_N, P_E) per unit parallax for an observer at gaia_factor * Earth (au)."""
    S = sun_geocentric(t)          # Sun as seen from Earth = -Earth heliocentric
    obs = -gaia_factor * S         # observer heliocentric position
    nvec, e = sky_basis(ra, dec)
    return -(obs @ nvec), -(obs @ e)


def traj_helio(t, tmax, u0, tE, piN, piE, PN, PE):
    """Source-minus-lens separation (u_N, u_E) in Einstein units, heliocentric formalism."""
    phi = np.arctan2(piE, piN)
    pie = np.hypot(piN, piE)
    tau = (t - tmax) / tE
    c, s = np.cos(phi), np.sin(phi)
    # pi_E * P : vector pi_E-magnitude times P (P already a vector)
    uN = -(tau * c - u0 * s + pie * PN)
    uE = -(tau * s + u0 * c + pie * PE)
    return uN, uE


def traj_geo(t, tmax, u0, tE, piN, piE, t0par, PNf, PEf):
    """Geocentric formalism (DPAC eqs 15.14-15.17). PNf, PEf: callables P(t).
    q = s(t) - s(t0) - (t-t0) sdot(t0), with s = observer position projected = -P."""
    h = 0.5
    sN = lambda x: -PNf(x)
    sE = lambda x: -PEf(x)
    dN = (sN(t0par + h) - sN(t0par - h)) / (2 * h)
    dE = (sE(t0par + h) - sE(t0par - h)) / (2 * h)
    qN = sN(t) - sN(t0par) - (t - t0par) * dN
    qE = sE(t) - sE(t0par) - (t - t0par) * dE
    tau = (t - tmax) / tE + piN * qN + piE * qE
    beta = u0 + piN * qE - piE * qN
    return tau, beta


def magnification(u):
    u2 = u * u
    return (u2 + 2) / (np.sqrt(u2) * np.sqrt(u2 + 4))


def model_mag(t, p, PN, PE, fs=1.0):
    """p = (tmax, u0, tE, piN, piE, m0). heliocentric parallax model."""
    tmax, u0, tE, piN, piE, m0 = p
    uN, uE = traj_helio(t, tmax, u0, tE, piN, piE, PN, PE)
    A = magnification(np.hypot(uN, uE))
    return m0 - 2.5 * np.log10(fs * (A - 1) + 1)


def shift_AL(t, psi, tmax, u0, tE, piN, piE, PN, PE):
    """Dimensionless along-scan centroid shift Delta u_AL (dark lens, no blend)."""
    uN, uE = traj_helio(t, tmax, u0, tE, piN, piE, PN, PE)
    d = uN * uN + uE * uE + 2.0
    return np.cos(psi) * uN / d + np.sin(psi) * uE / d


def wls(A, y, sig):
    w = 1.0 / sig
    Aw = A * w[:, None]
    yw = y * w
    N = Aw.T @ Aw
    C = np.linalg.inv(N)
    x = C @ (Aw.T @ yw)
    r = y - A @ x
    chi2 = float(np.sum((r * w) ** 2))
    return x, C, chi2, r
