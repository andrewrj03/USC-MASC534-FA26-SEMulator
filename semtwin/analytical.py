"""Closed-form electron-solid interaction models.

These serve two purposes: fast estimates for the planner, and independent
literature references against which the Monte Carlo engine is validated.

Equation numbers refer to the README.
"""
from __future__ import annotations

import numpy as np

from .materials import Material, mean_ionization_energy_keV

E_REST_KEV = 510.999  # electron rest energy


# ---------------------------------------------------------------- Eq. (1)
def kanaya_okayama_range_um(mat: Material, E0_keV):
    """Kanaya-Okayama electron range (um), J. Phys. D 5, 43 (1972).

    R = 0.0276 A E0^1.67 / (Z^0.89 rho)   [um, keV, g/mol, g/cm^3]
    For compounds, A and Z are mass-fraction averaged (a common approximation).
    """
    E0 = np.asarray(E0_keV, float)
    A = np.sum(mat.w * mat.A)
    Z = mat.mean_Z
    return 0.0276 * A * E0 ** 1.67 / (Z ** 0.89 * mat.density)


# ---------------------------------------------------------------- Eq. (2)
def eta_reuter(Z):
    """BSE coefficient at normal incidence, Reuter (1972) fit to Heinrich's data (~10-50 keV).

    eta = -0.0254 + 0.016 Z - 1.86e-4 Z^2 + 8.3e-7 Z^3
    """
    Z = np.asarray(Z, float)
    return -0.0254 + 0.016 * Z - 1.86e-4 * Z ** 2 + 8.3e-7 * Z ** 3


# ---------------------------------------------------------------- Eq. (3)
def eta_hunger_kuchler(Z, E0_keV):
    """Energy-dependent BSE coefficient, Hunger & Kuchler, Phys. Status Solidi A 56, K45 (1979).

    eta = E^m * C,  m = 0.1382 - 0.9211/sqrt(Z),
    C = 0.1904 - 0.2236 lnZ + 0.1292 (lnZ)^2 - 0.01491 (lnZ)^3   (E in keV, valid ~4-40 keV)
    """
    Z = np.asarray(Z, float)
    E = np.asarray(E0_keV, float)
    lz = np.log(Z)
    m = 0.1382 - 0.9211 / np.sqrt(Z)
    C = 0.1904 - 0.2236 * lz + 0.1292 * lz ** 2 - 0.01491 * lz ** 3
    return E ** m * C


def eta_compound(mat: Material, E0_keV=20.0, model="hunger_kuchler"):
    """Castaing's mass-fraction mixing rule: eta = sum_i w_i eta_i."""
    if model == "reuter":
        etas = eta_reuter(mat.Z)
    else:
        etas = eta_hunger_kuchler(mat.Z, E0_keV)
    return float(np.sum(mat.w * etas))


# ---------------------------------------------------------------- Eq. (4)
def eta_tilt_arnal(eta0_Z, Z, tilt_deg):
    """Tilt dependence, Arnal et al. (1969): eta(theta) = 1/(1+cos theta)^p, p = 9/sqrt(Z).

    Returned as a ratio eta(theta)/eta(0) applied to eta0 so that eta(0) matches the chosen model.
    """
    th = np.radians(np.asarray(tilt_deg, float))
    p = 9.0 / np.sqrt(Z)
    ratio = (1.0 / (1.0 + np.cos(th)) ** p) / (1.0 / 2.0 ** p)
    return np.clip(eta0_Z * ratio, 0, 1)


# ---------------------------------------------------------------- Eq. (5)
def stopping_power_keV_per_cm(mat: Material, E_keV, model="joy_luo", J_model="berger_seltzer"):
    """Continuous-slowing-down stopping power |dE/ds| in keV/cm.

    joy_luo: 78500 rho/E sum_i w_i Z_i/A_i ln(1.166 (E + k J_i)/J_i), k = 0.731 + 0.0688 log10 Z
             (Joy & Luo, Scanning 11, 176 (1989)) - well behaved down to ~ J.
    bethe:   78500 rho/E sum_i w_i Z_i/A_i ln(1.166 E/J_i)  (Bethe 1930, nonrelativistic);
             fails (-> 0, negative) when E < ~J/1.166; clipped here.
    """
    E = np.atleast_1d(np.asarray(E_keV, float))[:, None]
    J = mean_ionization_energy_keV(mat.Z, J_model)[None, :]
    pref = 78500.0 * mat.density * (mat.w * mat.Z / mat.A)[None, :] / E
    if model == "joy_luo":
        k = 0.731 + 0.0688 * np.log10(mat.Z)[None, :]
        arg = 1.166 * (E + k * J) / J
    elif model == "bethe":
        arg = np.maximum(1.166 * E / J, 1.0 + 1e-3)
    else:
        raise ValueError(model)
    S = np.sum(pref * np.log(arg), axis=1)
    return S if np.ndim(E_keV) else float(S[0])


def electron_wavelength_nm(E0_keV):
    """Relativistic de Broglie wavelength, lambda = 1.226/sqrt(V(1+0.9785e-6 V)) nm."""
    V = np.asarray(E0_keV, float) * 1e3
    return 1.22643 / np.sqrt(V * (1 + 0.97848e-6 * V))


# ---------------------------------------------------------------- Eq. (6)
LAMBDA_RHO = {"conductor": 9.0, "semiconductor": 9.0, "insulator": 9.0}   # nm g/cm^3 (see se_yield)


def se_tilt_factor(tilt_deg, t_over_lambda=1.0, model="course"):
    """SE yield at tilt theta relative to normal incidence.

    course (MASC 534 Lec 15): SEs generated at depth t below the beam path escape with probability
        exp(-t cos(theta)/lambda), so  delta(theta)/delta(0) = exp[(t/lambda)(1 - cos theta)].
    secant (Reimer):  delta(theta)/delta(0) = sec(theta)  - the limit of a path length that grows as
        1/cos(theta) inside the escape layer; it diverges at grazing incidence, the course form does not.
    """
    th = np.radians(np.minimum(np.asarray(tilt_deg, float), 89.0))
    if model == "secant":
        return 1.0 / np.cos(th)
    return np.exp(t_over_lambda * (1.0 - np.cos(th)))


# Lin & Joy (2005), Surf. Interface Anal. 37:895, Table 1: maximum SE yield delta_m and its energy E_m (keV),
# fitted to the Joy database of measured yields, with the universal law (their Eq. 12)
#     delta/delta_m = 1.28 (E/E_m)^-0.67 [1 - exp(-1.614 (E/E_m)^1.67)].
LIN_JOY_SE = {
    "Li": (0.59, 0.15), "Be": (0.55, 0.20), "B": (1.05, 0.24), "C": (1.06, 0.40), "Mg": (0.80, 0.24),
    "Al": (2.00, 0.40), "Si": (0.89, 0.45), "K": (0.27, 0.22), "Ca": (0.33, 0.15), "Sc": (0.76, 0.20),
    "Ti": (1.21, 0.25), "Cr": (1.80, 0.60), "Fe": (1.15, 0.35), "Ni": (1.19, 0.50), "Cu": (1.53, 0.40),
    "Zn": (1.03, 0.70), "Ga": (0.78, 0.45), "Ge": (1.00, 0.40), "Se": (0.86, 0.25), "Sr": (0.49, 0.25),
    "Y": (0.65, 0.40), "Zr": (0.83, 0.30), "Nb": (1.16, 0.25), "Mo": (1.14, 0.50), "Pd": (1.41, 0.55),
    "Ag": (1.43, 0.60), "Cd": (1.16, 0.65), "In": (1.29, 0.50), "Sn": (1.12, 0.50), "Sb": (1.16, 0.70),
    "Te": (0.84, 0.35), "Cs": (0.72, 0.40), "Ba": (0.83, 0.45), "La": (0.72, 0.50), "Hf": (1.39, 0.60),
    "Ta": (0.93, 0.65), "W": (1.06, 0.25), "Re": (1.20, 0.60), "Pt": (1.69, 0.55), "Au": (1.28, 0.50),
    "Hg": (1.23, 0.70), "Tl": (1.09, 0.50), "Pb": (1.06, 0.50), "Bi": (0.98, 0.70),
}


def lin_joy_delta(sym, E0_keV):
    """Measured-data SE yield of an element from the Lin-Joy universal curve (None if not tabulated)."""
    if sym not in LIN_JOY_SE:
        return None
    dm, Em = LIN_JOY_SE[sym]
    x = np.asarray(E0_keV, float) / Em
    return dm * 1.28 * x ** -0.67 * (1.0 - np.exp(-1.614 * x ** 1.67))


_CAL_E = np.array([0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0])
_CAL_COEF = None
# Alkali and alkaline-earth metals are left out of the trend fit: their surfaces oxidise in any SEM vacuum and
# their tabulated yields (0.3-0.8) sit far below the transition and noble metals one meets in practice.
_CAL_SKIP = {"Li", "Be", "Mg", "K", "Ca", "Sr", "Cs", "Ba"}


def _se_calibration_coeffs():
    """Smooth trend ln k(Z, E0) = c0 (ln Z)^2 + c1 ln Z + c2, fitted at each E0 over the 44 Lin-Joy elements.

    A smooth trend in Z rather than per-element factors: individual tabulated yields scatter by ~25-50 %
    between laboratories (Lin & Joy), and per-element factors would turn that scatter into fake SE material
    contrast between neighbouring elements (e.g. Ni vs Fe).
    """
    global _CAL_COEF
    if _CAL_COEF is None:
        from .materials import element, ELEMENTS
        els = []
        for s in LIN_JOY_SE:
            if s in _CAL_SKIP:
                continue
            try:
                els.append((ELEMENTS[s][0], s, element(s)))
            except Exception:
                pass
        lnZ = np.log([z for z, _, _ in els])
        coef = []
        for E in _CAL_E:
            k = [np.log(lin_joy_delta(s, E) / se_yield(el, E, calibrate=False)) for _, s, el in els]
            coef.append(np.polyfit(lnZ, k, 2))
        _CAL_COEF = np.array(coef)
    return _CAL_COEF


# Materials containing these elements keep the uncalibrated SE model (oxides, nitrides, polymers, halides: their
# escape depth was set to reproduce measured E2 crossovers). Every other material, including elements missing
# from the Lin-Joy table (Co, Mn, ...), gets the smooth k(Z) trend: leaving one metal uncalibrated would make it
# ~2x brighter in SE than its calibrated neighbours (Co vs Ni) and invent material contrast.
SE_UNCALIBRATED = frozenset({"H", "N", "O", "F", "Cl"})


def se_calibration_factor(mat: Material, E0_keV):
    """Factor that maps the Salow/Dekker model onto measured SE yields (Lin & Joy 2005, Joy database).

    k(Z, E0) is the smooth trend of delta_LinJoy / delta_model over the 44 tabulated elements; a compound gets
    the atom-fraction mean of k over its elements. Applied only when every element of the material is in the
    Lin-Joy table or not (metals, Si, C, carbides, silicides, ...); oxides, nitrides and polymers keep the uncalibrated
    model, whose escape depth was chosen to give their measured E2 crossovers (O, N, H are not tabulated).
    Without it the escape depth lambda = 9/rho makes light, low-density solids (C) out-yield Au, the reverse
    of measurement, and Au particles on a carbon film would image darker than the film in SE.
    """
    syms = mat.symbols
    if any(s in SE_UNCALIBRATED for s in syms):
        return 1.0
    from .materials import ELEMENTS, mass_to_atomic
    C = _se_calibration_coeffs()
    lnE = np.log(np.clip(np.asarray(E0_keV, float), _CAL_E[0], _CAL_E[-1]))
    c = [np.interp(lnE, np.log(_CAL_E), C[:, j]) for j in range(3)]
    xa = mass_to_atomic(mat.composition)
    k = 0.0
    for s in syms:
        lz = np.log(ELEMENTS[s][0])
        k = k + xa[s] * np.exp(c[0] * lz ** 2 + c[1] * lz + c[2])
    return k


def se_yield(mat: Material, E0_keV, eta=None, lambda_esc_nm=None, eps_eV=30.0, beta=2.0, tilt_deg=0.0,
             material_class="conductor", t_over_lambda=1.0, tilt_model="course", calibrate=True):
    """Order-of-magnitude secondary-electron yield (Salow/Dekker semi-empirical form; Lec 14-15).

    delta_SE1 = 0.5 * |dE/ds|(E0) * lambda_esc / eps * (1 - exp(-R/lambda)) * f_tilt(theta)
    delta     = delta_SE1 * (1 + beta * eta)          (SE2 generated by exiting BSEs; Lec 14: beta ~ 2-3)

    The factor (1 - exp(-R/lambda)), R = Kanaya-Okayama range, gives the behaviour of Lec 14:
      R >> lambda (high E0): only SEs made within lambda of the surface escape -> delta ~ S(E0) lambda / eps
      R << lambda (low E0):  every SE made can escape -> delta ~ E0 / eps -> 0 as E0 -> 0
    so delta has a maximum delta_m at E_m and two crossovers E1, E2 with delta + eta = 1.

    lambda_esc: SE escape depth. Default lambda = lambda_rho / rho with lambda_rho = 9 nm g/cm^3: 0.5 nm (Au),
                1 nm (Cu), 3.3 nm (Al), 4 nm (SiO2), 7.6 nm (PMMA) - inside the Lec 14 ranges (metals 0.5-1 nm,
                insulators 0.5-20 nm) and giving E2 ~ 3 keV for oxides (measured 2-4 keV). Because |dE/ds| is
                also ~ rho, delta_SE1 is only weakly Z-dependent, as observed; material SE contrast comes
                mostly from the SE2 term.
    eps: mean energy to create one SE that can escape (fit parameter; ~30 eV typical for metals)
    calibrate: scale delta_SE1 so that elements (and compounds of tabulated elements) follow the measured
               Lin-Joy universal yield curves; see se_calibration_factor.
    """
    S_eV_per_nm = stopping_power_keV_per_cm(mat, E0_keV) * 1e3 / 1e7
    if lambda_esc_nm is None:
        lambda_esc_nm = LAMBDA_RHO.get(material_class, 9.0) / mat.density
    if eta is None:
        eta = eta_compound(mat, E0_keV)
    R_nm = kanaya_okayama_range_um(mat, E0_keV) * 1e3
    gen = 1.0 - np.exp(-R_nm / lambda_esc_nm)
    d1 = 0.5 * S_eV_per_nm * lambda_esc_nm / eps_eV * gen * se_tilt_factor(tilt_deg, t_over_lambda, tilt_model)
    if calibrate:
        d1 = d1 * se_calibration_factor(mat, E0_keV)
    return d1 * (1 + beta * eta)


# ---------------------------------------------------------------- Eq. (7)
def anderson_hasler_xray_range_um(mat: Material, E0_keV, Ec_keV):
    """X-ray generation range, Anderson & Hasler (1966): R = 0.064 (E0^1.68 - Ec^1.68)/rho  [um]."""
    return 0.064 * (np.asarray(E0_keV, float) ** 1.68 - Ec_keV ** 1.68) / mat.density


# ---------------------------------------------------------------- course-derived results
A0_NM = 0.0529177      # Bohr radius
RY_KEV = 13.6057e-3    # Rydberg energy


def thomas_fermi_alpha(Z, E_keV):
    """Screening parameter of the screened-Rutherford cross section from the Thomas-Fermi (Yukawa)
    potential of MASC 534 Lec 10:  V(r) = -(Z e^2 / r) exp(-mu r),  mu = Z^(1/3) / a0.
    Its Fourier transform gives d sigma/d Omega ∝ 1/(q^2 + mu^2)^2 with q = 2k sin(theta/2), i.e.
    1/(sin^2(theta/2) + alpha)^2 with alpha = (mu / 2k)^2 = Z^(2/3) / (4 k^2 a0^2) = Z^(2/3) Ry / (4 E)
    (non-relativistic k^2 a0^2 = E / Ry).  Numerically alpha = 3.40e-3 Z^(2/3) / E[keV] - exactly the
    screening parameter used by Joy's Monte Carlo (Eq. S1)."""
    return np.asarray(Z, float) ** (2 / 3) * RY_KEV / (4 * np.asarray(E_keV, float))


def eta_thin_film_single_scattering(mat: Material, t_nm, E0_keV):
    """Backscatter coefficient of a free-standing film thin enough for single (unscreened Rutherford)
    scattering, MASC 534 Lec 17 (after Niedrig, J. Appl. Phys. 53, R15 (1982)):
        eta = pi n t Z^2 a0^2 (Ry / E0)^2       (summed over elements for compounds)
    Valid only while eta << 1 and energy loss/multiple scattering are negligible (very thin, light films)."""
    n_nm3 = mat.atom_densities() * 1e-21          # atoms / nm^3
    k = np.pi * np.sum(n_nm3 * mat.Z ** 2) * A0_NM ** 2 * (RY_KEV / E0_keV) ** 2
    return k * np.asarray(t_nm, float)
