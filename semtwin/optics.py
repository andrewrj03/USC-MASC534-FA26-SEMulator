"""Electron-probe formation: probe diameter vs. current, convergence angle and beam energy.

FW50 probe-size model of Barth & Kruit (Optik 101, 101 (1996)), in the form restated by
Hagen & Kruit (J. Vac. Sci. Technol. B 27, 2654 (2009)). Each term is the diameter containing 50 % of the current:

    d_I = sqrt(4 I_p / (pi^2 B_r V)) / alpha     (demagnified source; B_r = reduced brightness)
    d_A = 0.54 lambda / alpha                    (diffraction)
    d_S = 0.18 C_s alpha^3                       (spherical aberration)
    d_C = 0.34 C_c (dE_FWHM / V) alpha           (chromatic aberration)
    d_p = sqrt( [d_I^1.3 + (d_A^4 + d_S^4)^(1.3/4)]^(2/1.3) + d_C^2 )        Eq. (8)

This replaces the older quadrature sum (Goldstein et al. 2018, ch. 2), which over-estimates the probe.
Brightness: B(E0) = B_ref * E0 / E_ref (B_ref quoted at E_ref, i.e. B_r = B_ref / V_ref).

Schottky and cold-FEG optics use EFFECTIVE aberration coefficients calibrated so the model reproduces the
Thermo Fisher Apreo 2 datasheet (DS0508): 1.9 nm at 15 kV / 6.4 nA and 1.2 nm at 1 kV (low current), both
within 3 %. They absorb the immersion/compound-lens design and the vendor's edge-resolution convention, so they
are not lens-design values. The tungsten column is calibrated the same way to the FEI Inspect S50/S60 datasheet
(3.0 nm at 30 kV, 8.0 nm at 3 kV), giving Cs = 1.12 mm, Cc = 1.00 mm. LaB6 keeps generic values (Cs = Cc = 2 mm).
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .analytical import electron_wavelength_nm


@dataclass
class Source:
    name: str
    brightness_ref: float   # A / (m^2 sr) at E_ref
    E_ref_keV: float
    energy_spread_eV: float
    Cs_mm: float = 2.0
    Cc_mm: float = 2.0


# Brightness and energy spread: Goldstein et al. (2018) Table 2.1 (W, LaB6); Schottky practical reduced
# brightness ~1e8 A m^-2 sr^-1 V^-1 (Bronsgeest et al., JVST B 26, 949 (2008)) -> 2.5e12 A m^-2 sr^-1 at 25 kV.
SOURCES = {
    # effective Cs, Cc calibrated to the FEI Inspect S50/S60 datasheet (3.0 nm at 30 kV, 8.0 nm at 3 kV, SE),
    # assuming the spec was measured at ~5 pA
    "Tungsten hairpin": Source("Tungsten hairpin", 1e9, 25.0, 1.5, Cs_mm=1.12, Cc_mm=1.00),
    "LaB6": Source("LaB6", 1e10, 25.0, 1.0),
    "Schottky FEG": Source("Schottky FEG", 2.5e12, 25.0, 0.7, Cs_mm=0.18, Cc_mm=0.10),
    "Cold FEG": Source("Cold FEG", 2.5e13, 25.0, 0.3, Cs_mm=0.18, Cc_mm=0.10),
}


def probe_diameter_nm(Ip_A, E0_keV, alpha_rad, src: Source):
    """FW50 probe diameter (nm), Barth & Kruit (1996). Returns (d_p, parts)."""
    V = E0_keV * 1e3
    Br = src.brightness_ref / (src.E_ref_keV * 1e3)           # reduced brightness, A/(m^2 sr V)
    a = np.asarray(alpha_rad, float)
    dG = np.sqrt(4 * Ip_A / (np.pi ** 2 * Br * V)) / a * 1e9
    dd = 0.54 * electron_wavelength_nm(E0_keV) / a
    ds = 0.18 * src.Cs_mm * 1e-3 * a ** 3 * 1e9
    dc = 0.34 * src.Cc_mm * 1e-3 * (src.energy_spread_eV / V) * a * 1e9
    d = np.sqrt((dG ** 1.3 + (dd ** 4 + ds ** 4) ** (1.3 / 4)) ** (2 / 1.3) + dc ** 2)
    return d, dict(gauss=dG, spherical=ds, chromatic=dc, diffraction=dd)


def optimal_probe(Ip_A, E0_keV, src: Source):
    """Minimise d_p over the convergence semi-angle alpha (numerical scan)."""
    alphas = np.logspace(-4, -0.8, 800)
    d, parts = probe_diameter_nm(Ip_A, E0_keV, alphas, src)
    i = int(np.argmin(d))
    return float(d[i]), float(alphas[i]), {k: float(v[i]) for k, v in parts.items()}


def max_current_for_probe(d_target_nm, E0_keV, src: Source):
    """Largest probe current that still fits in a probe of diameter d_target (bisection)."""
    lo, hi = 1e-14, 1e-5
    if optimal_probe(lo, E0_keV, src)[0] > d_target_nm:
        return 0.0
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if optimal_probe(mid, E0_keV, src)[0] <= d_target_nm:
            lo = mid
        else:
            hi = mid
    return lo
