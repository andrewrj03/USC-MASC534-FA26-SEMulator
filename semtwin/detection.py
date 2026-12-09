"""Signal statistics: contrast, Rose visibility criterion, SNR, dwell and frame time.

Rose criterion (Rose 1948; Goldstein et al. 2018, Ch. 4): a feature of contrast C is
visible when the signal difference exceeds 5x the noise,

    C > 5 / sqrt(n_det)            ->   n_det >= 25 / C^2                    Eq. (9)

with n_det the detected signal electrons per pixel (Poisson). For a detector with
combined yield-collection efficiency eps (= signal yield x collection efficiency),
the incident electrons per pixel and probe current needed to reach n_det are

    n_beam = n_det / eps,     I_th = n_beam e N_pix / t_frame               Eq. (10)

which for N_pix = 1e6 recovers I_th = 4e-12 / (eps C^2 t_f)  [A].
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

E_CHARGE = 1.602176634e-19


@dataclass
class Detector:
    name: str
    signal: str                 # 'SE', 'BSE' or 'X-ray'
    collection_eff: float       # fraction of emitted signal electrons that are detected
    min_kV: float = 0.0         # practical lower limit for useful efficiency
    note: str = ""
    location: str = "chamber"   # 'chamber' | 'in-lens' | 'in-column'
    vendor_names: str = ""      # equivalent names on common instruments (check your own SEM)
    immersion: bool = False     # works best with the sample inside the lens field (magnetic immersion)
    low_vacuum: bool = False    # usable in variable-pressure / low-vacuum mode
    best_for: str = ""
    # Measured detector-chain behaviour (image formation; validation/real_image_comparison.py):
    scan_tau_dwell: float = 0.0     # single-pole filter along the fast scan, time constant in units of the dwell
    dqe: float = 1.0                # counting efficiency of the detector chain (noise-equivalent), on top of collection
    noise_floor_frac: float = 0.0   # signal-independent electronic noise, as a fraction of the brightest phase signal
    acquisition_blur_px: float = 0.0  # residual blur in pixels (frame-integration drift correction, scan over pixel)


def _frac_se_below(E_eV, phi=4.5):
    """Chung-Everhart CDF (fraction of SEs emitted below E)."""
    return E_eV ** 2 * (E_eV + 3 * phi) / (E_eV + phi) ** 3


ETD = "ETD – Everhart–Thornley (chamber SE)"
T2 = "In-lens SE (T2 / TLD-type)"
T3 = "In-column low-energy SE (T3-type)"
T1 = "In-lens BSE (T1-type, segmented)"
BSE_CH = "Chamber BSE – solid-state diode (retractable)"
LVD = "Low-vacuum SE (LVD / GSED-type)"
SDD = "EDS – silicon drift detector (SDD)"
SILI = "EDS – Si(Li) (legacy)"

# Collection efficiencies are representative assumptions (adjust to your instrument). Vendor names are the
# common equivalents, e.g. Thermo Fisher Trinity: T1 = lower in-lens BSE, T2 = in-lens SE, T3 = in-column SE
# that receives only the lowest-energy (< ~2 eV) SEs.
DETECTORS = {
    ETD: Detector(ETD, "SE", 0.5, 0.5, "Positive collector grid (+200–300 V); SE1+SE2+SE3; side 'lighting' gives "
                  "a 3-D topographic look.", "chamber", "Thermo ETD · Zeiss SE2 · JEOL LED", False, False,
                  "Topography at medium/high kV, rough or large samples"),
    T2: Detector(T2, "SE", 0.7, 0.2, "Lens field collects SEs from near the beam axis → SE1-rich, highest surface "
                 "resolution at low kV and short WD.", "in-lens", "Thermo T2 / TLD-SE · Zeiss InLens · JEOL UED",
                 True, False, "High-resolution topography at 0.5–5 kV"),
    T3: Detector(T3, "SE", round(0.8 * _frac_se_below(2.0), 3), 0.2, "Receives only the slowest SEs (< ~2 eV, "
                 f"≈{_frac_se_below(2.0) * 100:.0f} % of the SE spectrum): most surface-sensitive signal, "
                 "ultrathin layers and surface contamination.", "in-column", "Thermo T3 (optional on Apreo)", True,
                 False, "Surface-specific contrast at ≤ 2 kV"),
    T1: Detector(T1, "BSE", 0.5, 1.0, "Lower in-lens BSE detector close to the sample: large solid angle, works at "
                 "low kV and pA currents. A+B segments = composition, A−B = topography.", "in-lens",
                 "Thermo T1 · Zeiss EsB (in-column, energy-selective BSE)", True, False,
                 "Compositional contrast at 1–5 kV (small features, beam-sensitive samples)"),
    BSE_CH: Detector(BSE_CH, "BSE", 0.4, 4.0, "Annular Si p–n diode under the pole piece; 3.6 eV per e–h pair; "
                     "dead layer makes it inefficient below ~3–5 kV. Segmented versions give A±B modes.", "chamber",
                     "Thermo CBS/DBS · Zeiss AsB/HDBSD · JEOL BED · 'SSD-BSD'", False, True,
                     "Compositional (Z) contrast at ≥ 5 kV; works in low vacuum"),
    LVD: Detector(LVD, "SE", 0.3, 3.0, "Gas-cascade amplification of SEs in variable-pressure mode; positive ions "
                  "from the gas neutralise charge on uncoated insulators.", "chamber",
                  "Thermo LVD/GSED · Zeiss VPSE/C2D · JEOL LV-SED", False, True,
                  "Uncoated insulators, wet/outgassing samples"),
    SDD: Detector(SDD, "X-ray", 1.0, 0.0, "Silicon drift detector: ~125–130 eV at Mn Kα, Peltier-cooled, "
                  "≥100 kcps input; the modern standard for EDS.", "chamber", "Oxford, Bruker, EDAX, Thermo",
                  False, True, "Elemental composition: spot analysis and maps"),
    SILI: Detector(SILI, "X-ray", 1.0, 0.0, "Lithium-drifted Si, LN₂-cooled; similar resolution but ~10× lower "
                   "throughput than an SDD.", "chamber", "older EDS systems", False, True,
                   "Elemental composition (slow)"),
}
# Detector-chain calibration measured on real images from the USC CNI Thermo Fisher Helios G4 PFIB UXe
# (validation/real_image_comparison.py; GdPO4 and LaPO4 powders on carbon, carbon coated):
#  * ETD (SE, 15 kV, 5 us dwell): high-frequency power along the scan line is far below that across it ->
#    single-pole scan filter with tau = 1.6 dwell (exact discrete-filter fit; the acquisition filter is matched to
#    the dwell time).
#  * CBS (BSE, 10 kV, 1.6 nA, 5 us x 5 frames, 4 images): pixel noise sigma^2 = g S + sigma0^2 gives ~0.1 counted
#    per backscattered electron and an electronic floor of ~0.6 % of the particle signal; the closed-loop fit to the
#    measured CNR (69) and particle/background noise ratio (1.51) gives DQE 0.20 (x collection 0.4) and a 0.7 %
#    floor. Weak scan filter (tau ~ 0.2 dwell).
DETECTORS[ETD].scan_tau_dwell = 1.6
DETECTORS[BSE_CH].scan_tau_dwell = 0.2
DETECTORS[BSE_CH].dqe = 0.20
DETECTORS[BSE_CH].noise_floor_frac = 0.007
#  * CBS edge blur is 1.6-1.8 px at both 193 and 270 nm pixels, of which probe + electron range + thin edges explain
#    ~0.8 px; the rest (~1.4 px, constant in pixels) is a signal blur before detection (the pixel noise stays white):
#    focus spread over particles several um tall and fuzzy agglomerate edges. Applied as a residual blur.
DETECTORS[BSE_CH].acquisition_blur_px = 1.4

# ---- Energy response of solid-state BSE diodes, measured on 774 annotated images (validation/kv_dataset_calibration.py)
# A diode collects (E_BSE - E_dead) / 3.6 eV electron-hole pairs per backscattered electron (Radzimski 1987; Liebel et al.
# 2011), while the amplifier noise is fixed. With N detected BSEs per pixel the signal-to-noise ratio is that of
#     n_eff = N * Edep^2 / (Edep^2 + K * I_ref / I),   Edep = f_E * E0 - E_th,   f_E = mean E_BSE / E0 = 0.69
# (f_E from this code's Monte Carlo for Fe-Cr steel, 3-30 kV). E_th lumps the entrance dead layer and the discriminator;
# K is the amplifier noise in keV^2 per detected electron at I_ref = 1.6 nA (noise power scales as 1/I at fixed dwell).
# Fitted to the measured carbide/matrix CNR at 10 and 20 kV relative to 5 kV (same field, detector and dwell, short dwell)
# on four SEMs. Two ratios fix two parameters per instrument: these are calibrations; the split-half test (fit on Nital
# fields, predict Vilella fields) is the check. Zeiss: K at the fit bound (BSE at 5 kV is essentially noise there).
BSE_MEAN_ENERGY_FRACTION = 0.69
BSE_I_REF_A = 1.6e-9
BSE_RESPONSE_PROFILES = {
    "Thermo Fisher Helios G4 PFIB (CBS)": dict(E_th_keV=3.35, K_keV2=0.0355, n_fields=17),
    "Thermo Fisher Helios NanoLab (BSE)": dict(E_th_keV=2.05, K_keV2=44.7, n_fields=24),
    "TESCAN VEGA3 (BSE)": dict(E_th_keV=2.40, K_keV2=56.2, n_fields=17),
    "Zeiss Gemini (BSD)": dict(E_th_keV=2.95, K_keV2=1e+03, n_fields=23),
    "Average of the four instruments": dict(E_th_keV=2.05, K_keV2=224, n_fields=81),
    "Ideal (no dead layer, no amplifier noise)": dict(E_th_keV=0.0, K_keV2=0.0, n_fields=0),
}
DEFAULT_BSE_PROFILE = "Thermo Fisher Helios G4 PFIB (CBS)"


def bse_energy_response(E0_keV, Ip_A=BSE_I_REF_A, profile=None):
    """Fraction of the ideal BSE counting statistics a solid-state diode delivers at beam energy E0 (0-1)."""
    p = BSE_RESPONSE_PROFILES[profile or DEFAULT_BSE_PROFILE]
    edep = BSE_MEAN_ENERGY_FRACTION * float(E0_keV) - p["E_th_keV"]
    if edep <= 0:
        return 0.0
    k = p["K_keV2"] * BSE_I_REF_A / max(float(Ip_A), 1e-15)
    return edep ** 2 / (edep ** 2 + k)


def bse_dqe(det, E0_keV, Ip_A=BSE_I_REF_A, profile=None):
    """DQE of a BSE detector at E0: the chain DQE measured at 10 kV / 1.6 nA (Helios CBS, see above) scaled by the
    measured energy response. SE detectors are returned unchanged."""
    if det.signal != "BSE":
        return det.dqe
    ref = bse_energy_response(10.0, BSE_I_REF_A, profile)
    return det.dqe * bse_energy_response(E0_keV, Ip_A, profile) / max(ref, 1e-9)


IMAGING = [k for k, d in DETECTORS.items() if d.signal in ("SE", "BSE")]
EDS = [k for k, d in DETECTORS.items() if d.signal == "X-ray"]

# EDS detector electronics (paralysable dead time): process time tau (s)
EDS_PROCESS_TIME = {SDD: 2e-6, SILI: 20e-6}


def weber_contrast(S1, S2):
    """C = |S2 - S1| / max(S1, S2)  (Goldstein's definition)."""
    S1, S2 = float(S1), float(S2)
    return abs(S2 - S1) / max(S1, S2, 1e-30)


def required_detected_counts(C, k_rose=5.0):
    return (k_rose / max(C, 1e-9)) ** 2


def threshold_current_A(C, eps, t_frame_s, n_pixels=1e6, k_rose=5.0):
    n_det = required_detected_counts(C, k_rose)
    return n_det / eps * E_CHARGE * n_pixels / t_frame_s


def min_dwell_time_s(C, eps, Ip_A, k_rose=5.0):
    n_det = required_detected_counts(C, k_rose)
    return n_det / eps * E_CHARGE / Ip_A


def detected_counts(Ip_A, dwell_s, signal_yield, collection_eff):
    return Ip_A * dwell_s / E_CHARGE * signal_yield * collection_eff


def contrast_snr(S1_counts, S2_counts):
    """Per-pixel contrast-to-noise ratio, |S1 - S2| / sqrt(max(S1, S2)) = C sqrt(n).
    Rose criterion: feature is visible when this exceeds ~5."""
    return abs(S1_counts - S2_counts) / np.sqrt(max(S1_counts, S2_counts, 1e-30))
