"""Read real SEM images (Thermo Fisher / FEI TIFF) and measure what the image simulator must reproduce.

Thermo Fisher / FEI microscopes store the full acquisition state as INI text in TIFF tag 34682 (kV, current, dwell,
frame integration, pixel size, detector, contrast/brightness, WD ...). `read_fei_tiff` returns the image without the
data bar plus those parameters; `measure_image` extracts quantities that do not depend on the detector's arbitrary
contrast/brightness (gain/offset) setting:

  * particle segmentation (Otsu threshold on a lightly smoothed image) -> coverage and size distribution;
  * offset-free contrast-to-noise CNR = (S_particle - S_background) / sigma_noise per pixel, with the pixel noise from
    Immerkaer's texture-robust estimator; noise model sigma^2 = g S + sigma0^2 (shot noise + detector floor);
  * the scan-direction filter (detector/amplifier bandwidth): ratio of high-frequency power along x and along y;
  * edge blur: Gaussian sigma that best maps the binary particle mask onto the normalised image near the edges.
"""
from __future__ import annotations

import os
import re

import numpy as np
from scipy import ndimage as ndi

FEI_TAG = 34682


def _ini(text):
    out, sec = {}, None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("[") and line.endswith("]"):
            sec = line[1:-1]
            continue
        if "=" in line and sec:
            k, v = line.split("=", 1)
            out[f"{sec}.{k}"] = v
    return out


def _f(d, k, default=None):
    try:
        return float(d[k])
    except (KeyError, ValueError, TypeError):
        return default


MAX_ANALYSIS_SIDE = 4096          # larger images (stitched montages, 16k x 16k scans) are cropped to the central part


def _read_large_tiff(path_or_file, max_side):
    """Very large TIFF (above PIL's decompression-bomb limit, e.g. a stitched montage): decode into a temporary
    memory-mapped file with tifffile and keep a central max_side x max_side crop at the native pixel size, so the
    noise and blur statistics are unchanged."""
    import tifffile
    if hasattr(path_or_file, "seek"):
        path_or_file.seek(0)
    with tifffile.TiffFile(path_or_file) as tf:
        page = tf.pages[0]
        tag = page.tags.get(FEI_TAG)
        raw = None
        if tag is not None:                      # tifffile parses this tag into a dict: read the raw text instead
            tf.filehandle.seek(tag.valueoffset)
            raw = tf.filehandle.read(tag.count)
        full = page.asarray(out="memmap")
    return full, raw


def read_fei_tiff(path_or_file, max_side=MAX_ANALYSIS_SIDE):
    """Return (image float array without data bar, params dict). Works for 8-bit RGB and 16-bit grey files.
    Images larger than max_side on a side are cropped to their central max_side x max_side region (native pixels);
    p["cropped_from"] then gives the original size."""
    from PIL import Image
    try:
        im = Image.open(path_or_file)
        raw = im.tag_v2.get(FEI_TAG)
        big = im.size[0] * im.size[1] > 4 * max_side ** 2
        full = None if big else np.asarray(im)
    except Image.DecompressionBombError:
        big = True
    if big:
        full, raw = _read_large_tiff(path_or_file, max_side)
    if raw is None:
        raise ValueError("No Thermo Fisher/FEI metadata (TIFF tag 34682) in this file.")
    txt = raw.decode("latin1", "ignore") if isinstance(raw, bytes) else str(raw)
    d = _ini(txt)
    ny = int(_f(d, "Image.ResolutionY", full.shape[0]))
    shape0 = (min(ny, full.shape[0]), full.shape[1])
    y0 = max((shape0[0] - max_side) // 2, 0)
    x0 = max((shape0[1] - max_side) // 2, 0)
    a = np.asarray(full[y0:min(y0 + max_side, shape0[0]), x0:x0 + max_side]).astype(float)   # data bar dropped
    bits = 8 if full.dtype == np.uint8 else 16
    del full
    if a.ndim == 3:
        a = a[..., :3].mean(axis=2)
    det = d.get("Detectors.Name", "")
    p = dict(
        system=d.get("System.SystemType", ""), detector=det, signal=d.get(f"{det}.Signal", d.get("Detectors.Mode", "")),
        detector_setting=d.get(f"{det}.Setting", ""), E0_keV=_f(d, "EBeam.HV", 0) / 1e3,
        Ip_A=_f(d, "EBeam.BeamCurrent"), dwell_s=_f(d, "Scan.Dwelltime", _f(d, "EScan.Dwell")),
        integrate=int(_f(d, "Scan.Integrate", 1) or 1), line_integration=int(_f(d, "EScan.LineIntegration", 1) or 1),
        pixel_nm=_f(d, "Scan.PixelWidth", 0) * 1e9, hfw_um=_f(d, "EBeam.HFW", 0) * 1e6, wd_mm=_f(d, "EBeam.WD", 0) * 1e3,
        aperture_um=_f(d, "EBeam.ApertureDiameter", 0) * 1e6, tilt_deg=np.degrees(_f(d, "EBeam.StageTa", 0) or 0),
        pressure_Pa=_f(d, "Vacuum.ChPressure"), contrast=_f(d, f"{det}.Contrast"), brightness=_f(d, f"{det}.Brightness"),
        bits=bits, date=d.get("User.Date", ""), nx=a.shape[1], ny=a.shape[0],
        cropped_from=(shape0 if a.shape != shape0 else None))
    p["electrons_per_pixel"] = (p["Ip_A"] or 0) * (p["dwell_s"] or 0) * p["integrate"] * p["line_integration"] / 1.602e-19
    return a, p


def _otsu(x, bins=256):
    h, e = np.histogram(x, bins=bins)
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    return c[np.argmax(w0 * w1 * (m0 - m1) ** 2)]


_IMMERKAER = np.array([[1, -2, 1], [-2, 4, -2], [1, -2, 1]], float)


def noise_sigma(a, region):
    """Pixel noise robust to sample texture (Immerkaer, CVIU 64, 300 (1996))."""
    conv = ndi.convolve(a, _IMMERKAER)
    return float(np.sqrt(np.pi / 2) * np.mean(np.abs(conv[region])) / 6)


def scan_filter_tau(a, size=1024):
    """Time constant (in units of the dwell time) of a single-pole filter acting along the fast-scan (x) direction,
    from the ratio of high-frequency power along x and along y: |H(f)|^2 = 1 / (1 + (2 pi f tau)^2)."""
    n = min(size, a.shape[0] - 64, a.shape[1] - 64)
    y0, x0 = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
    patch = a[y0:y0 + n, x0:x0 + n]
    sx = (np.abs(np.fft.rfft(patch - patch.mean(1, keepdims=True), axis=1)) ** 2).mean(0)
    sy = (np.abs(np.fft.rfft(patch - patch.mean(0, keepdims=True), axis=0)) ** 2).mean(1)
    taus = []
    a_grid = np.linspace(0.0, 0.99, 991)
    for fr in (0.35, 0.40, 0.45):
        i = int(fr * n)
        ratio = sx[i - 4:i + 5].mean() / sy[i - 4:i + 5].mean()
        if ratio < 0.95:
            # discrete single-pole filter y[n] = (1-a) x[n] + a y[n-1]: |H|^2 = (1-a)^2 / (1 - 2a cos 2pi f + a^2)
            # power across the scan (y) is white but reduced by the filter's power gain (1-a)/(1+a)
            H2 = (1 - a_grid) ** 2 / (1 - 2 * a_grid * np.cos(2 * np.pi * fr) + a_grid ** 2) \
                / ((1 - a_grid) / (1 + a_grid))
            ag = a_grid[int(np.argmin(np.abs(H2 - ratio)))]
            if ag > 0:
                taus.append(-1.0 / np.log(ag))
    return float(np.median(taus)) if taus else 0.0


def measure_image(a, pixel_nm, dwell_s=None):
    """Offset-independent image metrics of a particles-on-substrate image (see module docstring)."""
    sm = ndi.gaussian_filter(a, 1.5)
    t = _otsu(sm)
    mask = ndi.binary_opening(sm > t, iterations=1)
    inner_p = ndi.binary_erosion(mask, iterations=6)
    inner_b = ndi.binary_erosion(~mask, iterations=6)
    Sp, Sb = float(a[inner_p].mean()), float(a[inner_b].mean())
    sig_b, sig_p = noise_sigma(a, inner_b), noise_sigma(a, inner_p)
    # sigma^2 = g*S + sigma0^2 (shot noise with gain g + signal-independent floor), assuming zero display offset
    g = max((sig_p ** 2 - sig_b ** 2) / max(Sp - Sb, 1e-9), 1e-12)
    sigma0 = float(np.sqrt(max(sig_b ** 2 - g * Sb, 0.0)))
    n_eff_particle = (Sp / sig_p) ** 2               # effective counts per pixel (upper bound if offset > 0)
    # edge blur: Gaussian sigma that maps the binary mask onto the (unsmoothed) normalised image near edges
    norm = (ndi.gaussian_filter(a, 0.5) - Sb) / max(Sp - Sb, 1e-9)
    edge = ndi.binary_dilation(mask, iterations=6) & ~ndi.binary_erosion(mask, iterations=6)
    best = (np.inf, 0.0)
    for s in np.linspace(0.3, 6, 58):
        e = np.mean((ndi.gaussian_filter(mask.astype(float), s) - norm)[edge] ** 2)
        if e < best[0]:
            best = (e, s)
    lab, n = ndi.label(mask)
    areas = ndi.sum(np.ones_like(a), lab, index=np.arange(1, n + 1)) if n else np.array([])
    areas = areas[areas >= 9]                    # ignore objects of < 3x3 pixels
    d_um = 2 * np.sqrt(areas / np.pi) * pixel_nm / 1e3
    lo, hi = np.percentile(a, [0.5, 99.5])
    return dict(threshold=float(t), coverage=float(mask.mean()), n_particles=int(len(d_um)),
                d_median_um=float(np.median(d_um)) if len(d_um) else 0.0,
                d_lognorm_sigma=float(np.std(np.log(d_um))) if len(d_um) > 2 else 0.0,
                d_p90_um=float(np.percentile(d_um, 90)) if len(d_um) else 0.0,
                S_particle=Sp, S_background=Sb, noise_background=sig_b, noise_particle=sig_p,
                noise_floor=sigma0, n_eff_particle=float(n_eff_particle),
                cnr_per_pixel=float((Sp - Sb) / max(np.hypot(sig_b, sig_p) / np.sqrt(2), 1e-9)),
                display_background=float((Sb - lo) / (hi - lo)), display_particle=float((Sp - lo) / (hi - lo)),
                scan_tau_dwell=scan_filter_tau(a),
                edge_sigma_px=float(best[1]), edge_sigma_nm=float(best[1] * pixel_nm), mask=mask)


# ---------------------------------------------------------------- simulate an image like a real one
from .detection import ETD as _ETD, BSE_CH as _BSE_CH
DETECTOR_MAP = {"ETD": _ETD, "CBS": _BSE_CH, "DBS": _BSE_CH, "BSED": _BSE_CH, "vCD": _BSE_CH}


def guess_material(filename):
    """Particle material from a file name (Gd -> GdPO4, La -> LaPO4); default Cu."""
    f = os.path.basename(filename).lower()
    return "GdPO4" if "gd" in f else "LaPO4" if "la" in f else "Cu"


def simulate_like(params, meas, particle, substrate="C", npix=768, seed=1, source="Schottky FEG", refit=True,
                  appearance=None):
    """Simulate an image with the acquisition parameters and particle statistics of a real image. With refit, the
    phantom's median size and coverage are corrected once so that the SIMULATED image measures like the real one
    (agglomerates are segmented into smaller objects than they are drawn)."""
    if refit:
        sim0, _ = simulate_like(params, meas, particle, substrate, npix, seed, source, refit=False,
                                appearance=appearance)
        m0 = measure_image(sim0, params["pixel_nm"])
        meas = dict(meas, d_median_um=meas["d_median_um"] ** 2 / max(m0["d_median_um"], 1e-6),
                    coverage=float(np.clip(meas["coverage"] ** 2 / max(m0["coverage"], 1e-6), 0.02, 0.8)))
    from .imaging import particle_phantom, render, IMAGE_CALIBRATION, INSULATING, PHANTOM_CALIBRATION
    from .planner import eta_for, mc_summary, thickness_response
    from .analytical import se_yield, kanaya_okayama_range_um
    from .materials import get_material
    from .optics import SOURCES, optimal_probe
    from .detection import DETECTORS, ETD, bse_dqe
    det_key = DETECTOR_MAP.get(params["detector"], ETD)
    det = DETECTORS[det_key]
    px = params["pixel_nm"]
    look = dict(PHANTOM_CALIBRATION[det.signal], **(appearance or {}))
    ph = particle_phantom(px * npix, npix, [particle], substrate, meas["d_median_um"] * 1e3,
                          meas["d_lognorm_sigma"], meas["coverage"], seed=seed, **look)
    E0 = params["E0_keV"]
    names = ph.phase_names
    eta = [eta_for(n, E0) for n in names]
    d1 = [se_yield(get_material(n), E0, eta=0.0) for n in names]
    Z = [get_material(n).mean_Z for n in names]
    dp = optimal_probe(params["Ip_A"], E0, SOURCES[source])[0]
    r50 = mc_summary(particle, E0)["r50"]
    R = kanaya_okayama_range_um(get_material(particle), E0) * 1e3
    is_se = det.signal == "SE"
    cal = dict(IMAGE_CALIBRATION[det.signal])
    if not (det.signal == "SE" and particle in INSULATING):
        cal.update(charging=0.0, insulator_se_boost=1.0)
    out = render(ph, eta, Z, d1, E0_keV=E0, Ip_A=params["Ip_A"], dwell_s=params["dwell_s"],
                 detector_signal=det.signal, collection_eff=det.collection_eff, probe_nm=dp, bse_r50_nm=r50,
                 seed=seed, range_nm=0.5 * R, insulating_phases=(particle,),
                 dqe=bse_dqe(det, E0, params["Ip_A"]), noise_floor_frac=det.noise_floor_frac,
                 scan_tau_dwell=det.scan_tau_dwell,
                 frames=params["integrate"] * params["line_integration"],
                 thickness_response={1: thickness_response(particle, substrate, float(E0))},
                 acquisition_blur_px=det.acquisition_blur_px, **cal)
    return out["counts"], ph


KEYS = [("coverage", "coverage", "{:.2f}"), ("d_median_um", "median size (um)", "{:.2f}"),
        ("cnr_per_pixel", "CNR per pixel", "{:.0f}"), ("edge_sigma_px", "edge blur sigma (px)", "{:.2f}"),
        ("scan_tau_dwell", "scan filter tau / dwell", "{:.2f}"), ("display_background", "display: background", "{:.2f}"),
        ("display_particle", "display: particles", "{:.2f}")]


