"""Focus and astigmatism from image pairs (physics model calibrated on the DeepFocus dataset).

Physics
-------
Two-fold astigmatism with astigmatism vector a = (a_x, a_y) (nm) and defocus z (nm) maps a uniformly filled
aperture of semi-angle alpha into a probe whose covariance is (alpha^2/4) M M^T with
M = z I + (1/2)[[a_x, a_y], [a_y, -a_x]]  (geometric optics; Reimer 1998 Sec. 2.3, same model as
components.astigmatic_probe).  The probe variance along image direction theta is therefore

    sigma^2(theta) = sigma0^2 + (alpha^2/4) [ z^2 + |a|^2/4 + z (a_x cos 2theta + a_y sin 2theta) ].

The image power spectrum is P(f, theta) = |O(f)|^2 |MTF|^2 + N, and at low frequency the MTF of any probe is
exp(-2 pi^2 sigma^2 f^2).  For two images of the SAME area the specimen term |O|^2 cancels:

    ln(S_1 / S_2) = b - 4 pi^2 f^2 [sigma_1^2(theta) - sigma_2^2(theta)],      S = P - N.

For a pair taken at focus settings z_1 = z + delta/2 and z_2 = z - delta/2 with the same astigmatism,

    d_sigma^2(theta) = (alpha^2/4) delta [ 2 z + a_x cos 2theta + a_y sin 2theta ],

which is LINEAR in the unknown defocus and astigmatism.  Fitting c0 + c1 cos 2theta + c2 sin 2theta to the
measured d_sigma^2(theta) gives z = 2 c0/(alpha^2 delta) and (a_x, a_y) = 4 (c1, c2)/(alpha^2 delta).  This is the
same two-image idea as MAPFoSt (Binding et al. 2013) and DeepFocus (Schubert et al. 2024), written as a closed form.

The stigmator setting s (instrument units) adds a quadrupole: a = kappa R(2 theta0) (s - s_best), so
one stigmator unit corresponds to kappa nm of astigmatic focus difference.  alpha, kappa, theta0 are fitted to
the DeepFocus data in validation/deepfocus_calibration.py and stored in semtwin/data/deepfocus_calibration.json.
"""
from __future__ import annotations

import json
import os

import numpy as np

N_THETA = 12                      # 15 deg bins over 0..180 deg
F_EDGES = np.geomspace(0.002, 0.5, 31)   # cycles / pixel
F_MID = np.sqrt(F_EDGES[1:] * F_EDGES[:-1])
THETA_MID = (np.arange(N_THETA) + 0.5) * np.pi / N_THETA
NOISE_BAND = (0.05, 0.25)    # flat (white) detector-noise plateau of defocused low-kV images

_CAL_PATH = os.path.join(os.path.dirname(__file__), "data", "deepfocus_calibration.json")


# ------------------------------------------------------------------ spectra
def directional_psd(img):
    """Angle- and frequency-binned power spectrum of a 2-D image.

    Returns dict(P=[N_THETA, len(F_MID)] mean power per bin, N=[N_THETA] white-noise floor, n=[...] bin counts).
    theta is the direction of the spatial-frequency vector (0 = along x, the scan direction)."""
    a = np.asarray(img, dtype=np.float64)
    a = a - a.mean()
    ny, nx = a.shape
    w = np.outer(np.hanning(ny), np.hanning(nx))
    F = np.fft.rfft2(a * w)
    pw = (F.real ** 2 + F.imag ** 2) / (w ** 2).sum()
    fy = np.fft.fftfreq(ny)[:, None]
    fx = np.fft.rfftfreq(nx)[None, :]
    fr = np.hypot(fx, fy)
    th = np.mod(np.arctan2(fy, fx), np.pi)
    ti = np.minimum((th / np.pi * N_THETA).astype(int), N_THETA - 1)
    fi = np.searchsorted(F_EDGES, fr) - 1
    ok = (fi >= 0) & (fi < len(F_MID))
    idx = (ti * len(F_MID) + fi)[ok]
    s = np.bincount(idx, pw[ok], minlength=N_THETA * len(F_MID)).reshape(N_THETA, -1)
    n = np.bincount(idx, minlength=N_THETA * len(F_MID)).reshape(N_THETA, -1)
    P = s / np.maximum(n, 1)
    band = (F_MID >= NOISE_BAND[0]) & (F_MID <= NOISE_BAND[1])
    N = P[:, band].min(axis=1)          # lowest binned power on the plateau = white-noise floor
    return {"P": P.astype(np.float32), "N": N.astype(np.float32), "n": n.astype(np.int32)}


def psd_of_file(path):
    from PIL import Image
    return directional_psd(np.array(Image.open(path).convert("L")))


# ------------------------------------------------------------------ pair measurement
def pair_dsigma2(psd1, psd2, snr=4.0, fmin=0.0035, max_drop=4.0, min_bins=3):
    """sigma_1^2(theta) - sigma_2^2(theta) in px^2 for two images of the same area.

    Per theta bin, fit ln(S1/S2) = b - 4 pi^2 f^2 d over frequency bins where both spectra are at least `snr` times
    the noise floor, f >= fmin and the attenuation is below `max_drop` nepers (stays in the low-f Gaussian regime).
    Returns (d [N_THETA], err [N_THETA], nbins [N_THETA]); bins without enough data give nan."""
    d = np.full(N_THETA, np.nan)
    e = np.full(N_THETA, np.nan)
    nb = np.zeros(N_THETA, int)
    x = -4 * np.pi ** 2 * F_MID ** 2
    for k in range(N_THETA):
        S1 = psd1["P"][k] - psd1["N"][k]
        S2 = psd2["P"][k] - psd2["N"][k]
        good = (S1 > snr * psd1["N"][k]) & (S2 > snr * psd2["N"][k]) & (F_MID >= fmin)
        if good.sum() < min_bins:
            continue
        y = np.log(S1[good] / S2[good])
        # stay in the low-frequency regime: drop bins beyond the first large attenuation
        y0 = y[0]
        keep = np.abs(y - y0) <= max_drop
        xs, ys = x[good][keep], y[keep]
        if len(xs) < min_bins:
            continue
        # relative weight ~ sqrt(counts) (more Fourier samples per bin at higher f)
        wts = np.sqrt(np.minimum(psd1["n"][k][good][keep], psd2["n"][k][good][keep]).astype(float))
        A = np.vstack([np.ones_like(xs), xs]).T * wts[:, None]
        coef, res, *_ = np.linalg.lstsq(A, ys * wts, rcond=None)
        d[k] = coef[1]
        r = ys - (coef[0] + coef[1] * xs)
        dof = max(len(xs) - 2, 1)
        cov = np.linalg.pinv(A.T @ A) * (np.sum((r * wts) ** 2) / dof)
        e[k] = np.sqrt(max(cov[1, 1], 1e-12)) + 0.02 * abs(coef[1]) + 0.05
        nb[k] = len(xs)
    return d, e, nb


def harmonic_fit(d, e, theta=THETA_MID):
    """Weighted fit d(theta) = c0 + c1 cos 2theta + c2 sin 2theta. Returns (c [3], cov [3x3]) or (None, None)."""
    ok = np.isfinite(d) & np.isfinite(e)
    if ok.sum() < 4:
        return None, None
    A = np.vstack([np.ones(ok.sum()), np.cos(2 * theta[ok]), np.sin(2 * theta[ok])]).T
    w = 1.0 / e[ok]
    c, *_ = np.linalg.lstsq(A * w[:, None], d[ok] * w, rcond=None)
    cov = np.linalg.pinv((A * w[:, None]).T @ (A * w[:, None]))
    return c, cov


# ------------------------------------------------------------------ calibration + inversion
def load_calibration(path=_CAL_PATH):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def physics_estimate(c, delta_nm, cal, pixel_nm=None):
    """Closed-form inversion of the harmonic coefficients c = (c0, c1, c2) [px^2] of one pair.

    Returns (z_nm, ds_x, ds_y): defocus of the pair midpoint relative to best focus (DeepFocus sign: wd - wd_best)
    and stigmator offset from the best setting (instrument units)."""
    px = pixel_nm or cal["pixel_nm"]
    k = cal["k"]
    c = np.asarray(c, float)
    z = c[0] * px ** 2 / (2 * k * delta_nm) - cal["z_offset_nm"]
    a = c[1:] * px ** 2 / (k * delta_nm) - np.array(cal["b_nm"])
    ds = np.linalg.solve(np.array(cal["G_nm_per_unit"]), a)
    return float(z), float(ds[0]), float(ds[1])


def assistant_features(dsig2_px2, delta_nm, p_nm, est, pixel_nm=10.0):
    """Feature vector for the learned correction: physics estimate, its nonlinear terms, the 12 directional
    blur changes per unit step, log step size and the number of usable directions."""
    z, sx, sy = est
    S = np.hypot(sx, sy)
    zp = z / 1e3
    d = np.nan_to_num(np.asarray(dsig2_px2, float)) * pixel_nm ** 2 / delta_nm
    nok = float(np.isfinite(np.asarray(dsig2_px2, float)).sum())
    return np.r_[zp, sx, sy, np.log(p_nm), nok, d, abs(zp), S, zp * S, sx * S, sy * S]


def fit_ridge(X, Y, lam=100.0):
    """Ridge regression on standardised features (intercept unpenalised). Y has one column per target."""
    X = np.asarray(X, float)
    mu, sd = X.mean(0), X.std(0) + 1e-9
    Z = np.c_[np.ones(len(X)), (X - mu) / sd]
    I = np.eye(Z.shape[1])
    I[0, 0] = 0
    W = np.linalg.solve(Z.T @ Z + lam * I, Z.T @ np.asarray(Y, float))
    return {"mu": mu.tolist(), "sd": sd.tolist(), "W": W.tolist(), "lam": lam}


def apply_ridge(model, x):
    x = np.asarray(x, float)
    z = np.r_[1.0, (x - np.array(model["mu"])) / np.array(model["sd"])]
    return z @ np.array(model["W"])


def invert_pair(psd_minus, psd_plus, delta_nm, cal=None, pixel_nm=None, use_ml=False):
    """Defocus and stigmator correction from two images of the same area.

    psd_minus / psd_plus: directional_psd of the images taken at working distance  wd - delta/2  and
    wd + delta/2 (the second image has the LARGER working distance).  Returns a dict:
      z_um        defocus of the midpoint, wd - wd_best (um)
      ds          stigmator offset (s - s_best), instrument units (x, y)
      dwd_um      working-distance change that refocuses the midpoint (= -z)
      dstig       stigmator change that removes the astigmatism (= -ds)
      quality     usable directions (of 12); below 6 the estimate is unreliable
      method      'physics' or 'physics+ridge'
    use_ml=True adds the ridge correction. It is off by default: it helped slightly on held-out training
    locations but not on the external validation set (README Sec. III J).
    """
    cal = cal or load_calibration()
    if cal is None:
        return {"ok": False, "reason": "no calibration file"}
    px = pixel_nm or cal["pixel_nm"]
    d, e, nb = pair_dsigma2(psd_plus, psd_minus)
    c, cov = harmonic_fit(d, e)
    q = int(np.isfinite(d).sum())
    if c is None:
        return {"ok": False, "quality": q, "reason": "too few usable directions (image too blurred or noisy)"}
    est = physics_estimate(c, delta_nm, cal, px)
    method = "physics"
    if use_ml and cal.get("ridge"):
        corr = apply_ridge(cal["ridge"], assistant_features(d, delta_nm, delta_nm / 2, est, px))
        est = (est[0] + corr[0], est[1] + corr[1], est[2] + corr[2])
        method = "physics+ridge"
    z, sx, sy = est
    return {"ok": True, "z_um": z / 1e3, "ds": [sx, sy], "dwd_um": -z / 1e3, "dstig": [-sx, -sy],
            "quality": q, "method": method, "c_px2": c.tolist(), "dsigma2_px2": d.tolist()}


def expected_error(cal, z_um, stig_units):
    """Typical (median) error of one +-5 um pair reading, looked up from the held-out and validation results.

    Defocus error is the larger of the value for this |defocus| (validation set, weak astigmatism) and the value
    for this much astigmatism (held-out training locations).  Returns (defocus_um, stigmator_units) or None.
    """
    acc = (cal or {}).get("accuracy")
    if not acc:
        return None
    zi = min(np.searchsorted(acc["z_bins_um"], abs(z_um), side="right") - 1, len(acc["z_err_um"]) - 1)
    si = min(np.searchsorted(acc["stig_bins_units"], abs(stig_units), side="right") - 1, len(acc["z_err_um_by_stig"]) - 1)
    zi, si = max(zi, 0), max(si, 0)
    return max(acc["z_err_um"][zi], acc["z_err_um_by_stig"][si]), acc["stig_err_by_stig"][si]


def synthetic_pair(img, z_nm, ds, delta_nm, cal, pixel_nm=None, sigma0_px=1.0, noise=0.0, seed=0):
    """Blur a sharp image with the calibrated astigmatic probe at focus z -+ delta/2 (for tests and the demo)."""
    from .components import anisotropic_blur
    px = pixel_nm or cal["pixel_nm"]
    alpha = cal["alpha_mrad"] * 1e-3
    a = np.array(cal["G_nm_per_unit"]) @ np.asarray(ds, float) + np.array(cal["b_nm"])
    rng = np.random.default_rng(seed)
    out = []
    for zz in (z_nm + cal["z_offset_nm"] - delta_nm / 2, z_nm + cal["z_offset_nm"] + delta_nm / 2):
        M = zz * np.eye(2) + 0.5 * np.array([[a[0], a[1]], [a[1], -a[0]]])
        C = alpha ** 2 / 4 * M @ M.T / px ** 2 + sigma0_px ** 2 * np.eye(2)
        w, V = np.linalg.eigh(C)
        ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
        b = anisotropic_blur(img, np.sqrt(w[1]), np.sqrt(w[0]), ang)
        if noise:
            b = b + rng.normal(0, noise, b.shape)
        out.append(b)
    return out[0], out[1]
