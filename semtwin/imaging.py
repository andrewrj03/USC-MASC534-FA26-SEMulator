"""Physics-based synthetic SE and BSE image formation.

Image model (per pixel p, phase k(p), local surface tilt theta(p)):

  BSE:  I_BSE(p) = eta_k(E0, theta)                         (Arnal tilt law, Eq. 4)
        blurred by G(sigma_probe) * G(sigma_BSE)            (sigma_BSE from MC BSE exit radius)
  SE:   I_SE(p)  = delta1_k exp[(t/lambda)(1-cos theta)] [1 + f_ETD(n)]   (SE1, probe-limited; Lec 15)
                   + beta delta1_k <eta>_BSE-blurred                        (SE2, BSE-limited)
        f_ETD = a (n . d_det) models the Everhart-Thornley "lighting" from the side;
        the in-lens detector has a = 0 (no directional shadowing).
  Noise: detected counts N(p) ~ Poisson( I_p tau / e * signal(p) * collection_eff * DQE ) / DQE
         + Gaussian electronic floor; then the detector's scan-direction filter (single pole, tau along x).

Additions calibrated on real Helios G4 PFIB images (validation/real_image_comparison.py):
  * particle_phantom: faceted particles with log-normal sizes on a substrate (powders, agglomerates);
  * SE edge effect: where the surface drops by more than the electron range within that range, SEs escape through
    the side wall too (Goldstein et al. 2018, ch. 4: edges and particles smaller than the range look bright);
  * ETD shadowing: SEs emitted into terrain that hides the detector are partly lost;
  * charging streaks on insulating particles (dark trails along the fast scan, seen even after carbon coating);
  * display_image: the microscope's contrast/brightness stretch.

sigma (Gaussian) is obtained from a radius containing 50% of the signal: r50 = 1.1774 sigma.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.ndimage import gaussian_filter

from .detection import E_CHARGE
from .analytical import se_tilt_factor

R50_TO_SIGMA = 1.0 / np.sqrt(2 * np.log(2))   # r50 of a 2-D Gaussian = sigma * sqrt(2 ln 2)


@dataclass
class Phantom:
    phase: np.ndarray        # int phase index per pixel
    height_nm: np.ndarray    # surface height map
    fov_nm: float
    phase_names: list
    description: str = ""

    @property
    def pixel_nm(self):
        return self.fov_nm / self.phase.shape[0]


def default_phantom(feature_nm: float, phase_names, npix=256, seed=0) -> Phantom:
    """Matrix (phase 0) with inclusions of the other phases at 0.5x, 1x, 2x and 4x the stated
    feature size, plus purely topographic features (a hemispherical bump and a scratch)
    made of the matrix phase, so composition and topography contrast can be compared."""
    rng = np.random.default_rng(seed)
    fov = 14.0 * feature_nm
    px = fov / npix
    yy, xx = (np.mgrid[0:npix, 0:npix] + 0.5) * px
    phase = np.zeros((npix, npix), int)
    h = np.zeros((npix, npix))
    nph = len(phase_names)
    # compositional inclusions on the left/top part
    sizes = [0.5, 1, 2, 4]
    centers = [(0.12, 0.12), (0.30, 0.14), (0.60, 0.18), (0.24, 0.50)]   # largest kept clear of the scratch
    distinct = len(set(phase_names)) > 1
    for i, (s, (cx, cy)) in enumerate(zip(sizes, centers)):
        if not distinct:               # one material only: no compositional inclusions to draw
            break
        k = 1 + (i % max(nph - 1, 1))
        r = 0.5 * s * feature_nm
        m = (xx - cx * fov) ** 2 + (yy - cy * fov) ** 2 < r ** 2
        phase[m] = k
    # topographic bump (matrix material) and a V-shaped scratch
    cx, cy, r = 0.75 * fov, 0.70 * fov, 1.5 * feature_nm
    rr2 = (xx - cx) ** 2 + (yy - cy) ** 2
    h += np.where(rr2 < r ** 2, np.sqrt(np.maximum(r ** 2 - rr2, 0)), 0)
    sx = 0.55 * fov
    w = 0.6 * feature_nm
    h -= np.clip(w - np.abs(xx - sx - 0.25 * (yy - 0.5 * fov)), 0, None) * 0.8 * (yy > 0.45 * fov)
    return Phantom(phase, h, fov, list(phase_names),
                   "Inclusions of 0.5x/1x/2x/4x feature size; bump + scratch = topography only")


def particle_phantom(fov_nm, npix, particle_phases, substrate, d_median_nm, sigma_ln=0.8, coverage=0.25,
                     seed=0, texture=0.08, agglomerate=0.3, brightness_sigma=0.0, substrate_texture=0.05,
                     substrate_texture_nm=None, substrate_texture_dark=False) -> Phantom:
    """Particles on a substrate (phase 0 = substrate; phases 1.. = particle materials).

    Sizes: log-normal (median d_median_nm, width sigma_ln); particles are placed until the projected coverage is
    reached. Shape: blocky irregular polygon (7-12 vertices, radius jitter 25 %, elongation up to 1.4:1, as in the
    LaPO4/GdPO4 powders imaged on the USC Helios). Height: the minimum of 3-6 random planes (5-30 deg) through a peak
    of height ~0.3-0.6 d, clipped by 60 deg side walls -> faceted grains whose facets differ in SE brightness. `agglomerate` = fraction of particles drawn as clusters
    of small grains; `texture` = relative amplitude of internal mottling (porosity / grain boundaries);
    `brightness_sigma` = log-normal spread of the brightness of individual grains (packing density / porosity of
    agglomerates, local composition); `substrate_texture` = relative large-scale mottling of the substrate. All three
    are applied to eta and delta through Phantom.texture (values calibrated on real images: IMAGE_CALIBRATION)."""
    from matplotlib.path import Path
    from scipy.ndimage import distance_transform_edt
    rng = np.random.default_rng(seed)
    px = fov_nm / npix
    phase = np.zeros((npix, npix), int)
    h = np.zeros((npix, npix))
    yy, xx = (np.mgrid[0:npix, 0:npix] + 0.5) * px
    names = [substrate] + list(particle_phases)
    bright = np.ones((npix, npix))
    covered, tries = 0.0, 0
    while covered < coverage and tries < 20000:
        tries += 1
        d = float(np.clip(d_median_nm * np.exp(sigma_ln * rng.standard_normal()), 1.5 * px, 0.3 * fov_nm))
        cx, cy = rng.uniform(0, fov_nm, 2)
        cluster = rng.random() < agglomerate and d > 6 * px
        grains = [(cx, cy, d)] if not cluster else [
            (cx + rng.normal(0, d / 3), cy + rng.normal(0, d / 3), d * rng.uniform(0.2, 0.45))
            for _ in range(int(rng.integers(6, 14)))]
        k = 1 + int(rng.integers(0, len(particle_phases)))
        for gx, gy, gd in grains:
            r = gd / 2
            nv = int(rng.integers(7, 13))
            ang = np.sort(rng.uniform(0, 2 * np.pi, nv))
            rad = r * rng.uniform(0.75, 1.0, nv)
            el, rot = rng.uniform(1.0, 1.4), rng.uniform(0, np.pi)
            vx = rad * np.cos(ang) * el
            vy = rad * np.sin(ang) / el
            verts = np.c_[gx + vx * np.cos(rot) - vy * np.sin(rot), gy + vx * np.sin(rot) + vy * np.cos(rot)]
            x0, x1 = max(int(verts[:, 0].min() / px) - 1, 0), min(int(verts[:, 0].max() / px) + 2, npix)
            y0, y1 = max(int(verts[:, 1].min() / px) - 1, 0), min(int(verts[:, 1].max() / px) + 2, npix)
            if x1 <= x0 or y1 <= y0:
                continue
            sx, sy = xx[y0:y1, x0:x1], yy[y0:y1, x0:x1]
            m = Path(verts).contains_points(np.c_[sx.ravel(), sy.ravel()]).reshape(sx.shape)
            if not m.any():
                continue
            # faceted top: minimum of random planes through a peak
            H = gd * rng.uniform(0.3, 0.6)
            px0, py0 = gx + rng.normal(0, r / 4), gy + rng.normal(0, r / 4)
            top = np.full(sx.shape, H)
            for _ in range(int(rng.integers(3, 7))):
                phi = rng.uniform(0, 2 * np.pi)
                slope = np.tan(np.radians(rng.uniform(5, 30)))
                top = np.minimum(top, H - slope * ((sx - px0) * np.cos(phi) + (sy - py0) * np.sin(phi)))
            dist = distance_transform_edt(m) * px
            hz = np.clip(np.minimum(top, dist * np.tan(np.radians(60))), 0.2 * H, None) * m
            reg_h = h[y0:y1, x0:x1]
            upd = hz > reg_h
            reg_h[upd] = hz[upd]
            phase[y0:y1, x0:x1][upd] = k
            bright[y0:y1, x0:x1][upd] = np.exp(brightness_sigma * rng.standard_normal() - 0.5 * brightness_sigma ** 2)
        covered = float((phase > 0).mean())
    # substrate: faint long-wavelength texture (e.g. carbon tape)
    h += gaussian_filter(rng.standard_normal((npix, npix)), 6) * 0.02 * d_median_nm * (phase == 0)
    tex = 1.0 + texture * gaussian_filter(rng.standard_normal((npix, npix)), 1.0) / 0.28
    # texture length in pixels, capped at a quarter of the field: a correlation length longer than the field would
    # leave an almost flat field whose normalisation below blows up
    L_px = max(npix / 25, 2.0) if substrate_texture_nm is None else substrate_texture_nm / (fov_nm / npix)
    blotch = gaussian_filter(rng.standard_normal((npix, npix)), float(np.clip(L_px, 0.7, npix / 4)))
    blotch = (blotch - blotch.mean()) / max(blotch.std(), 1e-9)   # zero mean: texture must not shift the level
    if L_px > npix / 4:
        # field much smaller than the mottling length (high magnification): only a gentle ramp of the full
        # mottling is seen inside the field, its amplitude falling as field / length
        substrate_texture = substrate_texture * (npix / 4) / L_px
    if substrate_texture_dark:      # one-sided: the flat tape surface is the brightest; pores/crevices only darken
        tex_sub = 1.0 - substrate_texture * np.abs(blotch)
    else:
        tex_sub = 1.0 + substrate_texture * blotch                   # carbon-tape mottling
    ph = Phantom(phase, h, fov_nm, names,
                 f"{len(particle_phases)} particle phase(s) on {substrate}: median {d_median_nm / 1e3:.2g} um, "
                 f"sigma_ln {sigma_ln:.2f}, coverage {coverage:.0%}")
    ph.texture = np.where(phase > 0, np.clip(tex, 0.2, None) * bright, np.clip(tex_sub, 0.2, None))
    return ph


# Image-formation settings calibrated on five Thermo Fisher Helios G4 PFIB images (USC CNI; LaPO4 and GdPO4 powders on
# carbon, carbon coated; validation/real_image_comparison.py). Detector-chain values (scan filter, DQE, noise floor,
# residual blur) are attributes of the detectors in detection.py.
IMAGE_CALIBRATION = {
    "SE": dict(etd_directionality=0.2, edge_gain=0.5, shadow_strength=0.3, charging=0.2, charging_length_px=60,
               insulator_se_boost=1.6,      # particle/substrate signal ratio 2.82 (real) vs 2.8 (simulated)
               collection_shading=0.15),    # tile-to-tile substrate spread +-12 grey levels at 80 (ETD image)
    "BSE": dict(bse_tilt_weight=0.2, edge_gain=0.0,   # annular CBS in A+B+C+D mode: little topographic contrast
                bse_shadow=0.6,                        # dark halos: neighbours hide part of the ring (histogram fit)
                collection_shading=0.05,               # tile-to-tile substrate spread +-2.5 grey levels at 51 (CBS)
                flare=0.065),                          # uniform re-scattered glow: background +1.3 grey levels when
                                                       # coverage rises 0.25 -> 0.38 at fixed contrast/brightness
}
# Appearance of particle samples (particle_phantom), fitted so that the grey-level distributions of simulated images
# match the real Helios images after the histogram pipeline of Rahul V. M. et al. (2023)
# (validation/histogram_realism.py).
# Grid fits minimising the Jensen-Shannon distance of the mean tile histograms (CBS: GdPO4 image, 193 nm px;
# ETD: LaPO4 image, 562 nm px) and then the real-vs-simulated CNN discriminator. See README Sec. III G.
PHANTOM_CALIBRATION = {
    "BSE": dict(texture=0.20, brightness_sigma=0.15, substrate_texture=0.35, substrate_texture_nm=580.0,
                substrate_texture_dark=True),      # real carbon background: sharp bright edge, long dark tail
    "SE": dict(texture=0.20, brightness_sigma=0.05, substrate_texture=0.15, substrate_texture_nm=4500.0),
}
INSULATING = {"LaPO4", "GdPO4", "SiO2 (amorphous)", "SiO2 (quartz)", "Al2O3", "ZrO2", "MgO", "PMMA", "Polystyrene"}

# Operator contrast/brightness, as saved in the files (8-bit scale, after the median + mode filtering of Rahul V. M.
# et al. 2023): MEDIAN grey of substrate and of particles in the USC Helios images (CBS: 4 images, +-2 grey levels).
DISPLAY_LEVELS_BY_SIGNAL = {"BSE": (51 / 255, 179 / 255), "SE": (82 / 255, 215 / 255)}
DISPLAY_LEVELS = DISPLAY_LEVELS_BY_SIGNAL["BSE"]


def display_map(counts, phantom, levels=DISPLAY_LEVELS):
    """(offset, gain) of the operator's linear contrast/brightness map: substrate median -> levels[0], particle
    median -> levels[1]. Images taken with the same detector settings share one map (re-use it with
    apply_display_map) so that physical differences between them stay visible."""
    sb, sp = np.median(counts[phantom.phase == 0]), np.median(counts[phantom.phase > 0])
    gain = (levels[1] - levels[0]) / max(sp - sb, 1e-12)
    return levels[0] - gain * sb, gain


def apply_display_map(counts, dmap):
    return np.clip(dmap[0] + dmap[1] * counts, 0, 1)


def display_image(counts, phantom=None, levels=DISPLAY_LEVELS, lo_pct=0.5, hi_pct=99.5, mask=None, margin=0.08):
    """The microscope's contrast/brightness setting. With a phantom: an operator-style linear map that puts the
    substrate (phase 0) at levels[0] and the particles at levels[1] (measured on real images). Without one: a
    percentile stretch (as the auto contrast/brightness button does)."""
    if phantom is not None and (phantom.phase > 0).any() and (phantom.phase == 0).any():
        sb, sp = np.median(counts[phantom.phase == 0]), np.median(counts[phantom.phase > 0])
        # the operator map was measured on images whose features are brighter than the substrate; when they are
        # darker (or nearly equal) it would invert the image or blow the noise up, so use auto contrast instead
        if sp - sb > 1e-12 and sp - sb > 0.5 * float(np.std(counts[phantom.phase == 0])):
            return np.clip(levels[0] + (counts - sb) * (levels[1] - levels[0]) / (sp - sb), 0, 1)
    # auto contrast/brightness. `mask`: the pixels the operator sets it on (the sample, not a bright debris rim);
    # `margin` keeps the darkest/brightest phases off pure black/white, as on a well-adjusted microscope
    vals = counts[mask] if mask is not None and np.any(mask) else counts
    lo, hi = np.percentile(vals, [lo_pct, hi_pct])
    span = max(hi - lo, 1e-12)
    lo, hi = lo - margin * span, hi + margin * span
    x = (counts - lo) / max(hi - lo, 1e-12)
    return _soft_clip(x) if mask is not None else np.clip(x, 0, 1)


def _soft_clip(x, knee=0.15):
    """Tone curve with adaptive soft shoulders: linear between knee and 1 - knee; outside, an exponential roll-off
    scaled so that the brightest (darkest) 0.1 % of pixels just reach white (black). Features far brighter than the
    sample keep their internal detail instead of clipping to flat white."""
    y = np.array(x, float)
    top, bot = float(np.percentile(y, 99.9)), float(np.percentile(y, 0.1))
    a, b = 1 - knee, knee
    if top > 1:
        sc = max((top - a) / 3.0, 1e-9)
        m = y > a
        y[m] = a + knee * (1 - np.exp(-(y[m] - a) / sc))
    if bot < 0:
        sc = max((b - bot) / 3.0, 1e-9)
        m = y < b
        y[m] = b - knee * (1 - np.exp(-(b - y[m]) / sc))
    return np.clip(y, 0, 1)


def _edge_factor(h_nm, px_nm, range_nm):
    """Fraction of the SE/BSE escape volume (radius ~ range) that lies next to a free side wall: the drop in height
    within one range, divided by the range, capped to [0, 1]."""
    from scipy.ndimage import minimum_filter
    rpx = max(int(np.ceil(range_nm / px_nm)), 1)
    if rpx > 25:        # range >> pixel (tiny particles, high kV): separable square window, same result to ~20 %
        rpx = min(rpx, max(h_nm.shape))
        drop = h_nm - minimum_filter(h_nm, size=2 * rpx + 1, mode="nearest")
        drop = gaussian_filter(drop, rpx / 2.5)          # round off the square window (no box-shaped halos)
    else:
        yy, xx = np.mgrid[-rpx:rpx + 1, -rpx:rpx + 1]
        disk = xx ** 2 + yy ** 2 <= rpx ** 2
        drop = h_nm - minimum_filter(h_nm, footprint=disk, mode="nearest")
    return np.clip(drop / max(range_nm, 1e-9), 0, 1)


def _shadow(h_nm, px_nm, direction=+1, elevation_deg=30.0, max_px=40):
    """1 where the detector (towards +x for direction=+1, low elevation) is hidden by higher terrain."""
    sh = np.zeros_like(h_nm, bool)
    t = np.tan(np.radians(elevation_deg)) * px_nm
    for k in range(1, max_px + 1):
        nb = np.roll(h_nm, -direction * k, axis=1)
        if direction > 0:
            nb[:, -k:] = -np.inf
        else:
            nb[:, :k] = -np.inf
        sh |= nb > h_nm + k * t
    return sh


def _scan_filter(img, tau_dwell):
    """Single-pole low-pass along the fast-scan (x) direction, time constant tau (in dwell units)."""
    if tau_dwell <= 0.02:
        return img
    from scipy.signal import lfilter
    a = np.exp(-1.0 / tau_dwell)
    # start each line in steady state at its first pixel (the amplifier has settled during the flyback), so the
    # left edge of the image is not dark
    zi = (a * np.asarray(img, float)[:, :1])
    return lfilter([1 - a], [1, -a], img, axis=1, zi=zi)[0]


def surface_tilt_deg(h_nm, pixel_nm, specimen_tilt_deg=0.0):
    gy, gx = np.gradient(h_nm, pixel_nm)
    # specimen tilt about the y axis adds a uniform x-slope
    gx = gx + np.tan(np.radians(specimen_tilt_deg))
    cos_t = 1.0 / np.sqrt(1 + gx ** 2 + gy ** 2)
    nx, ny = -gx * cos_t, -gy * cos_t
    return np.degrees(np.arccos(cos_t)), nx, ny


def render(phantom: Phantom, eta_by_phase, Z_by_phase, delta1_by_phase, *, E0_keV, Ip_A, dwell_s,
           detector_signal, collection_eff, probe_nm, bse_r50_nm, bse_contrast_r50_nm=None, specimen_tilt_deg=0.0,
           se_beta=2.0, etd_directionality=0.0, seed=0, noise=True, se_t_over_lambda=1.0,
           range_nm=None, edge_gain=0.0, shadow_strength=0.0, charging=0.0, charging_length_px=30,
           insulating_phases=(), dqe=1.0, noise_floor_frac=0.0, scan_tau_dwell=0.0, frames=1,
           thickness_response=None, acquisition_blur_px=0.0, bse_tilt_weight=1.0, insulator_se_boost=1.0,
           bse_shadow=0.0, bse_detector_elevation_deg=55.0, collection_shading=0.0, flare=0.0):
    """Return dict with 'signal' (noise-free expected yield map), 'counts' (noisy image), 'expected',
    'mean_counts_by_phase'. Defaults reproduce the basic model; the optional terms (edge effect, ETD shadowing,
    charging streaks, detector DQE / noise floor / scan filter, frame integration) are described in the module
    docstring. `frames` multiplies the dose (drift-corrected frame integration)."""
    rng = np.random.default_rng(seed)
    px = phantom.pixel_nm
    theta, nx, ny = surface_tilt_deg(phantom.height_nm, px, specimen_tilt_deg)
    eta = np.zeros_like(theta)
    d1 = np.zeros_like(theta)
    d1_flat = np.zeros_like(theta)
    for k in range(len(phantom.phase_names)):
        m = phantom.phase == k
        p = 9.0 / np.sqrt(Z_by_phase[k])
        ratio = (1.0 / (1.0 + np.cos(np.radians(theta[m]))) ** p) / (0.5 ** p)
        # an annular BSE detector above the sample in sum mode (A+B+C+D) loses the BSEs that tilted faces send
        # sideways, which largely cancels the tilt increase of eta (bse_tilt_weight < 1)
        if detector_signal == "BSE":
            ratio = 1.0 + bse_tilt_weight * (ratio - 1.0)
        eta[m] = np.clip(eta_by_phase[k] * ratio, 0, 0.95)
        d1_flat[m] = delta1_by_phase[k]
        d1[m] = delta1_by_phase[k] * se_tilt_factor(theta[m], se_t_over_lambda)
    if thickness_response:                   # thin particles / thin edges are partly transparent (Lec 17)
        sub = phantom.phase == 0
        for k, (ts, fs) in thickness_response.items():
            m = phantom.phase == k
            f = np.interp(np.maximum(phantom.height_nm[m], 0), ts, fs)
            eta[m] = eta_by_phase[0] + f * (eta[m] - eta_by_phase[0])
    if insulator_se_boost != 1.0 and insulating_phases:
        # insulators emit more SEs than the semi-empirical model gives (longer escape depth, negative charging;
        # Lec 14): calibrated factor (LaPO4 on the USC Helios ETD image)
        for n in insulating_phases:
            if n in phantom.phase_names:
                m = phantom.phase == phantom.phase_names.index(n)
                d1[m] *= insulator_se_boost
                d1_flat[m] *= insulator_se_boost
    tex = getattr(phantom, "texture", None)
    if tex is not None:                      # internal mottling of particles (porosity, grain boundaries)
        eta = eta * tex
        d1 = d1 * tex
        d1_flat = d1_flat * tex
    if edge_gain > 0 and range_nm:           # SE / BSE escape through side walls near edges and small particles
        ef = _edge_factor(phantom.height_nm, px, range_nm)
        d1 = d1 * (1 + edge_gain * ef)
        eta = np.clip(eta * (1 + 0.3 * edge_gain * ef), 0, 0.95)
    sp = max(probe_nm * R50_TO_SIGMA / px, 1e-3)              # probe as Gaussian (d50 ~ FWHM)
    sb = max(bse_r50_nm * R50_TO_SIGMA / px, 1e-3)
    # BSE material contrast: blur whose width reproduces the planner's Monte Carlo feature retention g
    # (bse_contrast_r50_nm); the SE2 halo keeps the full BSE exit spread (bse_r50_nm)
    sbc = sb if bse_contrast_r50_nm is None else max(bse_contrast_r50_nm * R50_TO_SIGMA / px, 1e-3)
    eta_blur = gaussian_filter(gaussian_filter(eta, sbc), sp)
    if detector_signal == "BSE":
        signal = eta_blur
    else:
        lighting = 1 + etd_directionality * nx                  # detector placed at +x
        if shadow_strength > 0:
            lighting = lighting * (1 - shadow_strength * gaussian_filter(_shadow(phantom.height_nm, px).astype(float), 1.0))
        se1 = gaussian_filter(d1 * lighting, sp)
        se2 = se_beta * gaussian_filter(gaussian_filter(d1_flat * eta, sb), sp)
        signal = se1 + se2
    if bse_shadow > 0 and detector_signal == "BSE":
        # annular BSE detector above the sample: tall neighbouring particles hide part of the ring from the
        # substrate next to them (dark halos around particles in CBS images)
        hgt = phantom.height_nm
        frac = np.mean([_shadow(hgt, px, +1, bse_detector_elevation_deg), _shadow(hgt, px, -1, bse_detector_elevation_deg),
                        _shadow(hgt.T, px, +1, bse_detector_elevation_deg).T,
                        _shadow(hgt.T, px, -1, bse_detector_elevation_deg).T], axis=0)
        signal = signal * (1 - bse_shadow * gaussian_filter(frac, 1.0))
    if flare > 0:
        # signal electrons that re-scatter from the pole piece / chamber reach the detector as a uniform glow
        # proportional to the mean signal over the scanned field (SE3/BSE background; Reimer 1998, ch. 4)
        signal = signal + flare * signal.mean()
    if collection_shading > 0:
        # detector collection efficiency varies smoothly over a large field (ETD field geometry, BSE ring angle):
        # measured as the tile-to-tile spread of the substrate grey level in the real images
        field = gaussian_filter(np.random.default_rng(seed + 101).standard_normal(signal.shape), signal.shape[0] / 4)
        signal = signal * (1 + collection_shading * field / max(field.std(), 1e-12))
    if charging > 0 and insulating_phases:   # dark trails after insulating particles along the fast scan (+x)
        ins = np.isin(phantom.phase, [phantom.phase_names.index(n) for n in insulating_phases
                                       if n in phantom.phase_names]).astype(float)
        trail = gaussian_filter(_scan_filter(ins, charging_length_px), (3.0, 0.0))   # bands spread over a few lines
        signal = signal * (1 - charging * np.clip(trail * 2, 0, 1) * (1 - ins))
    if acquisition_blur_px > 0:          # residual signal blur measured on real images (applied before the noise)
        signal = gaussian_filter(signal, acquisition_blur_px)
    lam = Ip_A * dwell_s * frames / E_CHARGE * signal * collection_eff
    if noise:
        counts = rng.poisson(lam * dqe).astype(float) / max(dqe, 1e-9)
        if noise_floor_frac > 0:
            ref = max(np.percentile(lam, 99), 1e-9)
            counts = counts + rng.normal(0, noise_floor_frac * ref, lam.shape)
        counts = _scan_filter(counts, scan_tau_dwell)
    else:
        counts = lam
    mean_by_phase = [float(lam[phantom.phase == k].mean()) if (phantom.phase == k).any() else np.nan
                     for k in range(len(phantom.phase_names))]
    # the noise-free image as the detector chain delivers it (scan filter applied): the reference for noise
    expected_filtered = _scan_filter(lam, scan_tau_dwell) if noise else lam
    return dict(signal=signal, expected=lam, expected_filtered=expected_filtered, counts=counts,
                mean_counts_by_phase=mean_by_phase,
                theta=theta)


def feature_visibility(phantom: Phantom, image, k_rose=5.0):
    """Measure, on a simulated (noisy) image, whether each compositional inclusion is visible.

    For an object of A pixels the Rose criterion is applied to its mean signal (Lec 18):
        SNR_obj = |<S>_in - <S>_ring| / (sigma_bg / sqrt(A)) >= 5,
    with <S>_ring the mean of a matrix ring around the object and sigma_bg the pixel noise of flat,
    feature-free matrix. Returns a list (largest first) of dicts: diameter_nm, snr, visible."""
    from scipy.ndimage import label, binary_dilation, binary_erosion
    img = np.asarray(image, float)
    feat = phantom.phase != 0
    lab, n = label(feat)
    flat = (phantom.phase == 0) & (np.abs(np.gradient(phantom.height_nm)[0]) < 1e-9) & \
        ~binary_dilation(feat, iterations=8) & (phantom.height_nm == 0)
    sigma = float(np.std(img[flat])) if flat.sum() > 50 else float(np.std(img))
    out = []
    for i in range(1, n + 1):
        m = lab == i
        inner = binary_erosion(m, iterations=1) if m.sum() > 20 else m
        A = int(inner.sum())
        if A == 0:
            continue
        ring = binary_dilation(m, iterations=max(3, int(np.sqrt(m.sum()) / 3))) & ~binary_dilation(m, iterations=2) \
            & (phantom.phase == 0)
        if ring.sum() == 0:
            continue
        d = float(img[inner].mean() - img[ring].mean())
        snr = abs(d) / (sigma / np.sqrt(A)) if sigma > 0 else np.inf
        dia = 2 * np.sqrt(m.sum() / np.pi) * phantom.pixel_nm
        out.append(dict(diameter_nm=dia, snr=float(snr), visible=bool(snr >= k_rose)))
    return sorted(out, key=lambda r: -r["diameter_nm"])



def feature_detectability(phantom: Phantom, expected_fn, goal="composition", k=5.0):
    """Ideal-observer detectability of each test feature (generalised Rose criterion, Lec 18).

    For a feature F, render the noise-free expected image with and without it (inclusion -> matrix,
    or topography flattened) and sum the signal difference against Poisson noise:
        d' = sqrt( sum_p (S_with - S_without)^2 / S_with )        detected if d' >= k (= 5)
    Unaffected by other features nearby, and zero when the 'feature' has no contrast (e.g. same material).
    expected_fn(phantom) -> expected counts image (noise-free)."""
    from scipy.ndimage import label
    base = expected_fn(phantom)
    var = np.maximum(base, 1.0)
    out = []
    feats = getattr(phantom, "features", None)
    if feats:
        for nm, m, kind in feats:
            if kind != goal or not m.any():
                continue
            if kind == "composition":
                ph2 = Phantom(np.where(m, 0, phantom.phase), phantom.height_nm, phantom.fov_nm, phantom.phase_names)
            else:
                flat = gaussian_filter(np.where(m, np.nan_to_num(np.median(phantom.height_nm)), phantom.height_nm), 0)
                ph2 = Phantom(phantom.phase, np.where(m, flat, phantom.height_nm), phantom.fov_nm, phantom.phase_names)
            ph2.texture = getattr(phantom, "texture", None)
            d = base - expected_fn(ph2)
            size = 2 * np.sqrt(m.sum() / np.pi) * phantom.pixel_nm
            dp = float(np.sqrt(np.sum(d ** 2 / var)))
            out.append(dict(name=nm, size_nm=size, dprime=dp, detected=dp >= k))
        return sorted(out, key=lambda r: -r["size_nm"])
    return sorted(out, key=lambda r: -r["size_nm"])


def _blob(xx, yy, cx, cy, r0, rng, rough=0.12):
    """Irregular particle outline: radius modulated by low-order harmonics (m = 2..5)."""
    th = np.arctan2(yy - cy, xx - cx)
    rr = np.hypot(xx - cx, yy - cy)
    r = np.ones_like(th)
    for m in range(2, 6):
        r = r + rng.normal(0, rough / np.sqrt(m - 1)) * np.cos(m * th + rng.uniform(0, 2 * np.pi))
    return rr < r0 * np.clip(r, 0.6, 1.4)


# Single-material polycrystals (bulk or cross-section): orientation (channelling) contrast between grains is what an
# in-lens/BSE image shows (e.g. the CNI Helios TLD image of a NiCr cross-section, 3 kV: columnar grains ~20-60 nm with
# roughly +-5 % grain-to-grain contrast). Grain width never below SINGLE_GRAIN_MIN_NM, so a 1 nm "smallest feature"
# does not shrink the grains to sub-pixel noise.
SINGLE_GRAIN_MIN_NM = 30.0
SINGLE_ORIENT_CONTRAST = 0.05


def microstructure_phantom(feature_nm: float, phase_names, npix=256, seed=0, fov_nm=None,
                           single_style="nodular") -> Phantom:
    """A polished multiphase sample that looks like a real micrograph and still carries the graded test features.

    * matrix (phase 0): grains (Voronoi, ~4 features across) with +-2.5 % orientation (channelling) contrast and faint
      grain-boundary grooves; fine polishing scratches and nm-scale roughness;
    * test inclusions of the other phase(s) at 0.5x, 1x, 2x and 4x the feature size, irregular outlines, standing
      slightly proud (relief polishing of a harder phase), plus extra precipitates, many on grain boundaries;
    * test topography: a debris particle ('bump') and a deep polishing scratch ('scratch').
    With one material only (names repeated): single_style "nodular" (etched/deposited surface with debris and pits),
    "grains" (polished or FIB-cut polycrystal: grains with orientation contrast) or "columnar" (cross-section of a
    deposited film: columnar grains along the growth direction, plus faint FIB curtaining).
    `features` lists the graded test features (name, mask, kind) scored by feature_detectability."""
    from scipy.spatial import cKDTree
    rng = np.random.default_rng(seed)
    D = float(feature_nm)
    fov = 14.0 * D if fov_nm is None else float(fov_nm)
    area = (fov / (14.0 * D)) ** 2          # number of grains, precipitates, debris scale with the field area
    px = fov / npix
    yy, xx = (np.mgrid[0:npix, 0:npix] + 0.5) * px
    nph = len(phase_names)
    distinct = len(set(phase_names)) > 1
    phase = np.zeros((npix, npix), int)
    h = np.zeros((npix, npix))
    features = []

    # --- matrix grains
    poly = not distinct and single_style in ("grains", "columnar")
    grain = max(4.0 * D, SINGLE_GRAIN_MIN_NM) if poly else 4.0 * D
    stretch = 3.0 if single_style == "columnar" and poly else 1.0      # columnar grains: elongated along y (growth)
    ng = max(int((fov / grain) ** 2 * 1.3 / stretch), 6)
    seeds = rng.uniform(0, fov, (ng, 2))
    _, gid = cKDTree(seeds * [1.0, 1.0 / stretch]).query(np.c_[xx.ravel(), yy.ravel() / stretch])
    gid = gid.reshape(npix, npix)
    gb = (np.roll(gid, 1, 0) != gid) | (np.roll(gid, 1, 1) != gid)
    gb[0, :] = gb[:, 0] = False
    orient = 1.0 + (SINGLE_ORIENT_CONTRAST if poly else 0.012) * rng.standard_normal(ng)
    tex = orient[gid]
    gb_soft = gaussian_filter(gb.astype(float), 0.7)
    tex = tex * (1 - 0.03 * gb_soft / max(gb_soft.max(), 1e-9))

    # --- surface: polish (multiphase) or rough (single material)
    if poly:
        # polished / FIB-cut polycrystal: flat, grains in orientation contrast, faint boundaries
        h += gaussian_filter(rng.standard_normal((npix, npix)), 1.0) * 0.004 * px
        h -= gb_soft * 0.02 * px
        if single_style == "columnar":                       # FIB curtaining: faint vertical streaks
            cols = gaussian_filter(rng.standard_normal(npix), max(0.15 * grain / px, 2.0))
            h += (cols / max(cols.std(), 1e-9))[None, :] * 0.002 * grain * np.ones((npix, 1))
    elif distinct:
        h += gaussian_filter(rng.standard_normal((npix, npix)), 1.0) * 0.004 * px        # nm-scale roughness
        for _ in range(int(rng.integers(10, 18) * np.sqrt(area))):                  # fine polishing scratches
            ang = rng.normal(0.35, 0.25)
            off = rng.uniform(-0.6, 1.6) * fov
            dist = np.abs((xx - off) * np.sin(ang) - (yy) * np.cos(ang))
            h -= np.clip(1 - dist / (rng.uniform(0.6, 1.4) * px), 0, None) * rng.uniform(0.03, 0.1) * px
        h -= gb_soft * 0.05 * px                                                      # grain-boundary grooves
    else:
        # nodular single-material surface (etched / deposited / fractured: no grains in contrast): densely packed
        # domes ~0.3-0.6 feature sizes across, plus debris and pits. In SE the dome rims light up (tilt + edge effect)
        tex = np.ones((npix, npix))
        nod = 0.45 * D
        nn = max(int((fov / nod) ** 2 * 1.2), 20)
        cs = rng.uniform(0, fov, (nn, 2))
        dist, idx = cKDTree(cs).query(np.c_[xx.ravel(), yy.ravel()], k=2)
        d1n, d2n = dist[:, 0].reshape(npix, npix), dist[:, 1].reshape(npix, npix)
        rad = 0.5 * (d1n + d2n)                                   # local cell radius (distance to the boundary x2)
        h += np.sqrt(np.clip(rad ** 2 - d1n ** 2, 0, None)) * 0.45 * rng.uniform(0.7, 1.3, nn)[idx[:, 0].reshape(npix, npix)]
        h = gaussian_filter(h, 0.6)
        coarse = gaussian_filter(rng.standard_normal((npix, npix)), max(1.5 * D / px, 2.0))
        h += coarse / max(coarse.std(), 1e-9) * 0.15 * D
        for _ in range(int(rng.integers(8, 14) * area)):                            # debris and pits
            cx, cy = rng.uniform(0, fov, 2)
            r = D * rng.uniform(0.15, 0.5)
            m = _blob(xx, yy, cx, cy, r, rng, 0.2)
            dd = np.sqrt(np.clip(1 - ((xx - cx) ** 2 + (yy - cy) ** 2) / r ** 2, 0, None)) * r * 0.7
            h += np.where(m, dd, 0) * (1 if rng.random() < 0.6 else -0.6)

    # --- keep-out zone for the graded test features
    test_centres = [(0.12, 0.12), (0.30, 0.14), (0.60, 0.18), (0.24, 0.50)]
    sizes = [0.5, 1, 2, 4]
    bump_c, bump_r = (0.75 * fov, 0.70 * fov), 1.5 * D
    keep = np.zeros((npix, npix), bool)
    for s_, (cx, cy) in zip(sizes, test_centres):
        keep |= np.hypot(xx - cx * fov, yy - cy * fov) < 0.5 * s_ * D + 1.2 * D
    keep |= np.hypot(xx - bump_c[0], yy - bump_c[1]) < bump_r + 1.0 * D
    sx = 0.55 * fov
    scratch_d = np.abs(xx - sx - 0.25 * (yy - 0.5 * fov) - 0.04 * fov * np.sin(yy / fov * 3))
    keep |= (scratch_d < 0.6 * D + 1.0 * D) & (yy > 0.40 * fov)

    if distinct:
        # --- extra precipitates (half on grain boundaries), log-normal sizes around the feature size
        gb_pts = np.argwhere(gb & ~keep)
        for i in range(int(rng.integers(14, 24) * area)):
            if i % 2 == 0 and len(gb_pts):
                yi, xi = gb_pts[rng.integers(len(gb_pts))]
                cx, cy = (xi + 0.5) * px, (yi + 0.5) * px
            else:
                cx, cy = rng.uniform(0, fov, 2)
            r = 0.5 * D * float(np.clip(np.exp(rng.normal(-0.3, 0.45)), 0.25, 1.6))
            m = _blob(xx, yy, cx, cy, r, rng) & ~keep
            if m.any():
                phase[m] = 1 + (i % max(nph - 1, 1))
        # --- graded test inclusions
        for i, (s_, (cx, cy)) in enumerate(zip(sizes, test_centres)):
            k = 1 + (i % max(nph - 1, 1))
            m = _blob(xx, yy, cx * fov, cy * fov, 0.5 * s_ * D, rng, 0.08)
            phase[m] = k
            features.append((f"inclusion {s_ * D:.0f} nm", m, "composition"))
        # relief: harder second phase stands slightly proud, rounded edge
        rel = gaussian_filter((phase > 0).astype(float), max(0.04 * D / px, 0.7))
        h += rel * 0.015 * D

    # --- graded test topography: debris particle and deep scratch (matrix material)
    rng2 = np.random.default_rng(seed + 7)
    mb = _blob(xx, yy, bump_c[0], bump_c[1], bump_r, rng2, 0.1)
    rr2 = (xx - bump_c[0]) ** 2 + (yy - bump_c[1]) ** 2
    hb = np.sqrt(np.maximum(bump_r ** 2 - rr2, 0)) * 0.8
    hb = np.where(mb, np.maximum(hb, 0.15 * bump_r), 0)
    hb = gaussian_filter(hb, 0.8)
    h += hb
    phase[mb & (phase > 0)] = 0
    w = 0.6 * D
    ms = (scratch_d < w) & (yy > 0.45 * fov)
    h -= np.clip(w - scratch_d, 0, None) * 0.8 * (yy > 0.45 * fov)
    h += np.clip(1 - np.abs(scratch_d - 1.15 * w) / (0.25 * w), 0, None) * 0.06 * D * (yy > 0.45 * fov)  # burr
    features.append(("bump", hb > 0.01 * D, "topography"))
    features.append(("scratch", ms, "topography"))

    ph = Phantom(phase, h, fov, list(phase_names),
                 ("Polished microstructure: grains, precipitates and graded test inclusions of 0.5x/1x/2x/4x the "
                  "feature size; a debris particle and a deep scratch for topography") if distinct else
                 (f"{'Columnar' if single_style == 'columnar' else 'Equiaxed'} grains (~{grain:.0f} nm) of one material "
                  "in orientation (channelling) contrast; a debris particle and a deep scratch as test topography")
                 if poly else
                 "Rough single-material surface with debris and pits; a debris particle and a deep scratch as test "
                 "topography")
    ph.texture = tex
    ph.features = features
    ph.display_mask = ~(gaussian_filter(((hb > 0.01 * D) | ms).astype(float), 3.0) > 0.02)
    return ph


def measure_image_quality(out, phantom):
    """Per-pixel image statistics of a simulated image. Noise = counts - noise-free expected image, so smooth halos
    and blur are not counted as noise. pixel_snr = matrix mean / noise std; pixel_cnr = smallest |median_k -
    median_0| / noise std over the other phases (how clearly each phase stands out in single pixels)."""
    c = np.asarray(out["counts"], float)
    e = np.asarray(out.get("expected_filtered", out.get("expected", c)), float)
    sd = float(np.std((c - e)[phantom.phase == 0])) or 1e-12
    ref = float(np.median(e[phantom.phase == 0]))
    cnr = [abs(float(np.median(e[phantom.phase == k])) - ref) / sd
           for k in range(1, len(phantom.phase_names)) if (phantom.phase == k).any()]
    return dict(pixel_snr=ref / sd, pixel_cnr=min(cnr) if cnr else float("nan"))


def measure_edge_width(image, phantom, feature_mask=None):
    """20-80 % width (nm) of the edge of the largest composition test inclusion, measured on an image (use the
    noise-free expected image): pixels are binned by signed distance to the inclusion boundary, the profile is
    normalised between the far inside and far outside levels, and the 20 % and 80 % crossings are interpolated.
    Pixels near the topographic test features are excluded."""
    from scipy.ndimage import distance_transform_edt, binary_dilation
    feats = getattr(phantom, "features", None) or []
    incl = [m for n, m, k in feats if k == "composition"]
    m = feature_mask if feature_mask is not None else (max(incl, key=lambda a: a.sum()) if incl else None)
    if m is None or not m.any():
        return float("nan")
    px = phantom.pixel_nm
    d = np.where(m, distance_transform_edt(m), -distance_transform_edt(~m)) * px      # >0 inside
    rad = np.sqrt(m.sum() / np.pi) * px
    other = (phantom.phase != 0) & ~m                                                  # other inclusions
    topo = np.zeros_like(m)
    for n, mm, k in feats:
        if k == "topography":
            topo |= mm
    bad = binary_dilation(other | topo, iterations=4)
    ok = (np.abs(d) < 0.9 * rad) & ~bad
    img = np.asarray(image, float)
    edges = np.linspace(-0.9 * rad, 0.9 * rad, 61)
    idx = np.digitize(d[ok], edges)
    prof = np.array([np.median(img[ok][idx == i]) if np.any(idx == i) else np.nan for i in range(1, len(edges))])
    x = 0.5 * (edges[1:] + edges[:-1])
    good = np.isfinite(prof)
    x, prof = x[good], prof[good]
    if len(prof) < 10:
        return float("nan")
    lo, hi = np.median(prof[:5]), np.median(prof[-5:])
    if abs(hi - lo) < 1e-12:
        return float("nan")
    y = (prof - lo) / (hi - lo)
    y = np.maximum.accumulate(y) if y[-1] > y[0] else y
    order = np.argsort(y)
    return float(abs(np.interp(0.8, y[order], x[order]) - np.interp(0.2, y[order], x[order])))
