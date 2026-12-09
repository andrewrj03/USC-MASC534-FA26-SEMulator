"""SEM-Twin: interactive physics-based SEM digital twin.

Run:  streamlit run app/streamlit_app.py
"""
from __future__ import annotations

import os
import sys

import io
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import streamlit as st


def _install_safe_pyplot():
    """Show Matplotlib figures as PNG images.

    st.pyplot no longer accepts savefig options (dpi, bbox_inches) in recent Streamlit and warns on every call, so
    the figure is saved here and displayed with st.image. bbox_inches='tight' is kept, except when an artist far
    outside the axes (a label at a non-finite or huge coordinate) would make a figure of hundreds of megapixels
    (PIL DecompressionBombError): then the figure's own size is used and the figure is reported on stderr."""
    import io
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from theme import full_width

    def _png(f, dpi=150):
        bbox = "tight"
        if getattr(f, "_semtwin_fixed_layout", False):     # figure laid out to fill its canvas exactly
            buf = io.BytesIO()
            f.savefig(buf, format="png", dpi=dpi)
            buf.seek(0)
            return buf
        try:
            f.canvas.draw()
            bb = f.get_tightbbox(f.canvas.get_renderer())
            w, h = f.get_size_inches()
            if not (np.isfinite(bb.width) and np.isfinite(bb.height)) or bb.width > 3 * w or bb.height > 3 * h:
                bbox = None
                print(f"SEM-Twin: oversized figure {bb.width:.0f}x{bb.height:.0f} in, axes "
                      f"{[ax.get_title()[:50] for ax in f.axes]}", file=sys.stderr)
        except Exception:
            bbox = None
        buf = io.BytesIO()
        f.savefig(buf, format="png", dpi=dpi, bbox_inches=bbox)
        buf.seek(0)
        return buf

    def _make(image_fn):
        def pyplot(fig=None, clear_figure=None, **kw):
            f = fig if fig is not None else plt.gcf()
            buf = _png(f, kw.get("dpi", 150))
            if clear_figure or (clear_figure is None and fig is None):
                plt.close(f)
            return full_width(image_fn, buf)
        return pyplot

    try:
        from streamlit.delta_generator import DeltaGenerator
    except Exception:                                   # headless test stand-in
        return
    if getattr(DeltaGenerator.pyplot, "_semtwin_safe", False):
        return

    def dg_pyplot(self, fig=None, clear_figure=None, **kw):
        return _make(self.image)(fig, clear_figure, **kw)
    dg_pyplot._semtwin_safe = True
    DeltaGenerator.pyplot = dg_pyplot
    st.pyplot = _make(st.image)


_install_safe_pyplot()

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from semtwin.materials import get_material, material_names, nial
from semtwin.montecarlo import simulate, Layer, PhysicsModel
from semtwin.analytical import (kanaya_okayama_range_um, eta_compound, se_yield, eta_hunger_kuchler,
                                anderson_hasler_xray_range_um)
from semtwin.optics import SOURCES, optimal_probe
from semtwin.detection import (DETECTORS, E_CHARGE, IMAGING, bse_dqe, BSE_RESPONSE_PROFILES,
                               DEFAULT_BSE_PROFILE)
from semtwin.planner import (recommend, evaluate, _acceptable, topsis_scores, CNR_TARGET, CNR_MIN_OK, mc_summary, CANDIDATE_KV, eta_for, bse_contrast_r50_nm,
                             thickness_response)
from semtwin.literature import literature_for, bielicka2025, CITATION as LIT_CITATION
from semtwin.plan_images import plan_image
from semtwin.imaging import (default_phantom, render, feature_detectability, particle_phantom, display_image,
                             IMAGE_CALIBRATION, INSULATING, PHANTOM_CALIBRATION, DISPLAY_LEVELS_BY_SIGNAL)
from semtwin.histogram_cnn import preprocess as hist_preprocess, tiles as hist_tiles, histogram_feature, js_distance
from semtwin.real_images import read_fei_tiff, measure_image, simulate_like, guess_material, KEYS
from semtwin.analytical import kanaya_okayama_range_um
from semtwin import uncertainty, thinfilm

st.set_page_config(page_title="SEMulator | USC MASC 534", page_icon="🔬", layout="wide")
import theme  # noqa: E402
from theme import FW, full_width  # noqa: E402
theme.apply_matplotlib()
theme.inject_css(st)
theme.hero(st)
PAGE = theme.nav_buttons(st)
theme.scroll_to_top_if_requested(st)
from app_setup import restore_custom  # noqa: E402
restore_custom()

MATS = material_names()



# ----------------------------------------------------------------------------- helpers

# ----------------------------------------------------------------------------- tab 1
with st.container(key="page_0"):
    theme.section(st, 1, "Inside the SEM column", "Click a numbered part of the microscope to explore its physics.",
                  "column")
    from app_column import render as render_column
    render_column()
    theme.next_step(st, 1, "Next: describe your sample", "next_0")

# ----------------------------------------------------------------------------- tab 2
with st.container(key="page_1"):
    from app_setup import render as render_setup
    SETUP = render_setup()
    theme.next_step(st, 2, "Next: get my imaging plan", "next_1")

# ----------------------------------------------------------------------------- tab 3
with st.container(key="page_2"):
    theme.section(st, 3, "Imaging plan & simulated images",
                  "Recommended detector and beam conditions for your sample, compared with your own.", "image")
    phases = SETUP.imaged_materials()
    feature, goal, source = SETUP.feature_nm, SETUP.planner_goal, SETUP.source
    insulating, n_side, max_frame = SETUP.effectively_insulating, SETUP.n_side, SETUP.max_frame_s
    st.info(f"Using the setup from tab ②: **{SETUP.sample_name}** · {', '.join(phases)} · smallest feature "
            f"{feature:g} nm · goal: {SETUP.goal} · {source}"
            + (f" · coated with {SETUP.coating_nm:g} nm {SETUP.coating}" if SETUP.coating != "None" else "")
            + (" · charging expected" if insulating else "") + ". Edit it in tab ②.")
    if SETUP.assumed_phases():
        st.caption(f"{SETUP.phases[0]} is a multi-element alloy, so phase contrast comes from its second phases. The "
                   f"plan assumes the typical ones: {', '.join(SETUP.assumed_phases())}. If yours differ, add them as "
                   "materials in tab ②.")
    min_slope = st.session_state.get("min_slope", 20) if goal == "topography" else 20

    dets = SETUP.imaging_detectors or [IMAGING[0]]
    if SETUP.magnetic == "Ferromagnetic":
        imm = [d for d in dets if DETECTORS[d].immersion]
        if imm and len(dets) > len(imm):
            dets = [d for d in dets if d not in imm]
            st.caption("Ferromagnetic sample: immersion-mode in-lens detectors (" + ", ".join(d.split(" (")[0] for d in imm)
                       + ") are excluded – unless your SEM has an electrostatic (non-magnetic) final lens.")
    cands = CANDIDATE_KV
    if SETUP.goal == "Thin-film / buried-layer thickness":
        st.caption("For quantitative film thickness/composition, measure BSE at several beam energies plus EDS "
                   "k-ratios and fit them with a thin-film model (e.g. `semtwin.thinfilm`).")

    # ------------------------------------------------------------- EDS plan (composition = elements)
    if SETUP.goal == "Elemental analysis (EDS)":
        st.markdown("### EDS plan")
        if not SETUP.eds_detector:
            st.warning("No EDS detector selected in tab ②. Add an SDD to plan elemental analysis.")
        else:
            from semtwin.eds_plan import plan_eds, PROCESS_TIMES_S
            o1, o2 = st.columns(2)
            _mode = o1.radio("Beam energy", ["Overvoltage ≥ 2 on K lines", "Low voltage, 5 kV (L/M lines)"],
                             key="eds_mode", help="Low voltage: transition and heavy elements are measured on their L or "
                             "M lines, with yields measured on pure standards (NIST 5 kV archive, 3 SDDs). The X-ray "
                             "range shrinks 5–10×, so much smaller features can be analysed; the price is weaker lines "
                             "(Ti L, Ag–Te L) and overlaps with C, N, O K.")
            _proc = o2.selectbox("Pulse processor", list(PROCESS_TIMES_S), index=1, key="eds_proc",
                                 help="Process time τ sets the dead time: measured 0.5 µs (fast) to ~6 µs (high "
                                      "resolution) on the NIST archive's SDDs. Shorter τ: more counts per second, "
                                      "broader peaks.")
            _si = st.expander("Optional: calibrate absolute X-ray rates on your detector").number_input("Calibrate: Si K on pure Si at 5 kV (cps/nA, 0 = use geometry)", 0.0, 1e5, 0.0, 100.0,
                                  key="eds_si_cal", help="Absolute rates differ ~4× between instruments (NIST archive: "
                                  "1,560 cps/nA on a JEOL + Bruker QUAD, ~5,500 on two TESCAN SDDs). One measurement on a "
                                  "pure Si standard fixes the effective solid angle.")
            with st.spinner("Simulating X-ray generation…"):
                _gentle = insulating or SETUP.beam_sensitivity.startswith(("Beam", "Hydr"))
                ep = plan_eds(phases, SETUP.eds_elements or SETUP.elements(), feature, source, SETUP.eds_detector,
                              SETUP.eds_area_mm2, SETUP.eds_dist_mm, I_max=0.1e-9 if _gentle else None,
                              low_kv=_mode.startswith("Low"), tau_s=PROCESS_TIMES_S[_proc] if "SDD" in
                              SETUP.eds_detector else None, si_rate_cps_per_nA=_si or None)
            st.caption("⚠️ **Baseline, not a final answer.** A physics-based starting point; adjust beam energy, "
                       "current and acquisition times at your own discretion for your detector and sample.")
            st.markdown("#### Set these on the microscope")
            a, b, c, d = st.columns(4)
            b_lbl = "Beam energy" + (" (low voltage)" if _mode.startswith("Low") else "")
            a.metric(b_lbl, f"{ep.E0_keV:g} kV")
            b.metric("Probe current", f"{ep.Ip_A * 1e9:.3g} nA")
            c.metric("Pulse processor", _proc.split(" (")[0])
            d.metric("Dead time", f"{ep.dead_fraction * 100:.0f} %")
            a, b, c, d = st.columns(4)
            _lt = [l["live_time_s"] for l in ep.lines if l.get("live_time_s")]
            a.metric("Spot live time (1 % on every line)", f"{max(_lt):.2g} s" if _lt else "–")
            b.metric("Map dwell per pixel", f"{ep.map_dwell_s * 1e3:.2g} ms")
            c.metric("Map pixel", f"{ep.pixel_nm:.0f} nm")
            d.metric("256² map time", f"{ep.map_time_s / 60:.1f} min" if np.isfinite(ep.map_time_s) else "–")
            for w in ep.warnings[:1]:
                st.warning(w)
            _eds_details = st.expander("EDS details: rates, expected error and detection limit per element")
            with _eds_details:
                a, b, c, d = st.columns(4)
                a.metric("Detector", "SDD" if "SDD" in ep.detector else "Si(Li)")
                b.metric("Input / output rate", f"{ep.icr_cps / 1e3:.0f} / {ep.ocr_cps / 1e3:.0f} kcps")
                c.metric("Solid angle" + (" (calibrated)" if _si else ""), f"{ep.solid_angle_sr * 1e3:.1f} msr")
                d.metric("X-ray range (softest line)", f"{ep.xray_range_nm:.0f} nm")
            with _eds_details:
                from semtwin.eds_plan import expected_accuracy
                _acc = expected_accuracy(ep.lines)
                st.dataframe(pd.DataFrame([dict(Element=l["element"], Line=l["line"], **{
                    "Line (keV)": round(l["E_line_keV"], 3), "Edge (keV)": round(l["E_edge_keV"], 3),
                    "Overvoltage U": round(l["U"], 2),
                    "Peak rate (cps)": (("≤ " if l.get("upper_bound") else "") + f"{round(l['rate_cps'])}")
                    if l["rate_cps"] else "not modelled",
                    "Live time for 1 % (s)": (("≥ " if l.get("upper_bound") else "") + f"{l['live_time_s']:.2g}")
                    if l["live_time_s"] else "–",
                    "Expected error, median / 95 % (rel.)": "±{:.1f} % / ±{:.1f} %".format(*_acc[l["element"]]),
                    "Detection limit: 100 s spot / map pixel (wt %)": (
                        f"{l['mdl_spot_wt_pct']:.2g} / {l['mdl_map_pixel_wt_pct']:.2g}"
                        if l.get("mdl_spot_wt_pct") is not None else "–"),
                    "Rate source": "NIST 5 kV standards" if l.get("measured_low_kv") else
                    ("NIST pure standard (L/M line)" if l.get("measured_lm") else
                     ("MC × measured window/absorption" if l.get("soft") else "Monte Carlo")),
                    "X-ray range (nm)": round(l["xray_range_nm"])}) for l in ep.lines]),
                    **FW, hide_index=True)
                for w in ep.warnings:
                    st.warning(w)
                st.caption(f"Why {ep.Ip_A * 1e9:.3g} nA: X-rays are rare (~10⁻⁴ photons per electron into the detector, against "
                           "~0.2 backscattered electrons), so EDS needs more current than imaging. The planner takes the "
                           "lowest current on the instrument ladder that gives a 1 % spot analysis of the weakest line "
                           "within 30 s and a 256² map within 10 min, keeping dead time ≤ 30 %"
                           + (" and ≤ 0.1 nA for this charging / beam-sensitive sample" if _gentle else "") + ". More "
                           "current only shortens acquisition, at the cost of probe size, damage and contamination.")
                st.caption("Rates from Monte Carlo K-shell ionisations × fluorescence yield × detector solid angle; "
                           "soft lines (< 1 keV) × the window + absorption efficiency measured at 5 kV; dead time from a "
                           "paralysable model (SDD τ ≈ 2 µs, Si(Li) ≈ 20 µs). Checked against the NIST 5 kV archive "
                           "(3 SDDs, 75 materials): 1.2–1.8 keV K lines within ±16 % in elements and oxides. Absolute rates "
                           "vary ~4× between instruments – measure one standard to calibrate. Expected error: standards-"
                           "based quantification (DTSA-II) at 5 kV on the same archive. At the planned live time (1 % counting) "
                           "the 95 % interval is ±2·√(1 %² + 1.5 %²) ≈ ±3.6 % relative: the 1.5 % is the systematic part "
                           "DTSA-II's counting σ leaves out. Normalize totals: raw totals there ran 0.80–1.19 "
                           "(beam-current drift). Detection limits: 3.29·√background with a Kramers continuum fitted on the NIST platinum-ore map (planner within +15–30 % of the measured Pt limits there). Maps: single pixels follow Poisson statistics, but in real minerals texture sets a 5–18 % floor that binning beyond 2×2 does not remove. Below: a BSE imaging plan to find and frame the features before acquiring "
                           "spectra.")
        cands = tuple(k for k in CANDIDATE_KV if k >= 3.0)
    with st.expander("Advanced planner options"):
        _profs = list(BSE_RESPONSE_PROFILES)
        bse_prof = st.selectbox("BSE detector energy response (measured on 774 steel images, 4 SEMs)", _profs,
                                index=_profs.index(DEFAULT_BSE_PROFILE), key="bse_prof",
                                help="Solid-state BSE diodes lose signal at low kV (entrance dead layer + amplifier "
                                     "noise). Fitted to the carbide/matrix CNR measured at 5, 10 and 20 kV on each "
                                     "instrument; pick the one closest to yours.")
        sel = st.radio("How to choose among the settings that pass every check",
                       ["Operator rules (kV preference)", "TOPSIS ranking (visibility, resolution, dose, time)"],
                       horizontal=True, key="sel_rule",
                       help="TOPSIS: multi-criteria ranking used by Rahul V. M. et al., Results in Engineering 18, "
                            "101141 (2023). Weights: C·√N 0.4, resolution 0.3, dose 0.15, frame time 0.15.")
        if goal == "topography":
            st.slider("Smallest surface slope to detect (°)", 5, 60, 20, key="min_slope")
    with st.spinner("Scanning beam energies with the MC engine…"):
        gentle = insulating or SETUP.beam_sensitivity.startswith(("Beam", "Hydr"))
        best, plans = recommend(SETUP.phases[:1] if SETUP.assumed_phases() else phases, feature, goal, source,
                                insulating, n_side, min_slope, max_frame,
                                candidates=cands, detectors=dets, surface=SETUP.surface_goal,
                                I_max=0.1e-9 if gentle else None,
                                selection="topsis" if sel.startswith("TOPSIS") else "operator",
                                bse_profile=bse_prof)
    goal = best.goal                               # the planner switches a one-material "composition" plan to topography
    if best.planned_feature_nm and best.planned_feature_nm > feature * 1.001:
        feature = best.planned_feature_nm          # compare and simulate at the size that can actually be imaged
    if SETUP.assumed_phases():
        # A single multi-element alloy (e.g. Inconel 725) for phase contrast: keep the beam settings planned for the
        # alloy itself (kV, current, dwell - checked by users on real alloys), but record them on a BSE detector, which
        # shows the Z contrast of its second phases. In-lens BSE first, chamber BSE if that is all there is.
        _bse = [d for d in dets if DETECTORS[d].signal == "BSE" and best.E0_keV >= DETECTORS[d].min_kV]
        if _bse:
            _bse.sort(key=lambda d: not DETECTORS[d].immersion)
            _req, _pl = best.requested_feature_nm, best.planned_feature_nm
            best = evaluate(phases, feature, "composition", best.E0_keV, source, _bse[0], best.Ip_A, best.dwell_s,
                            n_side, min_slope, insulating, max_frame, bse_profile=bse_prof)
            best.requested_feature_nm, best.planned_feature_nm, best.goal = _req, _pl, "composition"
            best.warnings = [w for w in best.warnings if not w.startswith("Rose criterion")]
            goal = "composition"

    def _hfw(p):
        """Horizontal field width of the planned frame (what the user sets as magnification / HFW)."""
        w = p.pixel_nm * n_side
        return f"{w:.0f} nm" if w < 1000 else f"{w / 1000:.3g} µm"

    def _settings_card(p):
        a, b, c, d, e = st.columns(5)
        a.metric("Detector", p.detector.split(" (")[0].split(" – ")[0])
        b.metric("Beam energy", f"{p.E0_keV:g} kV")
        c.metric("Probe current", f"{p.Ip_A * 1e12:.3g} pA" if p.Ip_A < 1e-10 else f"{p.Ip_A * 1e9:.3g} nA")
        d.metric("Dwell time", f"{p.dwell_s * 1e6:.2g} µs")
        e.metric("Field width (HFW)", _hfw(p), f"{n_side} px across", delta_color="off")
        if p.frames > 1:
            st.caption(f"Integrate **{p.frames} frames** (drift-corrected), {p.frames * p.frame_time_s:.0f} s in total.")
        else:
            st.caption(f"One frame, {p.frame_time_s:.1f} s.")

    # ------------------------------------------------------------- your settings (inputs)
    if SETUP.manual:
        uE, uI, uDw = SETUP.E0_keV, SETUP.Ip_nA, SETUP.dwell_us
        uDet = dets[0]
    rec_box = st.container()
    st.markdown("### Your settings")
    if SETUP.manual:
        st.caption("Taken from tab ② (manual mode).")
        uDet = st.selectbox("Detector", dets, key="u_det")
    else:
        u1, u2, u3, u4 = st.columns(4)
        uDet = u1.selectbox("Detector", dets, key="u_det")
        uE = u2.select_slider("Beam energy (kV)", [0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0],
                              15.0, key="u_E")
        uI = u3.select_slider("Probe current (nA)", [0.0063, 0.013, 0.025, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6,
                                                     3.2, 6.4, 13.0], 0.8, key="u_I")
        uDw = u4.select_slider("Dwell time (µs)", [0.1, 0.3, 1.0, 3.0, 10.0, 30.0], 1.0, key="u_dw")

    user = evaluate(phases, feature, goal, uE, source, uDet, uI * 1e-9, uDw * 1e-6, n_side,
                    min_slope, insulating, max_frame, bse_profile=bse_prof)
    # Is the user's setting at least as good as the planner's? It must pass the same checks, and rank at least as
    # high as the recommendation by TOPSIS among all settings that pass (visibility, resolution, dose, frame time).
    pool = [p for p in plans if _acceptable(p, feature, max_frame)]
    pool = [p for p in pool if p is not best] + [best, user]
    _sc = topsis_scores(pool)
    u_score, r_score = _sc[-1], _sc[-2]
    user_ok = _acceptable(user, feature, max_frame)
    same = (user.detector == best.detector and abs(user.E0_keV - best.E0_keV) < 1e-6
            and abs(user.Ip_A - best.Ip_A) < 1e-15 and abs(user.dwell_s - best.dwell_s) < 1e-12)
    from semtwin.planner import PIXEL_CNR_CLEAN
    user_is_best = (user_ok and not same and u_score >= r_score and user.cnr >= min(CNR_TARGET, best.cnr)
                    and (user.clean or not best.clean)
                    and (not np.isfinite(best.pixel_cnr) or user.pixel_cnr >= min(PIXEL_CNR_CLEAN, best.pixel_cnr)))
    # Phase (Z) contrast: only a BSE detector shows composition reliably. An SE detector's "material" contrast comes
    # from the top nanometres (SE1: surface, oxide, coating - a carbon coat makes it nearly uniform) and from SE2 that
    # merely copy the BSE signal, so an SE setting is never declared better than a BSE plan for phase contrast.
    phase_se = (goal == "composition" and len(set(phases)) > 1 and DETECTORS[user.detector].signal != "BSE"
                and any(DETECTORS[d].signal == "BSE" for d in dets))
    if phase_se:
        user_is_best = False

    def _verdict(p):
        if p.clean:
            return "clean image"
        if getattr(p, "hires", False) and p.pixel_snr * np.sqrt(p.frames) >= 30:
            return "sharp, low noise"
        return "visible but grainy" if p.cnr >= CNR_MIN_OK else "feature not visible (too noisy)"

    with rec_box:
        if user_is_best:
            st.markdown("### Your settings are already the best choice")
            st.success("None of the settings the planner tried beats yours. Keep them.")
        st.markdown("### Recommended settings" + (" (planner's own pick)" if user_is_best else ""))
        _settings_card(best)
        st.caption("⚠️ **Baseline, not a final answer.** These settings are a physics-based starting point from a "
                   "model of your sample and a typical instrument. Every microscope, detector and sample surface "
                   "differs (alignment, contamination, charging, drift), so start here and adjust kV, current, dwell "
                   "and focus/stigmation at your own discretion while watching the live image.")
        if best.planned_feature_nm and best.requested_feature_nm and \
                best.planned_feature_nm > best.requested_feature_nm * 1.001:
            st.warning(f"{best.requested_feature_nm:g} nm is below what this SEM can show for this sample: the "
                       f"smallest visible feature is ≈ {best.planned_feature_nm:.2g} nm, and the settings are for that.")
        for w in best.warnings:                     # only the notes that change what the user should do
            if w.startswith(("Only one material", "No setting on this instrument", "No BSE setting",
                             "No BSE detector", "Insulating sample", "Low-vacuum")):
                st.info(w)
        if gentle:
            st.caption("Charging-prone or beam-sensitive sample: current kept ≤ 100 pA.")

    # ------------------------------------------------------------- images: recommended vs yours
    distinct = len(set(phases)) > 1
    particles = SETUP.sample_type == "Particles on substrate"
    score_goal = "composition" if (goal == "composition" and distinct) else "topography"

    def show(plan, title):
        r = plan_image(SETUP, plan, feature, score_goal, bse_prof, insulating)
        ph_ = r["phantom"]
        figi = plt.figure(figsize=(3.4, 3.95))
        figi._semtwin_fixed_layout = True
        axi = figi.add_axes([0.0, 0.0, 1.0, 3.4 / 3.95])
        det_ = DETECTORS[plan.detector]
        if float(np.mean(r["counts"])) < 3.0:
            # (almost) no signal: an auto-contrast stretch of a few counts is just black; say so instead
            axi.imshow(np.full_like(r["display"], 0.5), cmap="gray", vmin=0, vmax=1)
            axi.text(0.5 * r["display"].shape[1], 0.5 * r["display"].shape[0],
                     f"No usable signal\n{det_.name.split(' (')[0].split(' – ')[0]} collects\n"
                     f"< 3 electrons per pixel at {plan.E0_keV:g} kV", ha="center", va="center", fontsize=8,
                     color="white")
        else:
            axi.imshow(r["display"], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        fr = f" × {plan.frames} frames" if getattr(plan, "frames", 1) > 1 else ""
        figi.text(0.5, 0.985, title, ha="center", va="top", fontsize=8, weight="bold")
        figi.text(0.5, 0.935, f"{det_.name.split(' (')[0].split(' – ')[0]}, {plan.E0_keV:g} kV, "
                  f"{plan.Ip_A * 1e9:.2g} nA, {plan.dwell_s * 1e6:.2g} µs{fr}", ha="center", va="top", fontsize=7)
        axi.axis("off")
        n = r["display"].shape[0]
        L = 0.2 * ph_.fov_nm
        axi.plot([0.04 * n, 0.04 * n + L / ph_.pixel_nm], [0.955 * n] * 2, "y-", lw=2)
        axi.text(0.04 * n, 0.93 * n, f"{L:.0f} nm" if L < 1e4 else f"{L / 1e3:.0f} µm", color="y", fontsize=6)
        return figi, r["vis"], ph_

    st.markdown("### Simulated images")
    i1, i2 = st.columns(2)
    scores = []
    ph = None
    for col, (pl, ttl) in zip((i1, i2), ((best, "Recommended"), (user, "Your settings"))):
        try:
            with col:
                with st.spinner(f"Rendering the {ttl.lower()} image…"):
                    fig_, vis, ph = show(pl, ttl)
                    buf = io.BytesIO()
                    fig_.savefig(buf, format="png", dpi=150)
                    plt.close(fig_)
                    buf.seek(0)
                st.image(buf.getvalue(), **FW)
        except Exception as exc:                       # never leave an empty panel without saying why
            col.error(f"Could not draw this image: {type(exc).__name__}: {exc}")
            print("SEM-Twin image error:", repr(exc), file=sys.stderr)
            continue
        nvis = sum(v["detected"] for v in vis)
        col.markdown(f"**{_verdict(pl).capitalize()}** · test features visible: {nvis} / {len(vis)}")
        scores.append((nvis, pl.d_eff_nm))
    if phase_se:
        st.info(f"For phase (composition) contrast use a BSE detector. Your {uDet.split(' (')[0].split(' – ')[0]} "
                "records secondary electrons: their contrast between phases comes mostly from the surface, oxide or "
                "coating rather than the atomic number, so it can mislead (and a carbon coat makes it nearly uniform).")
    elif not user_is_best and not same and len(scores) == 2:
        if not user_ok:
            st.info("Your settings fail a check: " + (user.warnings[0] if user.warnings else
                                                      "the feature is not reliably visible."))
        elif scores[1][0] >= scores[0][0]:
            st.info("Your settings also work; the recommended ones need less dose or time, or give a cleaner image.")
    if ph is not None:
        st.caption(ph.description + ". Same noise model as a real detector (calibrated on Helios G4 images).")

    # ------------------------------------------------------------- everything else, folded away
    with st.expander("Details: why these settings (contrast, noise, probe, all beam energies tried)"):
        def _col(p):
            return [p.detector.split(" (")[0], f"{p.E0_keV:g}", f"{p.Ip_A * 1e9:.3g}", f"{p.probe_nm:.2f}",
                    f"{p.dwell_s * 1e6:g}" + (f" × {p.frames} frames" if p.frames > 1 else ""), f"{p.pixel_nm:.3g}",
                    f"{p.contrast:.3f}", f"{p.cnr:.1f}", f"{p.pixel_snr:.0f}", f"{p.pixel_cnr:.1f}",
                    f"{p.d_eff_nm:.2g}", _verdict(p)]
        st.table(pd.DataFrame({"Recommended": _col(best), "Yours": _col(user)},
                              index=["Detector", "E0 (kV)", "I_p (nA)", "Probe (nm)", "Dwell (µs)", "Pixel (nm)",
                                     "Feature contrast", "C·√N (Rose ≥ 5)", "Pixel SNR", "Per-pixel CNR",
                                     "Edge sharpness (nm)", "Image"]))
        for w in best.warnings:
            st.caption("Recommended: " + w)
        for w in user.warnings:
            st.caption("Yours: " + w)
        st.markdown("**All beam energies tried**")
        full_width(st.dataframe, pd.DataFrame(best.scan_table).round(4))
        st.markdown("Feature contrast **C = C_bulk × g × P**: *g* = share of the bulk contrast a feature of this size "
                    "keeps (Monte Carlo of the beam on the feature), *P* = share of the probe inside it. Only real "
                    "instrument settings are used. The planner takes the lowest current that gives a clean image "
                    "(pixel SNR ≥ 20, each phase ≥ 8 noise σ from the matrix in one pixel); for nanometre features "
                    "(high-resolution mode) it takes the smallest probe that gives pixel SNR ≥ 30 at a slow scan.")
        lit = literature_for(phases)
        if lit:
            st.markdown("**Literature check: measured optimum for this metal**")
            st.caption(LIT_CITATION)
            st.dataframe(pd.DataFrame([{"Metal": r["sample"], "Best kV (Table 1)": r["table1_kV"],
                                        "Best kV (paper's text)": r["text_section_kV"], "Best spot": r["best_spot"],
                                        "Observation": r["notes"]} for r in lit]), **FW, hide_index=True)

# ----------------------------------------------------------------------------- tab 4
    theme.next_step(st, 3, "Next: check the physics", "next_2")

# ----------------------------------------------------------------------------- tab 4 (validation)

with st.container(key="page_3"):
    theme.section(st, 4, "Validation & uncertainty",
                  "How well the simulator reproduces published data, and how reliable each prediction is.", "chart")
    fdir = os.path.join(ROOT, "docs", "figures")
    for f in ["fig2_eta_vs_Z.png", "fig3_range_vs_KO.png", "fig4_thin_film.png", "fig6_uncertainty.png",
              "fig8_simulated_images.png", "fig9_literature_benchmark.png",
              "fig10_real_vs_simulated.png", "fig11_histogram_realism.png"]:
        p = os.path.join(fdir, f)
        if os.path.exists(p):
            st.image(p)
    st.markdown("#### Compare with your own SEM image")
    st.caption("Upload a Thermo Fisher / FEI TIFF (the acquisition settings are read from the file). SEM-Twin measures "
               "it, simulates the same image with the same kV, current, dwell, frames, pixel size and detector, and "
               "compares. Particle sizes and coverage are fitted from your image; contrast, noise, blur, detector "
               "filtering and display levels are predicted.")
    up = st.file_uploader("Real SEM image (.tif)", type=["tif", "tiff"], key="real_tif")
    if up is not None:
        try:
            real, rp = read_fei_tiff(up)
        except Exception as exc:                      # not an FEI/Thermo file
            st.error(f"Could not read the instrument metadata: {exc}")
            real = None
        if real is not None:
            st.dataframe(pd.DataFrame([{"Instrument": rp["system"], "Detector": f"{rp['detector']} ({rp['signal']})",
                                        "kV": rp["E0_keV"], "Current (nA)": (rp["Ip_A"] or 0) * 1e9,
                                        "Dwell (µs)": (rp["dwell_s"] or 0) * 1e6, "Frames": rp["integrate"],
                                        "Pixel (nm)": round(rp["pixel_nm"], 1), "HFW (µm)": round(rp["hfw_um"], 1),
                                        "WD (mm)": round(rp["wd_mm"], 2)}]), hide_index=True, **FW)
            c1, c2 = st.columns(2)
            pm_default = guess_material(up.name)
            pmat = c1.selectbox("Particle material", MATS, index=MATS.index(pm_default) if pm_default in MATS else 0,
                                key="real_pm")
            smat = c2.selectbox("Substrate", MATS, index=MATS.index("C"), key="real_sub")
            if st.button("Simulate this image", type="primary", key="real_go"):
                with st.spinner("Measuring your image and simulating the same acquisition…"):
                    mr = measure_image(real, rp["pixel_nm"])
                    sim, sph = simulate_like(rp, mr, pmat, smat, npix=512)
                    ms = measure_image(sim, rp["pixel_nm"])
                    sig_up = "BSE" if rp["detector"] in ("CBS", "DBS", "BSED", "vCD") else "SE"
                    dsim = display_image(sim, sph, DISPLAY_LEVELS_BY_SIGNAL[sig_up])
                    ms["display_background"] = float(dsim[sph.phase == 0].mean())
                    ms["display_particle"] = float(dsim[sph.phase > 0].mean())
                n = sim.shape[0]
                y0, x0 = (real.shape[0] - n) // 2, (real.shape[1] - n) // 2
                c1, c2 = st.columns(2)
                c1.image(display_image(real[y0:y0 + n, x0:x0 + n]), caption="Your image (centre crop)", clamp=True)
                c2.image(dsim, caption="SEM-Twin, same acquisition", clamp=True)
                st.dataframe(pd.DataFrame([{"Metric": lab, "Your image": fmt.format(mr[k]), "SEM-Twin": fmt.format(ms[k])}
                                           for k, lab, fmt in KEYS]), hide_index=True, **FW)
                # pixel-intensity histograms after median + mode filtering (Rahul V. M. et al. 2023)
                real8 = (np.clip(real, 0, 255) if rp["bits"] == 8 else np.clip(real / 256.0, 0, 255)).astype(np.uint8)
                hr = np.mean([histogram_feature(t) for t in hist_tiles(hist_preprocess(real8), 128)], axis=0)
                hs = np.mean([histogram_feature(t) for t in hist_tiles(hist_preprocess(
                    (dsim * 255).round().astype(np.uint8)), 128)], axis=0)
                fh, axh = plt.subplots(figsize=(6, 2.6))
                axh.plot(np.arange(52) * 5, hr, "k-", lw=2, label="your image")
                axh.plot(np.arange(52) * 5, hs, "r--", lw=2, label="SEM-Twin")
                axh.set_xlabel("pixel intensity (8-bit, bins of 5)")
                axh.set_ylabel("fraction")
                axh.legend(fontsize=8)
                st.pyplot(fh)
                st.caption(f"Tile histograms after median + mode filtering (method of Rahul V. M. et al., Results "
                           f"in Engineering 18, 101141, 2023). Jensen–Shannon distance {js_distance(hr, hs):.2f} "
                           "(0 = identical; the calibration images give 0.14–0.23).")
    st.markdown("#### Benchmark against real-world optimisation data")
    st.caption(LIT_CITATION)
    lit_all = list(bielicka2025().values())
    if lit_all:
        st.dataframe(pd.DataFrame([{"Metal": r["sample"], "Paper: best kV (Table 1)": r["table1_kV"],
                                    "Paper: best kV (text)": r["text_section_kV"], "Paper: best spot": r["best_spot"],
                                    "SEM-Twin (same instrument, fixed spot)": "15 kV; 10–15 kV within 5 %"}
                                   for r in lit_all]), **FW, hide_index=True)
        st.markdown("Agreement: spot 6–7 blur only at ×15000 (probe > 2 px) and never at ×1000; Ag, Cu and Sn "
                    "favour 10–15 kV on a tungsten SEM. Disagreement: Al and brass (5 kV in Table 1). Brass and Cu "
                    "have almost the same Z, density, η and SE yield, so beam–sample physics predicts the same optimum; "
                    "the different result points to surface state (oxide, polishing), which the model does not include.")
    st.markdown("#### Run an uncertainty budget for your own case")
    c1, c2, c3 = st.columns(3)
    um = c1.selectbox("Material", MATS, index=MATS.index("Cu"), key="um")
    uE0 = c2.slider("E0 (keV)", 2.0, 30.0, 20.0, key="uE")
    un = c3.select_slider("Electrons", [1000, 2000, 4000], 2000, key="un")
    if st.button("Compute uncertainty budget"):
        with st.spinner("Running model variants…"):
            b = uncertainty.budget([Layer(get_material(um))], uE0, n=un)
        for k, v in b.items():
            st.markdown(f"**{k}** = {v['value']:.4g} ± {v['total']:.2g}  (dominant: {v['dominant']})")
            st.bar_chart(pd.Series(v["components"]))
