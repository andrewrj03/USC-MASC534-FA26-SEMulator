"""Fallbacks of the acquisition planner: realistic smallest features, no runaway feature growth."""
from semtwin.planner import recommend


def test_single_material_composition_plans_topography_not_microns():
    best, _ = recommend(["Si"], 100, "composition", "Schottky FEG", False, 1024, 20, 60.0)
    assert best.goal == "topography"
    assert best.planned_feature_nm == 100            # was 5.8 um: the feature grew because C = 0
    assert best.cnr >= 5
    assert any("Only one material" in w for w in best.warnings)


def test_fegsem_resolves_nm_features():
    # Schottky FEG: nm-scale features are imageable (typical high-resolution SEM: 1-10 nm)
    for phases, D, goal in [(["Si"], 2, "topography"), (["Al", "Cu"], 5, "composition")]:
        best, _ = recommend(phases, D, goal, "Schottky FEG", False, 1024, 20, 60.0)
        assert best.planned_feature_nm <= 10, (phases, D, best.planned_feature_nm)
        assert best.probe_nm < 3


def test_high_resolution_cross_section_matches_helios_practice():
    # NiCr cross-section, 1 nm detail, Schottky FEG: operators use the in-lens SE (TLD) at ~3 kV, ~25 pA, 30 us
    # (CNI Helios G4, 200 kx, 0.67 nm pixels). The planner must not fall back to a 12 kV ETD plan or a larger feature.
    from semtwin import materials as M
    M.register_material("NiCr 80/20 (test)", {"Ni": 0.8, "Cr": 0.2}, 8.4)
    best, _ = recommend(["NiCr 80/20 (test)"], 1.0, "composition", "Schottky FEG", False, 1024, 20, 60.0)
    assert best.hires and best.planned_feature_nm == 1.0
    assert "In-lens SE" in best.detector
    assert 2.0 <= best.E0_keV <= 3.0
    assert 13e-12 <= best.Ip_A <= 50e-12
    assert best.dwell_s == 30e-6
    assert best.probe_nm <= 1.0 and best.pixel_snr >= 30
