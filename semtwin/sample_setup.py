"""Experiment setup: the researcher's description of sample, goal and instrument, plus physics-based
checks of that setup (charging, coating, magnetism, beam heating/dose, EDS overvoltage).

Equations (README Sec. I J):
  total yield            sigma(E) = delta(E) + eta(E);  E2 crossover where sigma = 1         (15)
  net charging current   I_c = I_p (1 - sigma)                                             (16)
  coating sheet resist.  R_s = rho_f / t,  rho_f = rho_b (1 + 3 l / (8 t))  (Fuchs-Sondheimer, thick limit) (17)
  magnetic deflection    dx = e B L^2 / (2 p)      (uniform stray field B over path L)     (18)
  beam heating           dT = 4.8 E0[kV] I[uA] / (kappa[W/cm K] d[um])   (Castaing)        (19)
  dose per frame         D = I tau / (e a_pix^2)                                           (20)
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from .materials import get_material, ELEMENTS, Material, SECOND_PHASES
from .analytical import se_yield, eta_compound
from .montecarlo import simulate, Layer
from .components import relativistic, line_energy_keV
from .detection import ETD, T1, T2, BSE_CH, SDD, DETECTORS

DEFAULT_DETECTORS = (ETD, T2, T1, BSE_CH, SDD)      # a typical modern FEG-SEM

E_CH = 1.602176634e-19
ME = 9.1093837e-31
C0 = 2.99792458e8

COATINGS = {  # name: (material, bulk resistivity ohm m, electron mean free path nm, continuity thickness nm, note)
    "None": None,
    "Carbon (evaporated)": ("C", 3.5e-5, 1.0, 10.0,
                            "Low Z: lets the beam into the substrate (keeps BSE contrast), no X-ray overlaps → preferred "
                            "for EDS/WDS. Only a modest conductor, low SE yield (Lec 15)."),
    "Gold (sputtered)": ("Au", 2.2e-8, 38.0, 10.0,
                         "Pure Au does not wet most surfaces: it grows as islands and needs ≥ 10 nm to be continuous "
                         "(Lec 15). Islands are visible at high mag; Au Mα (2.12 keV) overlaps P/S/Zr lines."),
    "Au/Pd 80:20 (sputtered)": ("Au/Pd (80:20)", 1.1e-7, 15.0, 3.0,
                                "Uniform already at 3–5 nm (Lec 15); finer grain than Au; general-purpose coating."),
    "Platinum (sputtered)": ("Pt", 1.06e-7, 20.0, 3.0, "Uniform at 3–5 nm (Lec 15); fine grain for high-resolution SE work."),
    "Iridium (sputtered)": ("Ir", 4.7e-8, 10.0, 2.0, "Finest grain; best for >100 kx SE imaging; expensive."),
    "Chromium (sputtered)": ("Cr", 1.25e-7, 10.0, 3.0, "Fine grain; oxidises, so coat just before imaging."),
}

THERMAL_K = {  # thermal conductivity W/(cm K), room temperature (CRC handbook order of magnitude)
    "Au": 3.17, "Ag": 4.29, "Cu": 4.01, "Al": 2.37, "W": 1.73, "Mo": 1.38, "Ni": 0.91, "Fe": 0.80,
    "Ti": 0.22, "Si": 1.48, "Ge": 0.60, "C": 1.2, "Pt": 0.72, "Pd": 0.72, "Ir": 1.47, "Cr": 0.94,
    "Zn": 1.16, "Mg": 1.56, "Pb": 0.35, "SiO2 (amorphous)": 0.014, "Al2O3": 0.30, "TiO2 (rutile)": 0.08,
    "Si3N4": 0.30, "GaAs": 0.55, "NiAl": 0.76, "Ni3Al": 0.29, "Fe3O4": 0.07, "PMMA": 0.0019,
    "Polyethylene": 0.004,
}

# mount / grounding path: True = conductive path to the stage
MOUNTS = {
    "Conductive carbon tape": True, "Copper tape": True, "Silver paint / paste": True,
    "Clamped to metal holder": True, "Non-conductive mount (epoxy, glass slide, Kapton)": False,
}

GOALS = {
    "Surface topography / morphology": "topography",
    "High-resolution surface detail (< 10 nm)": "topography",
    "Compositional (phase) contrast": "composition",
    "Elemental analysis (EDS)": "composition",
    "Thin-film / buried-layer thickness": "composition",
    "Particle size & shape": "topography",
}


@dataclass
class ExperimentSetup:
    sample_name: str = "My sample"
    sample_type: str = "Bulk"                       # Bulk | Thin film on substrate | Particles on substrate | Cross-section
    phases: list = field(default_factory=lambda: ["Al", "Cu"])
    film: str | None = None
    film_nm: float = 0.0
    film_layers: list = field(default_factory=list)  # [(material, nm), ...] top layer first; film/film_nm = first
    substrate: str | None = "Si"
    sample_um: float = 0.0                          # bulk/cross-section thickness (0 = semi-infinite)
    particle_nm: float = 500.0
    mount: str = "Conductive carbon tape"
    feature_nm: float = 500.0
    electrical: str = "Conductive"                  # Conductive | Semiconductor | Insulating
    magnetic: str = "Non-magnetic"                  # Non-magnetic | Weakly magnetic | Ferromagnetic
    coating: str = "None"
    coating_nm: float = 0.0
    beam_sensitivity: str = "Robust (metal, ceramic)"
    vacuum: str = "Dry, vacuum-stable"
    goal: str = "Compositional (phase) contrast"
    source: str = "Schottky FEG"
    detectors: list = field(default_factory=lambda: list(DEFAULT_DETECTORS))
    eds_area_mm2: float = 30.0
    eds_dist_mm: float = 40.0
    manual: bool = False
    E0_keV: float = 10.0
    Ip_nA: float = 1.0
    WD_mm: float = 10.0
    dwell_us: float = 1.0
    n_side: int = 1024
    max_frame_s: float = 60.0
    eds_elements: list = field(default_factory=list)

    @property
    def surface_goal(self):
        return self.goal == "High-resolution surface detail (< 10 nm)"

    @property
    def eds_detector(self):
        return next((d for d in self.detectors if DETECTORS[d].signal == "X-ray"), None)

    @property
    def imaging_detectors(self):
        return [d for d in self.detectors if DETECTORS[d].signal in ("SE", "BSE")]

    @property
    def planner_goal(self):
        return GOALS.get(self.goal, "composition")

    @property
    def coating_conductive(self):
        return self.coating != "None" and self.coating_nm >= COATINGS[self.coating][3]

    @property
    def grounded(self):
        return MOUNTS.get(self.mount, True)

    @property
    def effectively_insulating(self):
        """Charging expected: insulating sample without a continuous conductive coating, or any sample
        whose only path to ground is a non-conductive mount (floating conductor)."""
        if self.electrical == "Insulating" and not self.coating_conductive:
            return True
        return not self.grounded and not self.coating_conductive

    def layers(self):
        """Film layers (material, nm), top first. Falls back to the single film/film_nm."""
        if self.film_layers:
            return [(m, float(t)) for m, t in self.film_layers]
        return [(self.film, float(self.film_nm))] if self.film else []

    def imaged_materials(self):
        if self.sample_type == "Thin film on substrate" and self.layers():
            return list(dict.fromkeys([m for m, _ in self.layers()] + [self.substrate or "Si"]))
        if self.sample_type == "Particles on substrate" and self.substrate:
            return list(dict.fromkeys(list(self.phases) + [self.substrate]))
        return list(self.phases) + self.assumed_phases()

    def assumed_phases(self):
        """Typical second phases added when a single multi-element alloy is imaged for phase (Z) contrast."""
        ph = list(dict.fromkeys(self.phases))
        if (len(ph) == 1 and ph[0] in SECOND_PHASES and self.planner_goal == "composition"
                and self.sample_type in ("Bulk", "Cross-section")):
            return list(SECOND_PHASES[ph[0]])
        return []

    def stack(self):
        """Layer stack (material, thickness nm) as the beam meets it, coating first."""
        out = []
        if self.coating != "None" and self.coating_nm > 0:
            out.append((COATINGS[self.coating][0], float(self.coating_nm)))
        sub = self.substrate if self.substrate and self.substrate != "None" else None
        if self.sample_type == "Thin film on substrate":
            out += self.layers() + [(sub or "Si", float("inf"))]
        elif self.sample_type == "Particles on substrate":
            out += [(self.phases[0], float(self.particle_nm))] + ([(sub, float("inf"))] if sub else [])
        elif self.sample_um > 0 and sub:
            out += [(self.phases[0], float(self.sample_um * 1e3)), (sub, float("inf"))]
        elif self.sample_um > 0:                  # free-standing slab (foil, lamella): electrons can pass through
            out.append((self.phases[0], float(self.sample_um * 1e3)))
        else:
            out.append((self.phases[0], float("inf")))
        return out

    def elements(self):
        els = []
        for m in self.imaged_materials():
            for e in get_material(m).symbols:
                if e not in els:
                    els.append(e)
        return els


# ------------------------------------------------------------------ charging
def total_yield_curve(material: str, E_keV=None, material_class="insulator"):
    mat = get_material(material)
    E = np.geomspace(0.3, 30, 120) if E_keV is None else np.asarray(E_keV, float)
    eta = np.array([eta_compound(mat, max(e, 1.0)) for e in E])
    delta = np.array([float(se_yield(mat, e, eta=et, material_class=material_class)) for e, et in zip(E, eta)])
    return E, delta, eta, delta + eta


def e2_crossover_keV(material: str, material_class="insulator"):
    """Upper crossover energy E2 where delta + eta = 1 (beam energy for charge balance; Lec 14 point 'B')."""
    E, d, n, s = total_yield_curve(material, material_class=material_class)
    above = np.nonzero(s >= 1)[0]
    if len(above) == 0:
        return None
    i = above[-1]
    if i + 1 >= len(E):
        return float(E[-1])
    # log-linear interpolation between the bracketing points
    x0, x1, y0, y1 = np.log(E[i]), np.log(E[i + 1]), s[i], s[i + 1]
    return float(np.exp(x0 + (1 - y0) * (x1 - x0) / (y1 - y0)))


# ------------------------------------------------------------------ coating
def coating_material(name) -> Material | None:
    c = COATINGS.get(name)
    return None if c is None else get_material(c[0])


def sheet_resistance_ohm(name, t_nm):
    c = COATINGS.get(name)
    if c is None or t_nm <= 0:
        return np.inf
    rho_b, l_nm = c[1], c[2]
    rho_f = rho_b * (1 + 3 * l_nm / (8 * t_nm))
    return rho_f / (t_nm * 1e-9)


def coating_effect(materials, coating_name, t_nm, E0_keV, n=1500, seed=21):
    """MC: BSE coefficient of each material with and without the coating; energy fraction lost in coating."""
    cm = coating_material(coating_name)
    out = []
    for m in materials:
        mat = get_material(m)
        bare = simulate([Layer(mat)], E0_keV, n_electrons=n, seed=seed, n_traj=0)
        if cm is not None and t_nm > 0:
            coated = simulate([Layer(cm, t_nm), Layer(mat)], E0_keV, n_electrons=n, seed=seed, n_traj=0)
            frac_coat = coated.layer_energy_keV[0] / E0_keV
            out.append(dict(material=m, eta_bare=bare.eta, eta_coated=coated.eta, sigma=coated.eta_std,
                            energy_in_coating=frac_coat))
        else:
            out.append(dict(material=m, eta_bare=bare.eta, eta_coated=bare.eta, sigma=bare.eta_std,
                            energy_in_coating=0.0))
    return out


def contrast(a, b):
    return abs(a - b) / max(a, b, 1e-12)


# ------------------------------------------------------------------ magnetism, heating, dose
def magnetic_deflection_um(B_mT, L_mm, E0_keV):
    gamma, beta, _, _ = relativistic(E0_keV * 1e3)
    p = gamma * ME * beta * C0
    return E_CH * B_mT * 1e-3 * (L_mm * 1e-3) ** 2 / (2 * p) * 1e6


def beam_heating_K(E0_keV, I_nA, kappa_W_cmK, d_um):
    """Castaing's estimate of the temperature rise for power deposited in a region of diameter d (bulk
    specimen). For a nm probe the energy is spread over the interaction volume, so pass
    d = max(probe, electron range)."""
    return 4.8 * E0_keV * (I_nA * 1e-3) / (kappa_W_cmK * max(d_um, 1e-4))


def dose_per_frame(I_nA, dwell_us, pixel_nm):
    n = I_nA * 1e-9 * dwell_us * 1e-6 / E_CH
    e_per_nm2 = n / pixel_nm ** 2
    uC_per_cm2 = n * E_CH / (pixel_nm * 1e-7) ** 2 * 1e6
    return e_per_nm2, uC_per_cm2


def thermal_k(material):
    return THERMAL_K.get(material, 1.0)


# ------------------------------------------------------------------ EDS overvoltage
def eds_min_kV(elements, U=2.0):
    """Minimum E0 for overvoltage U on the principal line of every element (edge ≈ 1.13 x Kα, 1.16 x Lα)."""
    rows = []
    for e in elements:
        Z = ELEMENTS[e][0]
        if Z < 4:
            continue
        nm, El = line_energy_keV(Z)
        Ec = ELEMENTS[e][3] if (nm == "Kα" and ELEMENTS[e][3]) else El * (1.13 if nm == "Kα" else 1.16)
        rows.append(dict(element=e, line=nm, E_line_keV=El, E_edge_keV=Ec, E0_min_keV=U * Ec))
    return rows


# ------------------------------------------------------------------ knock-on damage (MASC 534 Lec 8)
AMU_C2_EV = 931.494e6


def knockon_max_eV(E0_keV, A_amu):
    """Largest energy a beam electron can give a nucleus of mass A in a head-on (180 deg) collision.
    Lec 8 (two-body kinematics): E2/E0 = 4 m1 m2 / (m1 + m2)^2 ~ 4 m/M for m << M. Relativistically
        E_max = 2 E0 (E0 + 2 m c^2) / (M c^2)."""
    E = E0_keV * 1e3
    return 2 * E * (E + 2 * 510998.95) / (A_amu * AMU_C2_EV)


def knockon_threshold_keV(A_amu, Ed_eV=25.0):
    """Beam energy at which E_max reaches the displacement energy Ed (~25 eV, Lec 8)."""
    mc2 = 510998.95
    # solve 2 E (E + 2 mc2) = Ed M c^2 for E
    rhs = Ed_eV * A_amu * AMU_C2_EV / 2
    E = -mc2 + np.sqrt(mc2 ** 2 + rhs)
    return E / 1e3
