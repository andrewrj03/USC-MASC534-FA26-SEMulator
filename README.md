# SEMulator: An Interactive Simulator for the Scanning Electron Microscope

**USC MASC 534 – Materials Characterization, Fall 2026 · Term Project**

| Team member | GitHub username | Contributions |
|---|---|---|
| Andrew Jimenez Salgado | `@andrewrj03` | Focused on the GitHub setup, PyCharm, and fed the model published data to help validate each prediction for checking the physics tab (tab 4). Wrote methods section. Edited walkthrough video.  |
| Lonnie Calhoun | `@ldcalhoun24` | Focused on tab 1 to also validate the physics shown in the tab for the components. Verified and wrote the methods and discussion sections. Helped evaluate if recommended settings were reasonable(Tab 3). Proofread the document. Edited walkthrough video. |
| Veronica Martinez Pesante | `@vdmartin15` | Focused on Tabs 2 and 3 of the application, adding datasets for model training and validation. Performed tests and compared the recommended imaging parameters with experimental results reported in the literature to assess their suitability. Additionally, I collaborated with my research group to test materials and evaluate whether the recommended settings were reasonable. Improved the application’s visual design and layout. Proofread the document and verified the contents. |
| Arun Saji | `@Arun23-pixel` | Focused on tab 1 to validate the physics, verify the equations and definitions presented for each component of the SEM. Added the DeepFocus dataset to validate the model. Proofread the document and verified scientific explanations. Helped evaluate if recommended settings were reasonable(Tab 3). |


**Walkthrough video:** [_[link]_](https://drive.google.com/file/d/1nBYa_XyC6s28tsRuImWemKAuOVgs9cs0/view?usp=sharing) · **Instructor:** Dr. Yu-Tsun Shao (`ys755`)

This README is written as a short scientific paper, organized after the *AIP Style Manual*
(4th ed.) used by *Journal of Applied Physics* and *Applied Physics Letters*:
[Abstract](#abstract) ·
[I. Introduction: physical background](#i-introduction-physical-background) ·
[II. Methods: product description and instructions](#ii-methods-product-description-and-instructions) ·
[III. Results: quantitative analysis and validation](#iii-results-quantitative-analysis-and-validation) ·
[IV. Discussion: limitations and future improvements](#iv-discussion-limitations-and-future-improvements) ·
[Acknowledgments](#acknowledgments) · [References](#references).
Equations are numbered (1)–(34), figures FIG. 1–22 and tables TABLE I–XXV in order of appearance; references
are numbered in order of first citation and cited with superscripts. Figures that show other people's data say so
in the caption.

---

## Abstract

Selecting appropriate operating conditions for scanning electron microscopy (SEM) can be challenging for new users, who typically develop this expertise through extensive hands-on experience. The fundamental electron–solid interactions that control image formation are well known, but their impact on practical imaging choices is not always obvious. To help bridge this gap, we present SEMulator, an open-source interactive Streamlit application that simulates the SEM and recommends acquisition settings for a given sample. An interactive SEM schematic lets users explore microscope components and their functions. Additionally, SEMulator combines physics-based predictions with experimental validation to help users understand how operating conditions affect SEM imaging and analysis. Based on the user’s sample and research goal, such as revealing surface topography, resolving compositional contrast between phases, or performing elemental analysis, SEMulator also recommends a starting set of operating conditions, including the detector, beam energy, probe current, and dwell time. SEMulator uses a single-scattering Monte Carlo (MC) model to track electrons as they travel through a material, calculating interaction volumes, backscattered-electron (BSE) coefficients, information depths, and X-ray generation. Calibrated probe and detector models then translate these calculations into secondary-electron (SE) and BSE images with realistic noise, along with predicted energy-dispersive X-ray spectroscopy (EDS) count rates. The MC results agree with empirical fits to measured BSE coefficients, with mean absolute deviations of 7.8% for Z ≤ 30 and 11.9% for Z > 30. The BSE detector model, calibrated using 774 annotated images from four SEMs, accounts for the drop in phase contrast-to-noise ratio at low voltage: at 5 kV, this ratio is lower by factors of 3.5 and 7.2 compared with 10 and 20 kV, respectively. The EDS model reproduces compound-to-element k-ratios from a NIST 5 kV archive within 2%–4%. An uncertainty analysis further identifies the mean ionization energy and the stopping-power law as the dominant sources of prediction uncertainty. Taken together, these results demonstrate that SEMulator is a practical tool for studying SEM operating conditions, interpreting image contrast, and linking electron–solid interaction physics to experimental observations. SEMulator presents these relationships through an interactive interface that will be useful for both microscopy education and informed experimental decision-making.

---

## I. INTRODUCTION: PHYSICAL BACKGROUND

### A. Motivation and scope

In a scanning electron microscope a focused beam of electrons (0.2–30 keV) enters the sample, scatters elastically
off screened nuclei and loses energy to the electrons of the solid. A fraction η of the primaries leaves the sample
again as backscattered electrons (BSE); low-energy secondary electrons (SE, < 50 eV) escape from the top few
nanometres; characteristic X-rays are emitted from a micrometre-sized interaction volume. Image contrast,
resolution and analytical accuracy all follow from these processes, from the probe formed by the electron optics
and from the counting statistics of the detectors.<sup>1,2</sup> Choosing the operating conditions—detector, beam energy
*E*₀, probe current *I*ₚ and dwell time τ—is therefore a physics problem, even though in practice it is solved by
trial and error. SEM-Twin models each link of this chain (Secs. I B–I L) and uses the models to plan an acquisition
and to predict the image or spectrum it will give. This section gives the governing equations, the variables with
their units (Table I) and the assumptions (Sec. I N); Sec. I O maps each model to the MASC 534
lectures.<sup>3</sup>

**TABLE I.** Principal symbols, their meaning and units. Where a symbol has two meanings, the
equations it appears in are given.

| Symbol | Meaning | Units |
|---|---|---|
| $E,\ E_0$ | electron energy; beam (incident) energy | keV |
| $Z_i,\ A_i,\ w_i$ | atomic number; atomic weight; mass fraction of element *i* | –; g/mol; – |
| $\rho,\ N_i$ | density; atom density $N_A\rho w_i/A_i$ | g/cm³; cm⁻³ |
| $J_i$ | mean ionization energy | keV |
| $\sigma_E$ | elastic (screened-Rutherford) cross section | cm² |
| $\alpha$ | screening parameter [Eqs. (1)–(3)]; probe convergence semi-angle [Eqs. (13), (34)] | –; rad |
| $\lambda$ | elastic mean free path [Eq. (2)]; electron wavelength [Eq. (13)] | cm; m |
| $\lambda_{esc}$ | SE escape length | nm |
| $E_c,\ U$ | critical (edge) ionization energy; overvoltage $E/E_c$ | keV; – |
| $\eta,\ \delta$ | BSE coefficient; SE yield (per incident electron) | – |
| $R_{KO},\ R_x$ | Kanaya–Okayama electron range; X-ray generation range | µm |
| $d_p$ | probe diameter containing 50 % of the current (FW50) | nm |
| $I_p$ | probe current | A (pA–nA) |
| $\tau,\ t_f$ | pixel dwell time; frame time | s |
| $C$ | contrast $\lvert S_2-S_1\rvert/S_{max}$ | – |
| $N,\ n_{eff}$ | detected electrons over a feature; effective detected electrons per pixel | – |
| $t,\ x$ | film thickness; Ni atom fraction of a Ni–Al phase | nm; – |
| $k$ | k-ratio $I_{sample}/I_{standard}$ | – |
| $\Omega$ | detector solid angle | sr |
| $c_L$ | detection limit (mass fraction) | wt % |

### B. Electron transport (Monte Carlo engine, `semtwin/montecarlo.py`)

A primary electron of energy *E* (keV) travels a random distance between elastic events, is
deflected, and loses energy continuously along the path.<sup>4</sup>

**Elastic cross section** (screened Rutherford, relativistically corrected) for element *Z*:

$$\sigma_E = 5.21\times10^{-21}\,\frac{Z^2}{E^2}\,\frac{4\pi}{\alpha(1+\alpha)}\left(\frac{E+511}{E+1024}\right)^2\ \text{cm}^2,\qquad \alpha = 3.4\times10^{-3}\,\frac{Z^{0.67}}{E} \tag{1}$$

*Where α comes from (MASC 534 Lec 10).* The Thomas–Fermi (Yukawa) potential $V(r)=-(Ze^2/r)\,e^{-\mu r}$ with
$\mu=Z^{1/3}/a_0$ has the Fourier transform $f(q)\propto 1/(q^2+\mu^2)$, so
$d\sigma/d\Omega\propto 1/(q^2+\mu^2)^2$. With $q=2k\sin(\theta/2)$ this is
$1/(\sin^2(\theta/2)+\alpha)^2$ with $\alpha=(\mu/2k)^2=Z^{2/3}R_y/(4E) = 3.40\times10^{-3}Z^{2/3}/E$ [keV] —
Joy's screening parameter to within 1.4 % (unit-tested). The high-*q* limit is the bare Rutherford
$Z^2/q^4$ law that gives Z-contrast; the low-*q* limit is weakly Z-dependent (Lec 10).

**Mean free path and step length** (Beer–Lambert, Lec 7: $P(x)=1-e^{-x/\lambda}$, $\lambda = 1/N\sigma$) in a material
with atom densities $N_i = N_A\rho w_i/A_i$:

$$\lambda = \Big(\sum_i N_i\sigma_i\Big)^{-1},\qquad s = -\lambda\ln R,\quad R\in(0,1] \tag{2}$$

**Scattering angle** (the element struck is chosen with probability $N_i\sigma_i/\sum N_j\sigma_j$):

$$\cos\phi = 1 - \frac{2\alpha R}{1+\alpha-R},\qquad \psi = 2\pi R' \tag{3}$$

**Energy loss** (Joy–Luo modified Bethe law;<sup>5</sup> used for each step, $\Delta E = s\,|dE/ds|$):

$$\left|\frac{dE}{ds}\right| = 78500\,\frac{\rho}{E}\sum_i \frac{w_i Z_i}{A_i}\ln\!\left[\frac{1.166\,(E + k_iJ_i)}{J_i}\right]\ \text{keV/cm},\quad k_i = 0.731+0.0688\log_{10}Z_i \tag{4}$$

with mean ionization energy $J = (9.76Z + 58.5Z^{-0.19})$ eV.<sup>6</sup> The classical Bethe form<sup>7</sup>
($k = 0$) is kept as a switchable alternative for model-form uncertainty; it fails when $E \lesssim J$.

**Geometry:** laterally infinite layers stacked in *z*; at an interface the step is truncated
(valid because the free path is memoryless). Electrons leaving through *z* = 0 are BSEs; those leaving
a finite bottom surface are transmitted; tracking stops below $E_{min} = \min(0.5, 0.1E_0)$ keV.

**X-ray generation (EDS extension):** K-shell ionizations per unit path<sup>8</sup>

$$Q_K = 6.51\times10^{-20}\,\frac{n_s b_s \ln U}{U E_c^2}\ \text{cm}^2,\quad n_s=2,\ b_s=0.35,\ U = E/E_c \tag{5}$$

are tallied versus depth (φ(z)) and multiplied by the fluorescence yield $\omega_K\approx Z^4/(Z^4+10^6)$.<sup>9</sup>
The k-ratio $k = I_\text{sample}/I_\text{pure standard}$ is formed from generated intensities.

### C. Closed-form models (`semtwin/analytical.py`) used for validation and fast estimates

**Kanaya–Okayama range**:<sup>10</sup> $R_{KO} = 0.0276\,A\,E_0^{1.67}/(Z^{0.89}\rho)$ µm  (6)

**BSE coefficient**, Reuter fit to Heinrich's data:<sup>11</sup> $\eta = -0.0254 + 0.016Z - 1.86\times10^{-4}Z^2 + 8.3\times10^{-7}Z^3$  (7)

**Energy-dependent BSE coefficient**, Hunger–Küchler:<sup>12</sup>
$\eta = E_0^{m}C$, $m = 0.1382 - 0.9211/\sqrt{Z}$, $C = 0.1904 - 0.2236\ln Z + 0.1292\ln^2Z - 0.01491\ln^3Z$  (8).
Compounds: $\eta = \sum_i w_i\eta_i$ (Castaing's rule).

**Tilt dependence**:<sup>13</sup> $\eta(\theta) = (1+\cos\theta)^{-p}$, $p = 9/\sqrt{Z}$  (9) — basis of BSE topographic contrast.

**SE yield** (semi-empirical, after Seiler;<sup>14</sup> MASC 534 Lec 14–15):
$\delta = \tfrac12\,|dE/ds|\,\lambda_{esc}\,\varepsilon^{-1}\,\big(1-e^{-R/\lambda_{esc}}\big)\,
e^{(t/\lambda)(1-\cos\theta)}\,(1+\beta\eta)$  (10),
with escape length $\lambda_{esc}= \lambda_\rho/\rho$ ($\lambda_\rho$ = 9 nm·g cm⁻³ → 0.5 nm Au, 1 nm Cu, 4 nm SiO₂,
7.6 nm PMMA; Lec 14 ranges: metals 0.5–1 nm, insulators 0.5–20 nm), $\varepsilon$ = 30 eV, β = 2 (Lec 14: 2–3),
*R* = Kanaya–Okayama range, *t/λ* = 1.
**Calibration to measured yields** (`analytical.se_calibration_factor`). With λ = 9/ρ alone, light low-density
solids out-yield heavy metals (carbon δ = 0.56 vs gold 0.38 at 5 kV), the reverse of measurement, so Au particles
on carbon came out darker than the film in SE. δ_SE1 is therefore scaled by a factor k(Z, E₀): the smooth trend
in Z of δ_measured/δ_model over the elements in Table 1 of Lin and Joy<sup>15</sup> (δ_m and
E_m fitted to the Joy database,<sup>16</sup> universal law of Eq. (11);
alkali and alkaline-earth metals, whose surfaces oxidise, are left out of the fit). A compound gets the
atom-fraction mean of k. The trend is smooth in Z rather than per element, because one element's tabulated yields
scatter by 25–50 % between laboratories and per-element factors would invent SE contrast between neighbours
such as Ni and Fe. Calibrated metals, Si, C and carbides now give δ_m ≈ 1.1 at E_m ≈ 0.35–0.5 keV, with Au above
C at all E₀ (5 kV: Au 0.32, C 0.24; Lin–Joy curves 0.35, 0.25). Oxides, nitrides and polymers (O, N, H are not
tabulated) keep the uncalibrated model, which reproduces their E₂ crossovers. Metals missing from the table (Co, Mn,
…) get the same smooth trend; left uncalibrated, Co came out 2× brighter in SE than Ni and the planner invented a
42 % SE contrast between these neighbours. For the same reason the planner
does not recommend SE *material* contrast below 5 % (`SE_MATERIAL_C_MIN`): that is inside the model's uncertainty.

$$\frac{\delta}{\delta_m}=1.28\,x^{-0.67}\Big[1-\exp\!\big(-1.614\,x^{1.67}\big)\Big],\qquad x=\frac{E_0}{E_m} \tag{11}$$

* $(1-e^{-R/\lambda})$: at high E₀ only SEs made within λ of the surface escape (δ ∝ S·λ); at low E₀ the whole
  range lies inside the escape layer (δ ∝ E₀/ε → 0). This produces the δ(E₀) maximum of Lec 14:
  δ_m ≈ 1–1.6 at E_m ≈ 450 eV for metals, crossovers E₁ ≈ 0.1 keV and E₂ ≈ 2.5–3.3 keV.
* $e^{(t/\lambda)(1-\cos\theta)}$: the tilt law derived in Lec 15 (SEs generated at depth *t* escape with probability
  $e^{-t\cos\theta/\lambda}$). Reimer's sec θ law<sup>2</sup> is its large-path limit and diverges at grazing incidence.
* Because $|dE/ds|\propto\rho$, $\delta_{SE1}$ is nearly *Z*-independent; material SE contrast comes from the
  SE2 term $\beta\eta$ and topographic contrast from the tilt law.

**X-ray range** (Anderson–Hasler<sup>17</sup>): $R_x = 0.064\,(E_0^{1.68}-E_c^{1.68})/\rho$ µm  (12)

### D. Probe formation (`semtwin/optics.py`)

FW50 probe size after Barth & Kruit,<sup>18</sup> in the form of Hagen & Kruit:<sup>19</sup>

$$d_I=\frac{1}{\alpha}\sqrt{\frac{4I_p}{\pi^2B_rV}},\quad d_A=\frac{0.54\lambda}{\alpha},\quad d_S=0.18C_s\alpha^3,\quad d_C=0.34\,C_c\frac{\Delta E}{eV}\alpha,\qquad d_p=\sqrt{\Big[d_I^{1.3}+\big(d_A^4+d_S^4\big)^{1.3/4}\Big]^{2/1.3}+d_C^2} \tag{13}$$

minimized over the convergence semi-angle α. This replaces the quadrature sum of Goldstein,<sup>1</sup> which overestimates the
probe. **Calibration to real instruments:** effective $C_s$, $C_c$ (and the Schottky reduced brightness ≈ 10⁸ A m⁻² sr⁻¹ V⁻¹<sup>20</sup>)
are chosen so that the model reproduces vendor datasheets:

**TABLE II.** Effective aberration coefficients that make the FW50 probe model, Eq. (13), reproduce vendor resolution
specifications.

| Source | Instrument datasheet | Model | Effective $C_s$ / $C_c$ |
|---|---|---|---|
| Schottky FEG | Thermo Fisher Apreo 2:<sup>21</sup> 1.9 nm at 15 kV / 6.4 nA; 1.2 nm at 1 kV | 1.91 nm; 1.24 nm | 0.18 / 0.10 mm |
| Tungsten | FEI Inspect S50/S60:<sup>22</sup> 3.0 nm at 30 kV; 8.0 nm at 3 kV (spec current assumed ≈ 5 pA) | 3.00 nm; 8.01 nm | 1.12 / 1.00 mm |

The Schottky values are *effective* (they absorb the immersion-lens design and the vendor's edge-resolution convention).
Real currents: recommended currents and dwell times are restricted to an instrument ladder (6.3 pA … 13 nA, as in Apreo 2
application notes;<sup>21</sup> dwell 0.1–30 µs); the manual inputs in tab ② offer the same steps (0.2–30 kV).

### E. Signal statistics (`semtwin/detection.py`)

**Rose criterion**:<sup>23</sup> a feature of contrast $C = |S_2-S_1|/S_{max}$ is visible when
$C\sqrt{N} \ge 5$, where *N* is the number of detected electrons collected over the **feature's area** (Rose's own
definition; with 4 pixels across a feature, $N = 4\pi\,n_{pixel}$)  (14).
With signal yield × collection efficiency ε, the required probe current for $N_{pix}$ pixels in frame
time $t_f$ is $I_{th} = (25/\varepsilon C^2)\,e\,N_{pix}/t_f$  (15), which reproduces the textbook
$I_{th} = 4\times10^{-12}/(\varepsilon C^2 t_f)$ A for $10^6$ pixels<sup>1</sup> (unit-tested).

### F. Planner and image formation (`semtwin/planner.py`, `semtwin/imaging.py`)

* **Edge sharpness** $d_{eff}$: the 20–80 % width of a phase (or topographic) edge in the image, from the probe
  (Gaussian, $d_{50}$ ≈ FWHM) convolved with the signal's own spread  (16). For BSE material contrast the spread is
  the blur that reproduces the Monte Carlo feature retention: $r_{50}=D_{50}/2$, with $D_{50}$ the feature size that
  keeps 50 % of the bulk contrast. For SE it is the ~1 nm SE1 escape, with the SE2 halo added in proportion to its
  share of the contrast; when SE1 and SE2 contrasts have opposite signs the eye sees the sharp SE1 step. The planner
  value agrees with edges measured on the simulated images to ~15 % (`imaging.measure_edge_width`). An earlier
  definition, $\sqrt{d_p^2+(2r_{50})^2}$ with the median exit radius of *all* BSEs, described the faint halo rather
  than the edge: it reported 801 nm for a TiC/Si image whose 100 nm inclusions are plainly sharp. It now reports
  15 nm at 10 kV.
* **Feature contrast from an explicit Monte Carlo of the feature.** The beam lands on a *D* × *D* cylinder of the
  feature phase set flush into the matrix (CASINO-type shape geometry<sup>24</sup>); the retained share of the bulk contrast is
  $g=(\eta_{on}-\eta_m)/(\eta_f-\eta_m)$, capped at 1, and $C_{feat}=C_{bulk}\,g\,P$ with
  $P = 1-2^{-(D/d_p)^2}$ the share of the probe inside the feature  (17). For phase pairs with $|\Delta\eta|<0.06$ the
  geometric retention is measured with a surrogate element ~12 *Z* away so that MC noise does not dominate. This
  replaces an earlier exit-radius rule, $f=P(r_{exit}<D/2)$, which under-estimated small-feature contrast by 10–100×
  (Table XII) and made ordinary settings (e.g. 15 kV, 0.8 nA) look useless. SE material contrast includes SE2 dilution:
  only the SE1 part is local; the SE2 part ($\beta\eta\,\delta_1$, Lec 16) keeps the fraction *g*. The two parts are
  added **with their signs**: a light phase emits more SE1, a heavy one backscatters more and so makes more SE2, and
  they partly cancel (Al vs Cu). Adding their magnitudes, as an earlier version did, over-stated SE Z-contrast up to
  ~70× against the simulated images and could make a chamber SE detector look best for phase contrast.
* **Current and dwell: aim for a clean image.** $C\sqrt{N}\ge5$ over the feature only means *detectable*; with ~13
  pixels per feature it is a per-pixel CNR of ~1.4, and $C\sqrt{N}=10$ still only ~2.8, which looks grainy. The planner
  therefore targets a **clean** image judged pixel by pixel: pixel SNR $\sqrt{n_{eff}}\ge20$ (noise ≤ 5 %) and every
  phase ≥ 8 noise σ from the matrix in a single pixel, $C\sqrt{n_{eff}}\ge8$ (5 is the per-pixel Rose limit, which still
  looks grainy on screen), with $n_{eff}$ the detected electrons per
  pixel × detector DQE × the noise reduction of the detector's scan filter ($(1+a)/(1-a)$, $a=e^{-1/\tau}$; ~3.3×
  for the ETD, whose amplifier averages ~3 samples along the line). Planner and simulated images then agree on pixel
  SNR to ~10 % for every detector. Like an operator it starts at a 1 µs scan and takes the *lowest* ladder current that gets there
  with the probe ≤ feature, slowing to 3, 10, 30 µs only when needed. If the current cap, the probe or the frame-time
  limit stops it, it recommends drift-corrected **frame integration** (≤ 16 frames, ≤ 5 min), and only if that fails
  falls back to $C\sqrt{N}\ge10$, then Rose. Settings that are clean in one frame are preferred over the others.
  Caps: 1.6 nA for SE, 6.4 nA for BSE (13 nA if $C_{bulk}<3\,\%$), 0.1 nA for insulating or beam-sensitive samples.
* **Resolution.** A feature of size *D* is resolvable when the probe FW50 (the quantity behind the vendor's
  resolution figure) is no larger than *D*; the share of the probe inside it, *P* [Eq. (17)], still scales its contrast.
  Pixels are *D*/4, but never finer than Nyquist sampling of the probe, $d_p/2$. An earlier rule, probe ≤ *D*/2, asked
  for 0.5 nm probes for 1 nm features, which this column reaches only at ≥ 10 kV, and sent high-resolution plans to a
  12 kV chamber ETD.
* **High-resolution mode** (FEG, topography goal or a single material, *D* ≤ 10 nm). Resolution comes first, as at
  ×100–200 k: the in-lens SE detector (T2/TLD), 3 kV (2 kV for surface detail), a slow scan (30 µs first) and the
  *lowest* current whose image reaches pixel SNR ≥ 30, which keeps the probe smallest. For a NiCr cross-section with
  1 nm detail the planner now gives **TLD, 3 kV, 25 pA, 30 µs, 0.73 nm probe**, the settings used on the CNI Helios G4
  (3 kV, 25 pA, 30 µs, 0.67 nm pixels, ×200 k). Nanometre detail is judged by edges, grain boundaries and particles,
  which have far more contrast than the nominal 6 % slope contrast, so these plans are accepted on probe size and pixel
  SNR; the Rose number of a weak 1 nm feature (C·√N ≈ 4) is reported as a warning, with frame integration as the remedy.
* **Choice among working settings.** Composition: the kV closest to 15 kV that keeps ≥ 85 % of the best feature
  contrast (reference taken ≥ 4 kV, where η is from the validated mixing rule). Topography: closest to 5 kV on a FEG
  (2 kV for near-surface detail) and to **10 kV on tungsten/LaB₆ columns, following the measured optimum of
  Bielicka et al.<sup>25</sup>** (Sec. III E).
* **When nothing works**: SE detectors are tried for tiny composition features, then a smaller frame, and finally the
  planner **reports the smallest feature that can be imaged** and plans for it. On a Schottky FEG this is a few
  nanometres or less, as expected for high-resolution SEM (typically 1–10 nm): 1 nm for topography (high-resolution
  mode below), 2 nm for Cu in Al, ≈ 4.5 nm for Ni/Fe phases (not 2 nm); on a tungsten column ≈ 45 nm for Co/Ni phases. Enlarging the feature only
  helps when the probe or the interaction volume is the limit: because the pixel is always ¼ of the feature, the
  electrons per feature do not grow with its size. So when even the full bulk contrast (*g* = 1, feature ≫ probe)
  cannot reach $C\sqrt{N}\ge5$ within the current, dwell and frame limits, the planner reports a *contrast* limit
  and suggests another detector, goal or EDS/EBSD, instead of a micrometre-sized "smallest feature". An earlier
  version kept enlarging the feature in that case, and for a single material with a composition goal (no second phase,
  *C* = 0) it reported a smallest feature of 5.8 µm. A single material now gets a topography plan with a note that it
  has no phase contrast.
* Results are cached on disk (`semtwin/data/mc_cache.json`, fixed-seed MC, shipped pre-filled), so plans are instant.
- **Robustness check** (`examples/planner_sweep.py`): 16 cases (single materials, metal pairs, carbides, oxides,
  low-ΔZ Cu/Zn, Ni/Cr/Fe, nanoparticles; 20 nm – 2 µm). Every recommendation lies inside the instrument range
  (0.5–30 kV, 6.3 pA – 13 nA, 0.1–30 µs) and no typical manual setting gives a higher $C\sqrt{N}$ at equal dwell and
  probe size.
* Images: phase/height phantom → η(θ) or δ(θ) per pixel → blurred by probe ⊗ BSE spread →
  Poisson counts with mean $I_p\tau\,\varepsilon\,S/e$.

### G. Thin-film inverse problem (`semtwin/thinfilm.py`)

For a Ni$_x$Al$_{1-x}$ film of thickness *t* on Si, the forward model $\eta(t,x,E_0)$ and
$k_{el}(t,x,E_0)$ is a 13 × 5 × 7 MC grid (3000 electrons per node) interpolated with monotone
cubic (PCHIP) splines. Given measurements for two phases sharing *t*:

$$p(t,x_A,x_B\,|\,\text{data}) \propto \exp\!\Big[-\tfrac12\sum_{\text{phases}}\sum_{E_0}\Big(\tfrac{(\eta^{obs}-\eta^{mod})^2}{\sigma_\eta^2} + \sum_{el}\tfrac{(k^{obs}-k^{mod})^2}{\sigma_k^2}\Big)\Big] \tag{18}$$

with flat priors; $\sigma^2$ = measurement² + forward-model² (forward-model error measured off-grid:
0.007 in η, 3 % + 0.003 in *k*). We report posterior means and 68 % credible intervals.

### H. Uncertainty budget (`semtwin/uncertainty.py`)

$$\sigma_{tot}^2 = \underbrace{\eta(1-\eta)/N}_{\text{statistical}} + \sum_{p\in\{J,\rho,\alpha\}}\sigma_p^2 + \sigma_{model}^2 \tag{19}$$

Input terms from ±10 % *J*, ±5 % ρ, ±20 % screening α (central differences, common random numbers);
model-form term = largest change on swapping Joy–Luo→Bethe stopping or Berger–Seltzer→Bloch *J*.

### I. Column-component models (`semtwin/components.py`, tab ①)

**TABLE III.** Physics model implemented for each SEM column component in tab ① and the check it passes in the unit tests.

| Component | Model implemented | Check (unit-tested) |
|---|---|---|
| Electron gun | Richardson–Dushman<sup>26</sup> $J=\lambda_RA_0T^2e^{-W/kT}$; Schottky lowering $\sqrt{e^3F/4\pi\varepsilon_0}$; Fowler–Nordheim;<sup>27</sup> Langmuir brightness<sup>28</sup> $J(1+eV/kT)/\pi$ | W, 2700 K → 1.75 A/cm² |
| Anode | relativistic γ, v/c, $V^*$, λ | λ(20 kV) = 8.59 pm |
| Condensers / objective | Glaser bell field,<sup>29,30</sup> exact $f=a/\sin(\pi/\omega)$ vs weak-lens $1/f\propto(NI)^2/V^*$; Larmor rotation; thin-lens ray trace; brightness-conserving current | ∫B dz = μ₀NI; weak → exact as k² → 0 |
| Aperture | α = r/D, $I=\tfrac{\pi^2}{4}Bd^2\alpha^2$, depth of field δ/α | – |
| Stigmator | two-fold astigmatism vector minus quadrupole correction; geometric line foci: spot diameters $2\alpha|z\pm\Delta F/2|$, circle of least confusion $\alpha\Delta F$<sup>2,31–33</sup> | focus slider shows the 90° flip of the smear |
| Scan coils | $\sin\theta=e(Bl)/p$, magnification, Nyquist sampling | – |
| ETD | Chung–Everhart SE spectrum<sup>34</sup> $E/(E+\phi)^4$; scintillator → PMT chain, DQE | analytic CDF vs numeric |
| In-lens | SE1 (probe) vs SE2 (MC BSE exit distribution) radial signal | – |
| BSE diode | MC BSE spectrum, (E−E_dead)/3.6 eV pairs, Lambertian solid angle | cos-law integrates to 1 |
| Vacuum | gas mean free path, electron scattering $m=\sigma pL/kT$, skirt radius<sup>35</sup> | m ∝ p |

The SEM schematic in tab ① is an original drawing generated by `app/assets/make_sem_schematic.py`. `components.py` also contains EDS (Moseley-law line energies<sup>36</sup>), EBSD, FIB, gas-injection<sup>37</sup> and drift models (unit-tested) that are not shown in tab ①.

### J. Experiment-setup checks (`semtwin/sample_setup.py`, tab ②)

* **Charging.** Total yield $\sigma(E_0)=\delta(E_0)+\eta(E_0)$ from Eqs. (8), (10); the upper crossover $E_2$
  ($\sigma = 1$) is the beam energy of charge balance, and the net charging current is $I_p(1-\sigma)$  (20)–(21).
  The model gives $E_2\approx3$ keV for SiO₂, Al₂O₃ and PMMA (measured SiO₂: ~2–4 keV) — a starting point only.
* **Coating.** MC of coating/sample stacks gives η with and without coating and the beam energy deposited in the
  coating (per-layer tally). Sheet resistance $R_s=\rho_f/t$, $\rho_f=\rho_b(1+3\ell/8t)$ (Fuchs–Sondheimer,
  thick-film limit<sup>38,39</sup>)  (22); continuity thresholds are typical literature values. Example (10 kV): 10 nm Au raises η(Al)
  from 0.16 to 0.28 and reduces Al/Cu BSE contrast by ~45 %; 15 nm C changes η by < 3 %.
* **Magnetic samples.** Deflection by a stray field $\Delta x = eBL^2/2p$  (23); immersion-mode detectors excluded.
* **Beam heating & dose.** Castaing:<sup>40</sup> $\Delta T = 4.8E_0I/(\kappa d)$ [kV, µA, W cm⁻¹K⁻¹, µm] with *d* = max(probe,
  electron range)  (24); dose per frame $I\tau/(e\,a_{pix}^2)$  (25). These functions remain in `semtwin/sample_setup.py`, but tab ② no
  longer shows a heating/dose panel (kept short for users); a beam-sensitive or non-vacuum-stable sample still gets a
  warning.
* **EDS.** Minimum E₀ for overvoltage U ≥ 2 on every line; X-ray range from Eq. (12). With an EDS goal the planner only
  considers E₀ above this minimum.

### K. Detectors and the EDS planner (`semtwin/detection.py`, `semtwin/eds_plan.py`)

**TABLE IV.** Detectors represented in the planner, the signal each collects, where it sits, common vendor names, and its use.

| Detector | Signal | Where | Typical names | Used for |
|---|---|---|---|---|
| Everhart–Thornley (ETD)<sup>41</sup> | SE1+SE2+SE3 | chamber | Thermo ETD, Zeiss SE2, JEOL LED | topography at medium/high kV |
| In-lens SE (**T2**-type) | SE1-rich | in-lens | Thermo T2/TLD, Zeiss InLens | high-resolution topography, 0.5–5 kV |
| In-column SE (**T3**-type) | slowest SEs (< ~2 eV, ≈23 % of the spectrum) | in-column | Thermo T3 | surface-specific contrast |
| In-lens BSE (**T1**-type) | high-energy BSE | in-lens | Thermo T1, Zeiss EsB | Z-contrast at 1–5 kV, pA currents |
| Chamber BSE diode | BSE | chamber | "SSD-BSD", CBS, AsB | Z-contrast ≥ 5 kV, low vacuum |
| Low-vacuum SE | gas-amplified SE | chamber | LVD, GSED, VPSE | uncoated insulators |
| EDS **SDD** / Si(Li)<sup>42</sup> | X-rays | chamber | — | elemental composition |

On Thermo Fisher's Trinity system<sup>43</sup> T1 (lower in-lens) collects high-energy BSEs, SEs are focused through T1 onto
T2, and the lowest-energy SEs (< 2 eV) reach T3; the T3 collection efficiency in the planner is derived from the
Chung–Everhart spectrum. The planner picks the detector a microscopist would: T1 for Z-contrast below the chamber
diode's ~4 kV threshold, T2/T3 for low-kV surface work, the ETD at higher kV, the LVD for insulators, and it drops
immersion detectors for ferromagnetic samples. Below 4 kV the BSE contrast uses a 20 000-electron MC rescaled to
the Hunger–Küchler value at 4 keV. Probe current is capped at 100 pA for insulating or beam-sensitive samples.

**EDS plan** (goal "Elemental analysis"): E₀ for overvoltage U ≥ 2 (26); detected rate per element
$R=(I/e)\,N_x\,\Omega/4\pi$ with MC-generated photons per electron $N_x$ and $\Omega=A/d^2$ (27); probe current
as an operator chooses it: the **lowest** setting on the current ladder that gives a 1 % spot analysis of the weakest
line within 30 s and a 256² map (≥ 25 counts/pixel) within 10 min, never beyond 30 % dead time of a paralysable
detector, $1-e^{-\mathrm{ICR}\,\tau}$, τ ≈ 2 µs (SDD) or 20 µs (Si(Li)), and ≤ 0.1 nA for charging or
beam-sensitive samples (28). An earlier version always pushed the detector to 30 % dead time; that maximises
throughput but asked for ~16 nA on TiC, where 1.6 nA already gives a 1 % Ti analysis in 3 s. **Soft lines**
(< 1 keV: B, C, N, O, F K) lose X-rays to absorption in the sample (Lec 20) and to the detector window. Their
generated rate is multiplied by the efficiency measured at 5 kV on the NIST archive (Sec. III L): B K 0.12, C K 0.51,
O K 0.53 of a 1–2 keV line, interpolated in ln E (an earlier fixed 0.1 was 5× low for C and O). Above 6 kV the X-rays
are generated deeper and absorbed more, so the rate is shown as an upper bound (≤). Soft lines do not set the current
when harder lines exist. Each line also carries the expected error of standards-based quantification at 5 kV
(median / 95 %: ±3.5 / 7.5 % below 0.4 keV, ±1.2 / 4.4 % at 0.4–1 keV, ±1.1 / 3.4 % above 1 keV);
**Low-voltage mode** (5 kV): transition and heavy elements whose K line is not excited are measured on their L or M
line. The rate is the pure-element rate relative to pure Si K, measured on the NIST archive's SDDs (Ti L 0.10, Fe L 0.51,
Ni L 0.94, Cu L 1.22, W M 0.60, Au M 0.43, Te L 0.02, …; `LOW_KV_LINES`), × the mass fraction (k ≈ C; matrix
effects ignored). The X-ray range falls 5–10× (Fe₃O₄: 1.17 µm at 15 kV → 0.18 µm at 5 kV), and the overvoltage plan
suggests it when its range exceeds the feature. **Pulse processor**: fast (τ ≈ 0.5 µs), medium (2 µs) or high
resolution (6 µs), the range measured on the archive. **Rate calibration**: the net Si K rate on pure Si at 5 kV on
the user's own detector sets the effective solid angle (absolute rates differ ~4× between instruments). The 95 %
interval quoted is ±2·√(1 %² + 1.5 %²) ≈ ±3.6 % relative at the planned live time;
**Beam-energy dependence and heavy elements** (Sec. III M, NIST platinum-ore data set, 20 kV): the soft-line efficiency
falls with E₀ because X-rays are generated deeper (same SDD: C K 0.33 → 0.15, O K 0.69 → 0.22 from 5 to 20 kV);
the planner interpolates in ln E₀ between the 5 and 20 kV tables (C K 0.51 → 0.22, O K 0.53 → 0.17) and flags rates
above 21 kV as upper bounds. Elements without a usable K line (Pt …) are measured on L/M lines with the yield of a pure
standard relative to Si K (Pt Mα 0.32, Pt Lα 0.051 at 20 kV; the 5 kV table for others). Each line also gets a
**detection limit** $c_L=3.29\sqrt{B}/(R_{100}\,t)$, the Currie limit,<sup>44</sup> with B the continuum counts in the peak window during the live time t and $R_{100}$ the net rate of the pure element  (29), for a 100 s spot and one map pixel, with a Kramers continuum<sup>45</sup>
$dN_B/dE = 1.5\times10^{-6}\,\bar Z\,(E_0-E)/E$ photons per electron per keV into 4π  (30), with the constant fitted on that map;
live time for 1 % precision, $N=1/p^2$ (Lec 18) (31); X-ray spatial resolution from Eq. (12) and map pixel/dwell/time.
Example: NiAl/Ni₃Al, 30 mm² SDD at 40 mm → 20 kV, 0.8 nA, 19 kcps in / 19 kcps out (4% dead), ~2.5 s for 1 % on Ni Kα;
X-ray range 1.6 µm. Note: EDS uses an SDD (silicon drift detector); "SSD" usually denotes the solid-state BSE diode.

### L. Experimental data and image scoring (`semtwin/experimental.py`, `imaging.feature_visibility`)

The contrast used by the planner and the simulated images comes from, in order: **measured η** placed in
`validation/data/experimental_eta.csv` (interpolated in log E₀ per element, mixing rule for compounds); the
**Hunger–Küchler fit to measured data** (4–40 keV); below 4 keV, where no fit applies, a 20 000-electron MC
rescaled to the experimental value at 4 keV. Measured tables can be transcribed from Joy's database<sup>16</sup> or imported
from the open ASCII database of Akbari *et al.*<sup>46</sup> with `experimental.load_akbari_ascii(path, Z)`; they then
also appear in the η(Z) comparison of Sec. III A. Every simulated image is **scored** with the ideal-observer form of the Rose criterion,
$d'=\sqrt{\sum_p (S_\text{with}-S_\text{without})^2/S_\text{with}}\ge5$  (32), computed by rendering the noise-free image with and
without each graded test feature (inclusions for composition goals; debris particle and scratch for topography goals) — it is zero when a
"feature" has no contrast (e.g. a single material) and is not fooled by neighbouring features. Each image also
reports its edge sharpness, so a smoother-looking image at high kV is not mistaken for a sharper one.

**Test sample and display** (`imaging.microstructure_phantom`, `semtwin/plan_images.py`). Bulk, cross-section and
thin-film samples are drawn as a polished microstructure: matrix grains (±1.2 % orientation contrast, faint
grain-boundary grooves), irregular precipitates, many on grain boundaries, fine polishing scratches, and a slight
relief on the second phase. The graded test inclusions (0.5×, 1×, 2×, 4× the feature size), a debris particle and a
deep scratch are embedded in it; only these are scored. A single material is drawn as a nodular etched or deposited
surface with debris and pits, except for metals and alloys in bulk or cross-section: there the image shows grains in
orientation (channelling) contrast (±5 %, at least 30 nm wide; columnar along the growth direction with faint FIB
curtaining in a cross-section), as in a Helios TLD image of a NiCr cross-section at 3 kV. Before this, a 1 nm
"smallest feature" shrank the surface texture below the pixel size, the auto contrast stretched pure noise to full
range, and the high-resolution plan looked far worse than the real image. High-resolution plans are shown as a
512 × 512 crop, and a detector that collects < 3 electrons per pixel is shown as "no usable signal" instead of a
black square. BSE images use the calibrated weak tilt response of annular and in-lens detectors
(Sec. III G). The display is the microscope's auto contrast/brightness set on the sample, not on a bright debris rim,
with soft highlight roll-off. It never inverts contrast: the operator map measured on particle images is used only
when the particles are brighter than the substrate, as they were in those images. The scan filter starts each line
in steady state, so the left edge is not dark. The images are a 256 × 256 crop of the **planned frame at the planned pixel size**
(≥ 4 pixels across the smallest feature, but no finer than half the probe; for larger features the field is 64× the feature size), each pixel with the planned dose:
what the microscope screen shows at that magnification. For particles on a substrate the BSE material contrast
uses the same Monte Carlo feature-retention blur as embedded features (where the beam lands decides the signal),
not the substrate's BSE exit radius: the latter (270 nm for carbon at 7 kV) had smeared 50 nm Au particles into the
film. The substrate mottling and detector collection shading, measured on 50–150 µm calibration fields, are scaled
down to the field shown (a 3 µm field sees only a gentle ramp), and the SE mottling has zero mean so it cannot
shift the substrate level. An earlier version drew the same field
with 4.6× finer pixels at the same dwell. That put ~21× more electrons on every feature than the plan does and made
weak settings look visible (TiC/Si, ETD 15 kV 0.8 nA: d′ = 14 against 3.4 at the planned pixel, where the planner
correctly reports C·√N = 3.1 < 5). Now image scoring and planner agree. The app and a 12-sample gallery check (`validation/plan_image_gallery.py`, Sec. III C) use the same code: every
recommended setting in the gallery reaches pixel SNR ≥ 25 in one frame.

### M. Materials library (`semtwin/materials.py`)

60 elements H–Bi (55 selectable as solids; atomic weights IUPAC, densities CRC), 58 compounds — oxides, **carbides** (SiC, WC, TiC, B₄C, Cr₃C₂,
Fe₃C, TaC, ZrC, VC, Mo₂C, NbC, HfC), nitrides/borides, semiconductors, minerals, intermetallics, polymers — and
8 engineering alloys (304 stainless, Inconel 718, Inconel 725, Ti-6Al-4V, brass, bronze, Al 6061, SAC305) at nominal
composition; K-shell edge energies are from Bearden and Burr.<sup>47</sup> Users can add **any** material in tab ② by chemical formula (parentheses and decimal subscripts
supported, e.g. `Ca10(PO4)6(OH)2`, `Ni0.6Al0.4`) or by picking two or more elements in at.% or wt.%. Density is
entered or estimated by the additive-volume rule $1/\rho=\sum w_i/\rho_i$ (typically 5–15 % low for compounds,
e.g. 6.75 vs 7.69 g/cm³ for Fe₃C; unavailable if the material contains O, N, H, F or Cl). Compound properties in all
models use mass-fraction weighting (Secs. I B and I C). A multi-element alloy imaged on its own for phase contrast is not treated as
one material: the plan adds its typical second phases (`materials.SECOND_PHASES`; Inconel 718/725: δ-Ni₃Nb and NbC;
304: Cr₂₃C₆; Ti-6Al-4V: V-rich β; brass: β-brass; bronze: δ; Al 6061: Mg₂Si; SAC305: Ag₃Sn and Cu₆Sn₅), and records the
image on a BSE detector for their Z contrast, keeping the beam settings planned for the alloy itself (Inconel 725,
100 nm phases: in-lens BSE, 5 kV, 1.6 nA, 10 µs, the settings a user confirmed on the real alloy; only the detector
changes). Before this, Inconel 725 alone was planned on an in-lens SE detector. The app names the assumed phases; users can add their own.

### N. Assumptions

Amorphous, laterally homogeneous, flat layers (no channelling/EBSD contrast); continuous slowing
down; no SE cascade transport (SE yield is semi-empirical); conducting samples (charging only flagged);
generated (not emitted) X-rays; Ni–Al density piecewise-linear between Al, NiAl, Ni₃Al and Ni.

### O. Relation to the MASC 534 lectures

**TABLE V.** MASC 534 lecture results and where each is implemented in SEM-Twin.

| Lecture | Course result | Where it lives in SEM-Twin |
|---|---|---|
| 6 Vacuum systems | gas mean free path; monolayer time ≈ 2.5×10⁻⁶ Torr·s / p | tab ① Vacuum; gas-skirt model |
| 7 Beer's law | $P=1-e^{-x/\lambda}$, $\lambda=1/N\sigma$ | MC free path (Eq. 2); beam loss in gas |
| 8 RBS / two-body kinematics | $E_2/E_0=4m_1m_2/(m_1+m_2)^2$, displacement ~25 eV | knock-on check in tab ② (SEM cannot displace atoms heavier than H) |
| 9–10 Cross-sections, form factor | Thomas–Fermi screening $\mu=Z^{1/3}/a_0$, Rutherford high-*q* limit | screening α of the MC (derived, Sec. I B); uncertainty ±20 % on α |
| 12–13 Inelastic scattering, range | CSDA stopping power, Kanaya–Okayama range, beam spreading | Eqs. (4) and (6), Sec. III A |
| 14 Secondary electrons | δ = δ_PE(1+βη), δ(E₀) maximum, E₁/E₂ crossovers, λ_SE | Eq. (10), charging check (tab ②) |
| 15 SE yield & contrast | δ(θ) = δ(0)e^{(t/λ)(1−cosθ)}; coatings (Au ≥ 10 nm, Au/Pd 3–5 nm) | Eq. (10), simulated images, coating check |
| 16 SEM detectors & imaging | ETD chain (3.6 eV/pair, 1–3 % radiative, 10⁶ gain), SE1/SE2/SE3, contamination vs charging | tab ① ETD / in-lens pages, tab ② notes |
| 17 BSE | Niedrig thin-film η, Z and tilt dependence, diode 3.6 eV/pair | Sec. III A (η vs. Z, thin films), BSE detector page |
| 18 Statistics | Poisson noise, Rose SNR > 5, error propagation in quadrature | planner (Eqs. 14–15), uncertainty budget (Eq. 19) |
| 19–21 Core-level spectroscopy, X-ray quantification & detectors | ionization → fluorescence yield ω, Anderson–Hasler range, k-ratios, Fano-limited EDS resolution | thin-film EDS (tab ④), EDS page, Eq. (12) |

---

## II. METHODS

### A. Product description

#### 1. Overview

SEMulator is a Python package (`semtwin/`) with a Streamlit user interface (`app/`). The package can be used on its
own from scripts and notebooks; the app wraps it in four tabs that follow an experiment from the instrument to the
sample, the acquisition plan, and the validation evidence: ① SEM column, ② Experiment setup, ③ Imaging plan, and
④ Validation. Monte Carlo (MC) results for the test-case materials ship in `semtwin/data/mc_cache.json`, so their
plans are instant; the first plan for any other material or film composition runs its MC (about 30 s) and is then
cached.

#### 2. Inputs and outputs of each tab

Table VI lists what the user enters in each tab and what the tab returns.

**TABLE VI.** Inputs and outputs of the four app tabs.

| Tab | Inputs | Outputs |
|---|---|---|
| ① SEM column | one of 13 numbered components on the SEM schematic (gun, anode, C1, C2, aperture, stigmator, scan coils, objective, in-lens SE, ETD, BSE detector, sample/stage, vacuum) | function, governing equations, and a live simulation of each component (Sec. I I). Component 12 is the **interaction-volume simulator**: trajectories, energy-deposition map, BSE spectrum, x-ray φ(z), η, penetration and information depth for bulk, film/substrate, or the coated sample from tab ②, with switchable stopping-power and *J* models. The Stigmator page reads focus and stigmator corrections from two images |
| ② Experiment setup | custom-material builder (formula or element fractions); sample type (bulk, thin film, particles, cross-section); materials or film (single, mixed, or multilayer; Table VII); substrate (or none: 0 = thick, a value = free-standing foil or lamella, simulated with transmission); mounting and grounding; smallest feature; electrical and magnetic behavior; coating type and thickness; beam sensitivity; vacuum compatibility; research goal; electron source; available detectors; recommended or manual kV, current, working distance, and dwell | charging check (δ + η against *E*₀, *E*₂ crossover, charging current); coating effect (MC η with and without coating, contrast loss, sheet resistance, continuity); magnetic beam deflection; beam-sensitivity and vacuum warnings; EDS minimum kV and x-ray range; MC view of the actual (coated) sample. Feeds tab ③ |
| ③ Imaging plan | setup from tab ②; the user's own detector, kV, current, and dwell; advanced options (folded) | settings to type into the microscope: detector, beam energy, probe current, dwell time, field width, and frames (EDS: kV, current, pulse processor, dead time, live time, map dwell); simulated images for the recommended and the user's settings; physics details in a folded *Details* panel |
| ④ Validation | material, *E*₀ | validation figures, on-demand uncertainty budget |

Thin films are entered in tab ② by choosing **Thin film on substrate** and then a film structure (Table VII).

**TABLE VII.** Film structures available in tab ②, what the user enters, and typical use.

| Film structure | You enter | Use it for |
|---|---|---|
| Single material | one material from the list (or one you defined), thickness | a film of one known material |
| Mixed (alloy / co-deposited) | the elements present, one thickness; composition in wt% only if you switch on *Specify composition* | alloy or co-sputtered films, including **combinatorial libraries** |
| Multilayer | the layers, top layer first, and a thickness for each | stacks such as Au on Ti on Si |

For a mixed film without a composition, the planner uses an equal (atomic) mix of the elements. Mixed-film density
follows the rule of mixtures, $1/\rho = \sum_i w_i/\rho_i$; ordered intermetallics are denser (Ni₃Al: 7.5 g/cm³
against 6.8 g/cm³ estimated). The thickness inversion (`examples/unknown_sample_demo.py`) fits one film on a
substrate; for a multilayer it describes the top layer only.

#### 3. User interface

The app uses a custom theme (`.streamlit/config.toml`, `app/theme.py`) with a navy, cyan, and magenta palette,
card-style metrics, and a matching Matplotlib style. The header is an animated 8-bit banner featuring *SEM-bot*, an
original character drawn as a tiny SEM that walks across Al, Cu, Au, and Si tiles, fires its beam, emits
backscattered electrons in proportion to each metal's η (Hunger–Küchler, 20 keV), and hops over a charging insulator;
the animation honors the operating system's reduced-motion setting. Navigation is a row of four large step cards that
act as the tabs. Every page runs on each interaction and only the selected one is shown, so inputs keep their values
when the user switches pages. In tab ②, each selected material appears as a small pixel character colored like the
material, with its mean *Z*, density, and η, wearing the chosen coating as a cap.

#### 4. Code organization

```
semtwin/            physics package
  montecarlo.py     MC engine (Eqs. 1–5)
  analytical.py     closed-form models (Eqs. 6–12)
  components.py     physics of every column component (Sec. I I)
  sample_setup.py   experiment-setup checks: charging, coating, magnetism, heating, EDS (Sec. I J)
  optics.py         probe formation (Eq. 13)
  detection.py      Rose criterion, SNR, dwell time (Eqs. 14–15); BSE-detector energy response (Eq. 33)
  planner.py        acquisition planner (Eqs. 16–17)
  imaging.py        synthetic SE/BSE images with calibrated detector responses
  eds_plan.py       EDS plan: rates, live times, detection limits
  real_images.py    reads Thermo Fisher/FEI TIFFs and simulates the same acquisition
  focus.py          defocus and astigmatism from an image pair (Eq. 34)
  histogram_cnn.py  histogram features, 1-D CNN, TOPSIS, PSO
  literature.py     Bielicka et al. (2025) optimum conditions
  thinfilm.py       thin-film forward model and Bayesian inversion (Eq. 18)
  uncertainty.py    uncertainty budget (Eq. 19)
  data/             MC cache, Ni–Al/Si thin-film grid, focus calibration
app/                streamlit_app.py (entry point), app_column.py (tab ①), app_setup.py (tab ②),
                    app_focus.py (focus assistant), assets/ (schematic and its generator)
validation/         validation scripts and derived data (data/)
examples/           simulated_images_demo.py, unknown_sample_demo.py, planner_sweep.py
tests/              pytest suite
docs/               figures/, screenshots/, auto-generated result tables
```

### B. Instructions

#### 1. Install and launch

1. Clone the repository, create a virtual environment, and install the requirements:
   ```bash
   git clone https://github.com/<org>/USC-MASC534-FA26-SEMulator.git
   cd USC-MASC534-FA26-SEMulator
   python -m venv .venv                        # use python3 on macOS/Linux if python is not found
   source .venv/bin/activate                   # Windows: .venv\Scripts\activate
   python -m pip install -r requirements.txt   # Python ≥ 3.10
   ```
   The requirements are NumPy, SciPy, Matplotlib, pandas, Streamlit ≥ 1.42, streamlit-image-coordinates, and pytest;
   no GPU or compiled code is needed.
2. Launch the app with `streamlit run app/streamlit_app.py`; it opens at `http://localhost:8501`. Page files such as
   `app/app_column.py` cannot be run on their own: from a terminal they stop with
   `ModuleNotFoundError: No module named 'semtwin'`, and PyCharm's Run button only prints "No runtime found" warnings.
   In PyCharm, use a run configuration with module `streamlit`, parameters `run app/streamlit_app.py`, and the
   repository root as the working directory (a path with spaces is fine).
3. Optionally, run `pytest -q` to check the installation with the 142 unit and physics tests.

#### 2. Specify the inputs (tab ②)

4. Under "Sample type", choose bulk, thin film on substrate, particles on substrate, or cross-section, and select the
   materials. Materials come from the library or can be added by chemical formula (e.g., `Ni0.6Al0.4`) or by picking
   elements in atomic or weight percent. For a thin film, choose the film structure (Table VII) and enter each layer's
   thickness.
5. Set the substrate, the smallest feature to be imaged, the mounting and grounding, the electrical and magnetic
   behavior, the conductive coating, the beam sensitivity, and the vacuum compatibility.
6. Under "What do you want to learn?", choose the research goal: surface topography, high-resolution surface detail
   (< 10 nm), compositional (phase) contrast, elemental analysis (EDS), thin-film or buried-layer thickness, or
   particle size and shape. Then choose the electron source (tungsten hairpin, LaB₆, Schottky FEG, or cold FEG) and the
   detectors on your SEM.
7. Read the setup checks (charging, coating effect, magnetic deflection, and for EDS the minimum beam energy and x-ray
   range), and resolve any warning before planning.

#### 3. Interpret the outputs (tab ③)

8. **Imaging plan.** The headline card gives the detector, beam energy, probe current, dwell time, and field width
   (HFW, with the frame size), plus the number of frames to integrate if one is not enough. A note under each
   recommendation states that it is a physics-based starting point to refine on the live image.
9. **Your settings.** Enter your own detector, kV, current, and dwell below the card. The recommended image and yours
   are shown side by side, each with a one-line verdict (clean image, visible but grainy, or not visible) and the number
   of test features seen. A setting is *clean* when pixel SNR ≥ 20 and per-pixel CNR ≥ 8; $C\sqrt{N} \ge 5$
   [Eq. (14)] only means *detectable*. The images are drawn at the planned pixel size and dose, and each test feature is
   scored with the ideal-observer *d*′ [Eq. (32)].
10. **Details panel.** It lists every beam energy tried with its contrast *C*, $C\sqrt{N}$, pixel SNR, per-pixel CNR,
    frame count, and edge sharpness $d_{eff}$ [Eq. (16)]. Warnings name the limit that bound the choice: current cap,
    probe size, frame time, charging, or magnetism. For phase contrast, an SE detector is never ranked above the BSE
    plan, because SE contrast between phases comes mostly from the top nanometers (surface, oxide, or coating) rather
    than from *Z*.
11. **EDS plan** (goal "Elemental analysis"). The card gives the beam energy, probe current, pulse processor, dead
    time, spot live time for 1% precision on every line, map dwell, map pixel, and map time. The folded details list,
    for each element, the line used, the rate (≤ marks an upper bound), the live time for 1% precision, the expected
    error from the NIST archive, the detection limit for a 100 s spot and for one map pixel, and the source of the rate
    (MC, measured L/M yield, or your Si K calibration). On a combinatorial library, read the detection-limit column as
    the smallest fraction of each element that can still be measured anywhere on the library.
12. **Physics and evidence.** In tab ①, click a component to see its equations and live model; the Stigmator page
    returns working-distance and stigmator corrections from two images taken at working distance ± δ/2. In tab ④,
    choose a material and beam energy to see the validation figures and uncertainty budget.

#### 4. Worked example and screenshots

For an Al matrix with 500 nm Cu-rich precipitates on a Schottky FEG (goal: compositional contrast, all detectors
available), tab ② reports a conducting sample that needs no coating (Fig. 1). Tab ③ scans 1–30 kV (Table VIII):
below 5 kV, the smallest current on the ladder (6.3 pA) cannot give a clean image within 16 frames, so those rows
fail; from 5 to 30 kV every setting is clean. Following the composition rule (the kV closest to 15 kV that keeps
≥ 85% of the best contrast, Sec. I F), the planner recommends the in-lens BSE detector at **15 kV, 1.6 nA, 1 µs**,
one 1024² frame (1.05 s), with pixel SNR 28 and per-pixel CNR 13.6 (Fig. 2). Lower beam energy sharpens the phase
edges ($d_{eff}$ = 15 nm at 10 kV against 36 nm at 15 kV) at the cost of pixel CNR. For 100 nm Ni/Cr/Fe phases, whose
bulk BSE contrast is only 4.9%, the planner needs 15 kV, 3.2 nA, and 10 µs for a clean single frame. Figure 3 shows
the interaction volume of the same sample in tab ①.

**TABLE VIII.** Candidate settings evaluated by the planner for the worked example (in-lens BSE, Al matrix with
500 nm Cu-rich precipitates, Schottky FEG, 1024² frame). *C*: feature contrast; pixel SNR and CNR for one frame;
*clean*: pixel SNR ≥ 20 and per-pixel CNR ≥ 8 (with ≤ 16 frames). The recommended row is in bold.

| *E*₀ (kV) | Current (nA) | Dwell (µs) | Probe (nm) | *C* | $C\sqrt{N}$ | Pixel SNR | Pixel CNR | Frames | Clean | $d_{eff}$ (nm) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1–3 | 0.0063 | 0.1 | 0.6–1.1 | 0.40–0.42 | 0 | 0 | 0 | 16 | no | 10–64 |
| 5 | 3.2 | 1 | 2.2 | 0.436 | 39.1 | 25.4 | 11.1 | 1 | yes | 5.7 |
| 7 | 0.8 | 1 | 1.2 | 0.452 | 32.6 | 20.4 | 9.2 | 1 | yes | 8.9 |
| 10 | 0.8 | 1 | 1.0 | 0.468 | 33.5 | 20.2 | 9.5 | 1 | yes | 15.0 |
| 12 | 0.8 | 1 | 1.0 | 0.476 | 33.8 | 20.0 | 9.5 | 1 | yes | 16.7 |
| **15** | **1.6** | **1** | **1.1** | **0.486** | **48.2** | **28.0** | **13.6** | **1** | **yes** | **35.9** |
| 20 | 1.6 | 1 | 1.0 | 0.498 | 48.6 | 27.5 | 13.7 | 1 | yes | 43.0 |
| 25 | 1.6 | 1 | 0.9 | 0.508 | 48.8 | 27.2 | 13.8 | 1 | yes | 80.4 |
| 30 | 1.6 | 1 | 0.9 | 0.515 | 49.0 | 26.9 | 13.9 | 1 | yes | 96.5 |

![FIG. 1](docs/screenshots/tab2_setup.png)
**FIG. 1.** Screenshot of tab ② (Experiment setup) for the worked example: sample type, materials, smallest feature,
electrical and magnetic properties, coating, and goal (left), and the charging, coating, and EDS checks they produce
(right).

![FIG. 2](docs/screenshots/tab3_plan.png)
**FIG. 2.** Screenshot of tab ③ (Imaging plan) for the same sample: the recommended detector and settings, the table of
candidate beam energies (Table VIII), and the simulated recommended and user images at the planned pixel size and dose.

![FIG. 3](docs/screenshots/tab1_interaction_volume.png)
**FIG. 3.** Screenshot of tab ① (SEM column), component 12, the interaction-volume simulator: MC trajectories,
energy-deposition map, BSE energy spectrum, and x-ray depth distribution φ(z) for the sample of tab ②.

#### 5. Reproducing the results

Every number, table, and figure in Sec. III is produced by a script in the repository. The scripts for the HCCI and
NIST data sets run from the derived data stored in `validation/data/`; the Helios and DeepFocus scripts need the
original images, whose measured results are also stored in `validation/data/`.

```bash
python validation/run_validation.py                 # Sec. III A figures + docs/validation_results.md (~5 min)
python examples/simulated_images_demo.py            # Sec. III B, simulated images (~15 s)
python examples/unknown_sample_demo.py              # Sec. III B, unknown-sample inversion (~30 s)
python validation/plan_image_gallery.py             # Sec. III C
python validation/feature_contrast.py               # Sec. III D
python validation/literature_benchmark.py           # Sec. III E
python validation/real_image_comparison.py *.tif    # Sec. III F (needs the Helios TIFFs)
python validation/histogram_realism.py *.tif        # Sec. III G (needs the Helios TIFFs)
python validation/kv_dataset_calibration.py         # Sec. III H, then kv_learning_curve.py
python validation/deepfocus_calibration.py          # Sec. III I (needs the DeepFocus images;
                                                    #   also deepfocus_external_validation.py and deepfocus_test_set.py: III J, K)
python validation/nist_5kev_eds.py                  # Sec. III L
python validation/nist_pgm_map.py                   # Sec. III M
python -m semtwin.build_grid                        # optional: rebuild the thin-film MC grid (~2–5 min)
```
## III. RESULTS: QUANTITATIVE ANALYSIS AND VALIDATION

### A. Core electron–solid physics: interaction volume, η, range, thin films, probe and uncertainty


![FIG. 4](docs/figures/fig1_interaction_volume.png)
**FIG. 4.** MC trajectories (top) and log energy-deposition maps (bottom) for Si at 5 and 20 keV and Au
at 20 keV. Dashed: Kanaya–Okayama range. The pear-shaped (low Z) vs. hemispherical (high Z)
interaction volume emerges from Eqs. (1)–(3) without being imposed.

![FIG. 5](docs/figures/fig2_eta_vs_Z.png)
**FIG. 5.** BSE coefficient vs. Z at 10, 20, 30 keV: MC (N = 4000, ±1σ statistical) vs. the
experiment-based fits of Reuter<sup>11</sup> and Hunger–Küchler.<sup>12</sup> Measured points placed in
`validation/data/experimental_eta.csv` are overlaid automatically.

**TABLE IX.** Selected BSE coefficients: MC (4000 electrons, ±1σ statistical) vs. the Hunger–Küchler
fit<sup>12</sup> to measured data. Full table of 39 points in `docs/validation_results.md`.

| E₀ (keV) | Element | η (MC) ± σ | η (H–K) | Deviation |
|---|---|---|---|---|
| 20 | C | 0.058 ± 0.004 | 0.058 | 0.0 % |
| 20 | Al | 0.163 ± 0.006 | 0.152 | +7.8 % |
| 20 | Cu | 0.327 ± 0.007 | 0.302 | +8.2 % |
| 20 | Ag | 0.426 ± 0.008 | 0.398 | +7.1 % |
| 20 | Au | 0.547 ± 0.008 | 0.484 | +13.0 % |
| 10 | Au | 0.561 ± 0.008 | 0.472 | +18.9 % |

Mean |deviation| over 39 points: 9.7 % (Z ≤ 30: 7.8 %; Z > 30: 11.9 %); signed mean +9.2 %.
The deviation is systematic (positive), increases with Z and decreasing E₀ — the known signature
of the screened-Rutherford cross section relative to Mott cross sections.<sup>4</sup>

![FIG. 6](docs/figures/fig3_range_vs_KO.png)
**FIG. 6.** Penetration depth vs. E₀. The deepest MC electron reaches 0.83–0.94 R_KO in Al,
0.75–0.86 R_KO in Cu and 0.62–0.77 R_KO in Au: R_KO behaves as an upper bound, increasingly
conservative for high Z.

![FIG. 7](docs/figures/fig4_thin_film.png)
**FIG. 7.** (a) η of Au films on Si at 20 keV saturates at t ≈ 200 nm ≈ 0.23 R_KO(Au) — the BSE
*information depth* is a small fraction of the range. (b) Transmission through free-standing Al falls
below 1 % at t ≈ 3.5 µm ≈ 0.84 R_KO, consistent with Fig. 6. (c) Free-standing Au and C films vs. the
single-scattering formula of Lec 17 (after Niedrig<sup>48</sup>), $\eta=\pi n t Z^2a_0^2(R_y/E_0)^2$: agreement for Au at 1–2 nm
(MC/formula = 1.17 ± 0.2) and for C over the whole 2–100 nm range (0.8–1.5, within MC statistics); for thicker Au
the MC exceeds the formula (1.5× at 5 nm, 1.6× at 10 nm, 3.0× at 50 nm) as plural and multiple scattering set in —
the breakdown for heavy/thick films that the lecture predicts. (Table 2b in `docs/validation_results.md`.)

![FIG. 8](docs/figures/fig5_probe_size.png)
**FIG. 8.** Optimized probe diameter vs. current (Eq. 13). At 1 nA, 20 kV: Schottky FEG 2.7 nm
(α = 10.8 mrad), tungsten 32.7 nm. The 1000× brightness ratio would give ~32× via the source term
($d_G\propto B^{-1/2}$); aberrations reduce the realised ratio to ~12×.

![FIG. 9](docs/figures/fig6_uncertainty.png)
**FIG. 9.** Uncertainty budget for η, Eq. (19), at three representative cases: contributions of MC counting
statistics (*N* = 4000), the mean ionization energy *J* (±10 %), density ρ (±5 %), the screening parameter α
(±20 %) and model form (stopping-power law and *J* parametrization). Values in Table X.

**TABLE X.** Uncertainty budget for η (absolute units) for the three cases of Fig. 9; the last column
names the dominant term.

| Case | η | stat. | J ±10 % | ρ ±5 % | α ±20 % | model form | total | dominant |
|---|---|---|---|---|---|---|---|---|
| Cu, 20 keV | 0.321 | 0.007 | 0.011 | 0.000 | 0.005 | 0.009 | 0.016 | J |
| Au, 5 keV | 0.577 | 0.008 | 0.015 | 0.000 | 0.010 | 0.158 | 0.159 | model form |
| C, 10 keV | 0.067 | 0.004 | 0.000 | 0.000 | 0.001 | 0.012 | 0.013 | model form |

Physical insights: (i) bulk η is *exactly* density-independent — all lengths scale as 1/ρ, so the
backscattered fraction cannot change; density matters only for thin films and absolute depths.
(ii) For Au at 5 keV the Bethe law breaks down (E₀ is only ~6 J), so model choice dominates.
(iii) At 20 keV in Cu, the uncertain mean ionization energy dominates.

### B. Simulated images and the unknown-sample inversion

![FIG. 10](docs/figures/fig8_simulated_images.png)
**FIG. 10.** Simulated 256 × 256 images of Al with Cu inclusions (0.25, 0.5, 1, 2 µm) plus a purely topographic bump and
scratch. Inclusions are scored with the ideal-observer d′ (Sec. I F). (a) In-lens BSE, 15 kV, 0.1 nA, 1 µs (the fixed settings of `examples/simulated_images_demo.py`; the current
planner asks for 1.6 nA to reach a clean image, Sec. II E):
$C\sqrt{N}$ = 12, 4/4 detected. (b) 20 kV, same dose: 4/4 (the 500 nm features are still larger than the BSE information
volume). (c) ETD-SE: topography dominates and the material contrast is weaker ($C\sqrt{N}$ = 8.5). (d) 10× lower current:
$C\sqrt{N}$ = 3.8 – detected but grainy.

![FIG. 11](docs/figures/fig7_unknown_sample.png)
**FIG. 11.** Unknown-sample challenge. (a) "Measured" η(E₀) for both phases (independent MC with
20 000 electrons + 2 % calibration noise) and best fit. (b–d) 1σ/2σ/3σ likelihood regions for phase A.

**TABLE XI.** Inversion of the two-phase Ni–Al film on Si (truth: *t* = 120 nm, x_A = 0.50,
x_B = 0.75): posterior means with 68 % credible intervals for three data sets.

| Data used | t (nm) [68 % CI] | x_Ni,A | x_Ni,B |
|---|---|---|---|
| BSE, 20 kV only | 180 [87, 309] | 0.34 [0.14, 0.57] | 0.52 [0.27, 0.81] |
| BSE, 3–25 kV | 119 [110, 127] | 0.51 [0.48, 0.54] | 0.80 [0.72, 0.88] |
| BSE + EDS, 3–25 kV | 121 [120, 122] | 0.50 [0.49, 0.51] | 0.75 [0.74, 0.75] |

A single-energy BSE image is fundamentally degenerate — a thin Ni-rich film and a thicker Al-rich
film give the same η (diagonal valley, Fig. 11b). Varying E₀ moves the interaction volume through the
film/substrate interface and breaks the degeneracy; EDS k-ratios add direct compositional
information and reduce the thickness uncertainty about eightfold.

### C. Planner and simulated images agree on twelve test samples (`validation/plan_image_gallery.py`)

The planner predicts pixel SNR and per-pixel CNR from Eqs. (14)–(17); the renderer then draws the image at that
setting with Poisson noise and the calibrated detector response. Fig. 12 shows the recommended image for twelve
setups: two-phase alloys (Al/Al₂Cu, Al–Cu with 100 nm phases, Fe/Fe₃C, Ni/Ni₃Al, Cu/W), a Si surface for
topography, Au particles on C, insulating LaPO₄ powder on C, a NiAl film on Si, beam-sensitive PMMA, and two SE
settings for comparison. Every recommended setting reaches pixel SNR ≥ 25 in one frame, and pixel SNR measured on
the rendered images agrees with the planner to ~10 % for every detector (Sec. I F).

![FIG. 12](docs/figures/fig17_plan_image_gallery.png)
**FIG. 12.** Images rendered by the app for the planner's recommended setting on twelve test samples (same code as
tab ③; 256 × 256 crops of the planned frame at the planned pixel size and dose). Each title gives the sample,
detector, E₀, probe current, dwell time, probe size, number of integrated frames, and the predicted pixel SNR,
per-pixel CNR and $C\sqrt{N}$. The top-left panel is the worked example of Sec. II E. The last two panels force an
ETD or in-lens SE detector at 5 kV for comparison.

### D. Feature contrast: explicit MC vs. the old exit-radius rule (`validation/feature_contrast.py`)

Both bulk limits are reproduced exactly (a huge Cu inclusion in Al gives η = η(Cu); an Al "inclusion" in Al gives η(Al)
within MC noise). Table XII gives the retained contrast *g*.

**TABLE XII.** Retained BSE contrast *g* of a *D* × *D* cylindrical feature set flush into the
matrix, from the explicit MC (6000 electrons), compared with the earlier exit-radius rule *f*.

| Pair | E₀ | D = 20 nm | 50 nm | 100 nm | 300 nm | old rule f (20/50/100/300 nm) |
|---|---|---|---|---|---|---|
| Au in C | 5 kV | 1.22 | 1.13 | 1.00 | 1.00 | 0.03 / 0.04 / 0.12 / 0.62 |
| Au in C | 15 kV | 0.42 | 0.85 | 1.15 | 1.14 | 0.00 / 0.01 / 0.02 / 0.04 |
| Cu in Al | 5 kV | 1.32 | 1.86 | 1.32 | 1.00 | 0.02 / 0.07 / 0.19 / 0.78 |
| Cu in Al | 15 kV | 0.30 | 0.67 | 1.09 | 1.99 | 0.01 / 0.01 / 0.02 / 0.05 |

Values above 1 (contrast larger than bulk) come from electrons that scatter in the heavy feature and escape sideways
through the lighter matrix; this is a real geometric effect in the simulation, but it has not been checked against
experiment, so the planner caps *g* at 1 (conservative).

### E. Benchmark against real-world optimization data (`validation/literature_benchmark.py`)

Bielicka et al.<sup>25</sup> imaged Al, brass, Cu, Ag and Sn on an FEI Inspect S60 (tungsten filament, SE) at 5, 10, 12.5 and
15 kV, spot sizes 3–7 and ×1000–×15000, and judged the best conditions by eye (their Table 1, stored in
`validation/data/bielicka2025_optimal_conditions.csv`). SEM-Twin re-creates that experiment: tungsten column calibrated
to the Inspect datasheet;<sup>22</sup> ETD imaging; η, SE yield and SE2 halo of each metal; ×15000 field with 8.3 nm pixels
(HFW = 127 mm / M); a rough surface with 25 nm texture; image quality = texture SNR. Two inputs are not in the paper and
are stated as assumptions: spot 3–5 ≈ 0.03–0.3 nA and spot 6–7 ≈ 1–3 nA at 15 kV, and current ∝ kV at a fixed spot
(gun brightness ∝ V).

![FIG. 13](docs/figures/fig9_literature_benchmark.png)
**FIG. 13.** (a) Simulated ×15000 image quality vs. kV at fixed spot; stars mark the best kV reported by
Bielicka *et al.*<sup>25</sup> (their Table 1). (b) Tungsten probe
diameter vs. current compared with 2 pixels at ×1000, ×5000 and ×15000.

**TABLE XIII.** Findings of Bielicka *et al.*<sup>25</sup> (FEI Inspect S60, five metals) compared with
SEM-Twin's simulation of their experiment (✔ agree, ≈ partly, ✘ disagree).

| Finding in the paper | SEM-Twin | Agreement |
|---|---|---|
| Spot size makes no visible difference at ×1000 | probe ≤ 0.34 px at ×1000 for every spot | ✔ |
| Spot 6–7 blurs fine detail at ×15000; spot 3–5 sharp | spot 6–7: 3.4–5.2 px; spot 3: 0.9 px | ✔ |
| Ag best at 15 kV | best at 15 kV | ✔ |
| Cu best at 10–12.5 kV (text: 10–15 kV) | 10–15 kV within 5 %, maximum at 15 kV | ✔ (flat optimum) |
| Sn best at 10 kV, weak kV dependence | 10–15 kV within 5 % | ≈ |
| Al best at 5 kV (Table 1; the text says 10–12.5 kV) | 15 kV | ✘ vs. Table 1, ≈ vs. text |
| Brass best at 5 kV | 15 kV | ✘ |

The disagreements are informative. Brass and Cu have almost the same Z, density, η and SE yield, so beam–specimen physics
gives them the same optimum (their curves overlap in Fig. 13a); the paper's different optimum for brass must come from the
surface state (oxide, zinc depletion, polishing), which a bulk model cannot predict. The study also shows why the
planner's default topography voltage on thermionic instruments is now 10 kV rather than the FEG value of 5 kV.

### F. Calibration and check against real SEM images (`validation/real_image_comparison.py`)

Five images recorded at the USC Core Center of Excellence in Nano Imaging (CNI) on a **Thermo Fisher Helios G4 PFIB UXe** (Elstar FEG column) of carbon-coated LaPO₄ and GdPO₄
powders on carbon were used: one ETD image (SE, 15 kV, 6.4 nA, 5 µs × 8 frames, 562 nm pixels) and four CBS images (BSE,
A+B+C+D, 10 kV, 1.6 nA, 5 µs × 5 frames, 193–270 nm pixels). `semtwin/real_images.py` reads the acquisition settings that
the microscope stores in each TIFF (tag 34682) and measures quantities that do not depend on the arbitrary
contrast/brightness setting: particle coverage and log-normal size distribution, pixel noise with Immerkær's
texture-robust estimator,<sup>49</sup> the noise model σ² = g·S + σ₀² (shot noise + electronic floor), the scan-direction
filter from the exact discrete single-pole response of the along-scan/across-scan power ratio (unbiased on test noise
to < 2 %), edge blur, and the display grey levels. LaPO₄ (4.93 g/cm³) and GdPO₄ (5.55 g/cm³) were added to the library.<sup>50</sup>

**What the images taught the simulator** (all now in `semtwin/imaging.py` / `detection.py`) is listed in
Table XIV.

**TABLE XIV.** Effects found in the real Helios images, the evidence for each, and the
model adopted in the simulator.

| Effect | Evidence in the real images | Model |
|---|---|---|
| Detector scan filter | ETD: high-frequency power along the scan ≪ across it | single-pole filter, τ = 1.6 dwell (ETD), 0.2 (CBS) |
| Detector efficiency and noise floor | CBS noise rises more slowly than √S | DQE 0.20 (× collection 0.4), floor 0.7 % (closed-loop fit to CNR 69 and noise ratio 1.51) |
| Thin particle edges | soft BSE edges, small particles dimmer | MC η(t) of a particle layer on the substrate (Lec 17) |
| Residual blur | edge σ ≈ 1.7 px at both pixel sizes, pixel noise still white | 1.4 px signal blur before detection (CBS) |
| Little topography in CBS sum mode | evenly bright faceted grains | tilt term of η weighted 0.2 |
| SE edge effect, ETD shadowing | bright edges and small particles; shading | escape through side walls within the electron range; shadow cast away from the ETD |
| Insulator SE emission | LaPO₄/carbon signal ratio 2.82 | SE yield × 1.6 for insulating phases (the semi-empirical SE model under-predicts insulators, Sec. IV) |
| Charging streaks | grey bands along the fast scan behind LaPO₄ grains, despite the coating | exponential trail along x, spread over a few lines |
| Operator's contrast/brightness | substrate 0.15–0.20, particles 0.78–0.89 of full scale | substrate → 0.17, particles → 0.81 |

![FIG. 14](docs/figures/fig10_real_vs_simulated.png)
**FIG. 14.** Real images (left; Thermo Fisher Helios G4 PFIB UXe, USC CNI: carbon-coated GdPO₄ powder, CBS,
10 kV, and LaPO₄ powder, ETD, 15 kV) and SEM-Twin images simulated with the acquisition parameters read from the
same TIFF files (right). Measured values are compared in Table XV.

**TABLE XV.** The same measurements applied to the real and simulated images of Fig. 14 (particle
statistics are fitted; everything else is predicted).

| Image | Coverage real / sim | CNR per pixel real / sim | Edge blur (px) real / sim | Scan τ/dwell real / sim | Display bg / particles real → sim |
|---|---|---|---|---|---|
| GdPO₄ CBS, 193 nm px (3 images) | 0.26–0.33 / 0.27–0.34 | 69–70 / 66 | 1.7–1.8 / 1.6–1.7 | 0–0.4 / 0–0.4 | 0.16 / 0.81 → 0.17 / 0.81 |
| GdPO₄ CBS, 270 nm px | 0.40 / 0.40 | 63 / 65 | 1.6 / 1.6 | 0 / 0.4 | 0.18 / 0.78 → 0.17 / 0.81 |
| LaPO₄ ETD, 562 nm px | 0.14 / 0.14 | 45 / 70 | 1.2 / 1.1 | 1.63 / 1.94 | 0.20 / 0.89 → 0.17 / 0.76 |

Remaining differences: the ETD image's pixel "noise" includes the powder's real sub-pixel surface texture, so its CNR
is lower than predicted; real charging bands are stronger and less regular; real GdPO₄ agglomerates are fuzzier and
show more internal structure. The calibration comes from one instrument, two detectors and two materials. Upload more
images (tab ⑤, *Compare with your own SEM image*) to test it on other conditions. The original TIFFs are not included
in the repository (size); the measured values are in `validation/data/real_image_calibration.json`.

### G. Histogram realism test and multi-criteria ranking (`semtwin/histogram_cnn.py`, `validation/histogram_realism.py`)

Rahul V. M., Balaji and Narendranath<sup>51</sup> classified SEM images by the 52-bin pixel-intensity histogram of 128×128
tiles (median + mode filter, intensities rounded to multiples of 5) with a 1-D CNN, and ranked machining settings
with TOPSIS and particle-swarm optimisation (PSO). SEM-Twin uses all three:

* **Realism test.** The same preprocessing is applied to the real Helios images and to SEM-Twin images of the same
  acquisition. Jensen–Shannon distance of the mean tile histograms (0 = identical) went from 0.58–0.78 before to
  0.14–0.23 after fitting the particle/substrate appearance (`PHANTOM_CALIBRATION`) and adding BSE shadowing,
  collection shading and detector flare (Fig. 15). A CNN trained to tell real from simulated tiles still succeeds
  96 % of the time (98.6 % CBS, 89.8 % ETD), so the images are close in grey-level statistics but not
  indistinguishable. A CNN trained on real tiles to recognise the acquisition recognises the simulated CBS-193 nm
  and ETD tiles (98 %, 94 %) but not CBS-270 nm (0 %).
* **TOPSIS**<sup>52</sup> (Eqs. 3–8 of Ref. 51) ranks every evaluated setting on visibility (per-pixel CNR, saturating at 16),
  edge sharpness (never finer than the pixel), dose per pixel and acquisition time, both including frame integration (weights
  0.4/0.3/0.15/0.15). It is shown in the *Why this recommendation* table and can
  replace the operator rule as the selection rule (radio button on the plan page).
* **PSO**<sup>53</sup> (Eqs. 1–2 of Ref. 51) reproduces the paper's own regression optimum: within its bounds, Eq. 11 of Ref. 51 is maximal at
  T_on = 125 µs, T_off = 55 µs, SV = 30 V, WF = 2 m/min (P = 0.883, confirmed by grid search), higher than the two
  optima reported in the paper (P = 0.731, 0.821). Its PSO used acceleration coefficients of 0.01, which barely move
  the particles; we use 1.5.

![FIG. 15](docs/figures/fig11_histogram_realism.png)
**FIG. 15.** Mean pixel-intensity histograms of 128 × 128 tiles after the median + mode preprocessing of Rahul V. M.
*et al.*,<sup>51</sup> for real Helios images (black) and SEM-Twin images of the same acquisitions (red, dashed): CBS at 193 and
270 nm pixels and ETD at 562 nm pixels. A CNN trained to separate real from simulated tiles still reaches 96 %
accuracy (50 % would mean indistinguishable).

### H. Beam energy for phase contrast: 774 annotated images (`validation/kv_dataset_calibration.py`)

**Data.** 774 SEM images from the open HCCI dataset of Bachmann *et al.*<sup>54</sup> (high-chromium cast iron, 26 wt % Cr;
the public release holds 777) in three conditions (as-cast; quenched from 980 °C; quenched and
tempered 9 h), Nital or Vilella etch, overview and detail fields, taken on four SEMs (Thermo Fisher Helios G4 PFIB and
Helios NanoLab, Zeiss Gemini, TESCAN VEGA3) with SE, BSE and InLens detectors at 5, 10 and 20 kV and two dwell times,
each with a 7-class phase mask (austenite, fresh/tempered martensite, retained austenite, eutectic and secondary
carbides). Every mask matches its image pixel for pixel. For each image and phase pair:
CNR = |μ_a − μ_b| / σ, with σ from adjacent pixels of the same phase. This does not depend on the operator's
brightness/contrast setting. 775 groups (same field, detector, dwell, phase pair) were imaged at all three kV.

**What the data say** (Fig. 16c). For carbide/matrix contrast, BSE is best at 20 kV in 87 % of the fields; SE and
InLens are best at 5 kV (53 %, 73 %). BSE CNR rises 3.5× from 5 to 10 kV and 7.2× from 5 to 20 kV (short dwell,
median of 81 fields).

**What the model said before.** Mean-Z contrast between the Fe–Cr matrix and M₇C₃ barely changes with kV, so the
planner — which counted every backscattered electron equally — predicted only 1.04× and 1.08×. The SE model needed no
change: it predicts 0.78× / 0.60× for 10 / 20 kV; measured SE 0.84 / 0.62, InLens 0.69 / 0.44
(Fig. 16b).

**What was missing: the BSE diode.** A solid-state BSE detector converts each electron's energy, minus the loss in
its entrance dead layer, into electron–hole pairs (3.6 eV each),<sup>55–57</sup> and its amplifier adds a fixed noise. With a
mean BSE energy of 0.69 E₀ (this code's MC for Fe–Cr, 3–30 kV), the detector delivers the counting statistics of

  n_eff = N · E_dep² / (E_dep² + K · I_ref / I),  E_dep = 0.69 E₀ − E_th  (33)

N is the number of backscattered electrons collected; E_th is the dead layer plus discriminator; K is the amplifier
noise (keV² per electron at I_ref = 1.6 nA; noise power scales as 1/I at fixed dwell). Fitted per instrument on the
carbide/matrix ratios (short dwell, where shot noise dominates), the parameters are given in
Table XVI.

**TABLE XVI.** Measured carbide/matrix CNR ratios and the BSE-diode parameters of Eq. (33) fitted per
instrument (HCCI dataset<sup>54</sup>).

| Instrument | measured CNR(10)/CNR(5) / CNR(20)/CNR(5) | E_th (keV) | K (keV²) |
|---|---|---|---|
| Thermo Fisher Helios G4 PFIB | 2.30 / 2.29 | 3.35 | 0.0355 |
| Thermo Fisher Helios NanoLab | 2.99 / 4.57 | 2.05 | 44.7 |
| TESCAN VEGA3 | 3.90 / 6.50 | 2.40 | 56.2 |
| Zeiss Gemini (K at fit bound) | 5.53 / 31.16 | 2.95 | 1e+03 |
| All four | 3.47 / 7.22 | 2.05 | 224 |

Two ratios fix two parameters, so these are calibrations. The checks: (i) **split-half** — fit on the Nital fields
and predict the Vilella fields: 3.56 / 6.95 predicted vs
3.25 / 7.61 measured; the reverse: 3.25 / 7.55
vs 3.57 / 6.87; (ii) the fitted E_th of 2–3.4 keV is in the range expected for
commercial diodes, which are inefficient below a few keV.<sup>56,57</sup> Secondary carbides were not used in the fit:
measured 4.31 / 7.06, predicted 3.45 / 7.15 with the average profile. They are sub-µm and partly lose
contrast to the interaction volume at 20 kV, which this pair-wise model does not include.

**What changed in the code.** `detection.bse_energy_response` (Eq. 33) multiplies the detected BSE count in the
planner's C·√N; the simulated images use DQE(E₀) = 0.20 × response(E₀)/response(10 kV), which keeps the earlier
10 kV Helios calibration (Sec. III F). The plan page has a selector for the measured profile (default: Helios G4, the
user's instrument family). Below about 0.5 of ideal response the planner warns that a higher kV gives a cleaner
Z-contrast image. The effect on the recommendation for this alloy (500 nm carbides, BSE + ETD) is given in Table XVII.

**TABLE XVII.** Planner recommendation for the HCCI sample under each BSE-detector profile, with the
operator rule and with TOPSIS selection.

| BSE profile | operator rule | TOPSIS |
|---|---|---|
| Ideal diode (old) | 15 kV, 3.2 nA | 7 kV, 3.2 nA |
| Helios G4 PFIB (default) | 15 kV, 3.2 nA | 7 kV, 3.2 nA |
| Average of four SEMs | 15 kV, 6.4 nA | 10 kV, 6.4 nA |

The operator rule already preferred 15 kV for composition, so it does not change; what changes is that the planner
now *predicts* the poor 5 kV BSE images seen on every instrument, the TOPSIS choice moves up in kV on noisier
detectors, and simulated BSE images at 5 kV are as noisy as the real ones.

**Limits.** One alloy family; the beam current of the Zeiss and VEGA rows (62–80 µA in the metadata) is not a probe
current, so their K is referred to 1.6 nA; the pixel-pair σ includes fine microstructure, so CNR saturates at long
dwell (high-dwell ratios are lower and were not used for the fit); IDs 10, 20 and 30 had no image. The images and
masks are not in the repository (size); the per-image phase statistics and metadata are
(`validation/data/kv_dataset_phase_stats.json`, `kv_dataset_metadata.csv`), so the analysis and Fig. 16 rerun without
them.

![FIG. 16](docs/figures/fig12_kv_dataset.png)
**FIG. 16.** Beam-energy dependence of carbide/matrix contrast in the HCCI dataset.<sup>54</sup> (a) BSE: CNR(E₀)/CNR(5 kV),
median and interquartile range of matched fields for each instrument, with the fitted diode response, Eq. (33),
and the earlier ideal-diode model (dashed). (b) SE and InLens detectors against the unchanged SE model. (c) Share of
matched fields in which 5, 10 or 20 kV gives the highest carbide/matrix CNR, for each detector type.

**How much error remains, and how much training data it needs** (`validation/kv_learning_curve.py`, Fig. 17).
Error is the factor by which a prediction of CNR(10 kV)/CNR(5 kV) or CNR(20 kV)/CNR(5 kV) is off for one field
(symmetric: 2× too high and 2× too low both count as 2×). Before training (ideal diode) the BSE model is off by
6.0×. Trained per instrument on n random fields and tested on that instrument's other fields (300 splits), the
error falls to 1.9× by n ≈ 3–5 and then stays flat; the training error is 1.6×. The floor – the best any single
number per instrument could do, i.e. the field-to-field scatter between magnifications, samples and etchants – is
1.7×, so the model is close to it. One model for all four SEMs stays at 2.3×: the instruments' BSE detectors
really differ. Leave-one-field-out: Helios G4 1.7×, NanoLab 1.6×, VEGA3 1.7×, Zeiss 2.7× (its 5 kV BSE images
are nearly pure noise, so the ratios scatter widely); the untrained SE and InLens models: 1.4× and 1.7×.

![FIG. 17](docs/figures/fig13_kv_model_error.png)
**FIG. 17.** Error of the BSE energy-response model, as the factor by which a predicted CNR ratio is off for one
field. (a) Median error on held-out fields vs. number of training fields per instrument (band: interquartile range
over 300 random splits), with the training error, one model for all four SEMs, the untrained ideal-diode error and the
field-to-field floor. (b) Leave-one-field-out prediction vs. measurement of CNR(20 kV)/CNR(5 kV). (c) Per-field
leave-one-out error for each instrument and for the untrained SE and InLens models. Data as in Fig. 16.

### I. Focus and stigmator physics from 1,260 real defocused images (`semtwin/focus.py`, `validation/deepfocus_calibration.py`)

**Data.** The DeepFocus training set of Schubert *et al.*<sup>58</sup> has 17 locations of heavy-metal-stained brain tissue. They were imaged on a
Zeiss Merlin at 1.5 kV and 1.5 nA, with the In-lens SE detector, 4.5 mm WD and 10 nm pixels (2048 × 1536, 8-bit).
At each location an expert first set the best focus and stigmators. Ten deliberately wrong states were then
recorded, with defocus up to ±20 µm and stigmators up to ±5 units. Each wrong state was imaged again at
working distance ±0.5, 1, 2, 5 and 10 µm. We used 1,260 of the 1,870 images: all steps for location 0, and
the ±2, 5 and 10 µm steps plus the reference images for the other 16. The ±0.5 and ±1 µm steps change the blur
too little to measure well (Fig. 18d), so they were not copied for the other locations.

**Method.** Two images of the same area taken at focus z ± δ/2 differ only in their probe. Dividing their
angle-binned power spectra cancels the specimen and leaves the change of blur in each direction θ:

$$\sigma_+^2(\theta)-\sigma_-^2(\theta)=\tfrac{\alpha^2}{4}\,\delta\,\big[\,2(z+z_0)+a_x\cos2\theta+a_y\sin2\theta\,\big],\qquad \vec a=G\,(\vec s-\vec s_{best})+\vec b \tag{34}$$

Eq. (34) is the covariance of the geometric astigmatic probe already used on the Stigmator page (Sec. I I; Reimer<sup>2</sup>). It is linear in the unknowns, so one image pair gives z and the stigmator offset in closed form. This is the
same two-image idea as MAPFoSt<sup>59</sup> and DeepFocus,<sup>58</sup> without an iterative fit or a neural network. Eq. (34) is fitted
to 1,584 image pairs by weighted least squares. It is then tested leave-one-location-out: every location is predicted by
a model fitted without it. A ridge regression on the same blur features then corrects what the Gaussian
approximation misses ("physics + ridge"; NumPy only, coefficients stored with the calibration). For comparison,
gradient boosting is trained on the raw blur features without the physics ("ML only").

**Fitted parameters** (all 17 locations): convergence semi-angle **α = 10.2 mrad**. One stigmator unit is
**13.3 µm** of astigmatic focus difference, and the stigmator axes are rotated **−13°** from the scan axes. G is
nearly a pure rotation: its singular values are 13.6 and 13.0 µm, as expected for an octupole stigmator. The
expert's best focus lies z₀ = 0.6 µm from the model's sharpest probe.

**TABLE XVIII.** Defocus and stigmator errors on held-out DeepFocus training locations
(leave-one-location-out, one ±5 µm image pair per state), for no correction, the physics model of Eq. (34), the
physics model with a ridge correction, and a learner without the physics.

| Held-out locations, one ±5 µm pair (n = 170) | defocus error, median / 90th pct | stigmator error, median / 90th pct |
|---|---|---|
| No correction (distance from best setting) | 9.8 µm | 3.9 units |
| Physics only (Eq. 34) | 1.4 / 7.2 µm | 0.46 / 1.40 units |
| Physics + ridge correction | 1.4 / 6.4 µm | 0.44 / 1.25 units |
| ML only, no physics | 2.8 / 10.3 µm | 0.80 / 3.69 units |

The physics carries the result: without it, the same learner does twice as badly on unseen locations. The large
errors come from strong astigmatism. With the stigmators less than 4 units off, the median errors are 0.6–1.0 µm
and 0.2–0.3 units. Beyond 4 units they are 3 µm and 0.6–1.0 units, because the line foci are then over 50 µm
apart and the low-frequency Gaussian approximation fails. The sign of the defocus is wrong in 2–3 % of pairs
with |z| > 3 µm. A first correction usually brings the beam into the accurate range, so a second pair should
converge. This matches the paper's report that DeepFocus converges in about three iterations, but we did not test it
here, because the dataset has no images taken after a correction. On the Stigmator page the calibrated model now
drives a **focus assistant**: upload two images taken at WD ± δ/2 (or try a simulated pair) and it returns
the working-distance and stigmator changes. The α, stigmator scale and axis angle belong to this Merlin at 1.5 kV.
On another microscope the defocus reading is approximate and the stigmator units differ.

![FIG. 18](docs/figures/fig14_deepfocus_calibration.png)
**FIG. 18.** Focus and stigmator physics calibrated on the DeepFocus training images of Schubert *et al.*<sup>58</sup> (Zeiss
Merlin, 1.5 kV, In-lens SE, 17 locations). (a) Defocus read from the round part of the blur change, Eq. (34), vs.
true defocus for ±2, ±5 and ±10 µm pairs; line: model with α = 10.2 mrad. (b) Astigmatism measured from the
directional blur vs. that predicted from the stigmator offset (13.3 µm per unit, axes at −13°). (c) Defocus
predicted for held-out locations from one ±5 µm pair, physics only and with the ridge correction. (d) Median
defocus error vs. step of the image pair, compared with no correction and with a learner without the physics.

### J. External validation on 23 new locations (`validation/deepfocus_external_validation.py`)

**Data.** The DeepFocus validation set (`train_valid`)<sup>58</sup> comes from the same Merlin and protocol but holds
23 locations that the calibration never saw. Each has 10 wrong states with defocus up to ±20 µm and both
stigmators within ±0.5 units. We used all 230 states, each imaged at WD ± 5 µm (460 images). The model of
Sec. III I was **frozen**: α, z₀, G, b and the ridge coefficients were loaded from
`semtwin/data/deepfocus_calibration.json` and nothing was refitted or tuned.

**TABLE XIX.** Errors of the frozen model on the 23 DeepFocus validation locations<sup>58</sup> (one ±5 µm
pair per state; nothing refitted).

| Validation locations, one ±5 µm pair (n = 230) | defocus error, median / 90th pct | stigmator error, median / 90th pct |
|---|---|---|
| No correction (distance from best setting) | 11.0 µm | 0.38 units |
| Physics only (Eq. 34) | **0.94** / 3.9 µm | **0.22** / 0.80 units |
| Physics + ridge correction | 1.00 / 3.3 µm | 0.21 / 0.84 units |

Every pair gave a valid inversion. The defocus scale holds: the fitted slope of predicted against true defocus is
1.05, so the α found on the training locations carries over. 96 % of states are read to within 5 µm, and the sign
of the defocus was never wrong for |z| > 3 µm. As in training, the error grows with defocus (Fig. 19c): 0.5 µm below
10 µm, 1.5 µm at 10–15 µm and 3 µm at 15–20 µm. There the blur difference saturates and the model reads slightly low
(median bias −0.6 µm). Per location the median error ranges from 0.3 to 2.7 µm (Fig. 19d).

The defocus error is lower than in Sec. III I (1.4 µm) because astigmatism is weak here. This is the regime in which
Sec. III I already found 0.6–1.0 µm. The stigmator test is the harder one. The offsets (≤ 0.5 units, ≤ 7 µm of
astigmatism) are smaller than any in the training set (0.5–6.8 units), so they sit near the model's resolution
floor. The model cuts the median stigmator error from 0.38 to 0.22 units and improves 66 % of states. It is not
accurate enough to trim the last few tenths of a unit from a single pair. The ridge correction, which was fitted on
the strongly astigmatic training states, adds nothing here. The physics-only model is therefore what the focus
assistant uses by default (the ridge correction is an opt-in checkbox). The assistant also states the expected
error of each reading, looked up from these results by |defocus| and by astigmatism. It says to leave the
stigmators when the reading is below about 0.3 units, and to take a second pair beyond 15 µm of defocus or
4 units of astigmatism.

![FIG. 19](docs/figures/fig15_deepfocus_external_validation.png)
**FIG. 19.** The frozen model applied to the 23 locations of the DeepFocus validation set<sup>58</sup> (no refitting; one ±5 µm
pair per state). (a) Predicted vs. true defocus (median error 0.94 µm, slope 1.05). (b) Predicted vs. true
stigmator offsets, all within ±0.5 units. (c) Median defocus error by |defocus| for the new locations and for the
held-out training locations of Sec. III I. (d) Median defocus error per validation location; dashed: no correction.

### K. Blind test on the DeepFocus test folder (`validation/deepfocus_test_set.py`)

**Data.** The DeepFocus `test` folder<sup>58</sup> has no summary file, so the ground truth was read from the file names.
We checked the naming against the training CSVs: `def` is the defocus in nm and `astx/asty` are the stigmator
offsets in thousandths of a unit. The images are 2048 × 1536 at 10 nm, the same format as the 17 training
locations, so nothing is rescaled and nothing is refitted. The copy we received was incomplete. Only location 4
(neural tissue) is complete: 10 wrong states, each imaged at ±0.5 to ±10 µm. Locations 0–2 and the tin-on-carbon
specimen hold 1–8 scattered images each, and none of those form a symmetric pair. The test therefore covers
**one new location and 30 pairs** (±2, ±5 and ±10 µm). Unlike the validation set, it has strong aberrations:
6 of the 10 states are 15–20 µm out of focus, and the stigmator offsets are 1.1–5.1 units.

**TABLE XX.** Median defocus error / median stigmator error (u = stigmator units) on DeepFocus test
location 4<sup>58</sup> for three focus steps, compared with held-out training locations at ±5 µm.

| Location 4, n = 10 per step | ±2 µm | ±5 µm | ±10 µm | Training, left out (±5 µm) |
|---|---|---|---|---|
| No correction | 15.7 µm / 3.14 u | 15.7 µm / 3.14 u | 15.7 µm / 3.14 u | 10.1 µm / 3.86 u |
| Physics only | 5.7 µm / 0.99 u | 4.3 µm / 0.55 u | **1.65 µm / 0.50 u** | 1.36 µm / 0.46 u |
| Physics + ridge | 2.2 µm / 0.76 u | **1.8 µm / 0.41 u** | 1.32 µm / 0.55 u | 1.38 µm / 0.44 u |


Every pair gave a valid inversion. The stigmator readings hold up: 0.4–0.55 units at ±5 and ±10 µm, the same as
on the training locations, even though the offsets reach 5 units. Defocus is the weaker part. With the default
±5 µm pair and the physics model, this location reads about 19 % high (slope 1.19). That costs about 5 µm when the
sample starts 15–20 µm out of focus (training: 2.6 µm), though only 1.7 µm closer in. Two things recover it:
* **A larger focus step.** A ±10 µm pair brings the error to 1.65 µm, the same as training. The blur difference
  saturates less when the step is a sizeable fraction of the defocus.
* **The ridge correction.** It brings ±5 µm to 1.8 µm. It was fitted on strongly astigmatic training states, and
  this location is strongly astigmatic, unlike the validation set where it added nothing (Sec. III J).

**The dominant uncertainty is the location, not the model.** Each location has its own defocus scale, which
we measured from its ±5 µm pairs (Fig. 20c). Across the 40 training and validation locations it runs from
0.60 to 1.19 (s.d. 0.16), and the test location sits at the top of that range. A ±15 % scale error is small near
focus but becomes several µm at 20 µm. The practical rule is the one the focus assistant already gives: beyond
15 µm, correct and take a second pair, ideally with a larger step. This is one location with 10 states, so it
confirms the pattern but cannot give a precise error rate. The focus assistant now acts on both findings. Beyond
12 µm of defocus it suggests a ±10 µm pair for the next step. When a pair shows ≥ 1 stigmator unit of
astigmatism it suggests the ridge correction, quoting the test-location numbers. Testing a different specimen (tin on carbon) needs the
complete test folder.

![FIG. 20](docs/figures/fig16_deepfocus_test_set.png)
**FIG. 20.** Blind test on the DeepFocus test folder<sup>58</sup> (location 4, neural tissue; no refitting). (a) Predicted vs.
true defocus for ±2, ±5 and ±10 µm pairs; far from focus this location reads ~19 % high. (b) Median defocus error
vs. focus step for training and test locations, physics only and with the ridge correction. (c) Distribution of the
defocus scale (fitted slope, ±5 µm pair) over the 17 training and 23 validation locations; black line: the test
location.

### L. EDS planner vs. the NIST 5 kV archive (`validation/nist_5kev_eds.py`)

The NIST data publication of Newbury and Ritchie<sup>60</sup> (*Data to accompany "Low Electron Beam Energy X-ray
Microanalysis: The Adventure Continues!"*) holds spectra measured at E₀ = 5 kV of 75 materials and their standards on three SDDs: a
JEOL 8500F with a Bruker QUAD, a TESCAN with an EDAX and a TESCAN with a PulseTor. It also holds DTSA-II results with
uncertainty budgets. From the archive, 103 standard and unknown spectra (one per replicate family), 77 result
workbooks and the summary of 179 element results were read. Derived tables are in `validation/data/nist_5kev_*.csv`,
so the script runs without the archive. Nothing was fitted to the unknowns. Quantification in the archive used
DTSA-II.<sup>61</sup> Table XXI compares the planner with the archive.

**TABLE XXI.** SEM-Twin's EDS planner vs. quantities measured in the NIST 5 kV archive<sup>60</sup> (three
SDDs, 75 materials, 179 element results).

| Quantity | Measured (NIST archive) | SEM-Twin |
|---|---|---|
| Mg, Al, Si K rate in elements and oxides, one solid angle per SDD | 19 lines: measured/predicted 0.91–1.16 | MC generation |
| k-ratio Al₂O₃/Al (Al K) | 0.497 (JEOL) | 0.506 |
| k-ratio SiO₂/Si (Si K) | 0.434 (JEOL), 0.457 (PulseTor) | 0.448 |
| Effective solid angle | 0.011 sr (JEOL), 0.043 sr (both TESCAN) | default 0.019 sr (30 mm² at 40 mm) |
| Detected/generated, soft lines vs 1–2 keV lines | B K 0.10–0.14, C K 0.33–0.72, O K 0.45–0.69 | 0.12 / 0.51 / 0.53 (was 0.1 for all) |
| Total counts / sum of peaks (K-line standards) | 1.18–2.18, median 1.66 | CONTINUUM_FACTOR 2 |
| SDD process time τ from dead fraction | 0.52 µs (fast), 1.6–2.1 µs (130 kHz, slow), 5.8 µs (TESCAN) | 2 µs |
| Normalized-fraction error, all / < 0.4 keV | median 1.3 / 3.5 %, 95 % ≤ 4.4 / 7.5 % | quoted per line in the EDS plan |
| DTSA-II stated σ (counting) covering the error at 2σ | 66 %; with 1.5 % added in quadrature 94 % | σ_count ⊕ 1.5 % |

The Monte Carlo X-ray generation passes. One effective solid angle per detector reproduces every 1.2–1.8 keV K line
within −9/+16 %, in pure elements and in their oxides, and the compound/element k-ratios agree to 2–4 %. That is the
matrix effect on generation the planner relies on. The absolute solid angle is not universal. The effective values
differ 4× between the instruments and do not follow the nominal values in the DTSA-II detector files (0.008, 0.004,
0.10 sr), which standards-based quantification never needs. So the planner's absolute rates are good to about a
factor of 2 for a typical SDD; one standard measured on your own instrument fixes them. The soft-line finding changed
the code. C K and O K reach the detector at about half the efficiency of a 1–2 keV line, not 10 %, so the old rule
overstated their live times about 5×; B K is at 12 %. CONTINUUM_FACTOR = 2 and τ = 2 µs sit inside the measured
ranges. The process time depends on the pulse-processor setting (0.5–6 µs), which is the operator's choice. Accuracy is
the uncertainty-quantification result. The median error of the normalized mass fraction is 1.3 % and the 95th
percentile 4.4 %; the median is the same on all three detectors (1.3 %), and lines below 0.4 keV are 3× worse. Unnormalized results are
looser: raw totals run from 0.80 to 1.19 (beam-current drift, contamination), and the raw error median is 2.9 %. DTSA-II's
stated uncertainty (median 0.85 %) is counting statistics only and covers just 66 % of the results at 2σ. The
replicate scatter agrees with it, so the missing part is systematic: adding 1.5 % in quadrature covers 94 %. The EDS
plan now quotes the expected error for each line and recommends σ_count ⊕ 1.5 % as the 95 % interval. The seven
Al3Ni spectra carry a title header naming a different spectrum, shifted by one replicate (Al3Ni_2 → "Al3Ni_1", …,
Al3Ni_1 → "Al3Ni2_7, 6 kV" although its beam energy field reads 5 kV); results here are keyed on the file name and the
DTSA-II workbooks, not on that header. These findings are now in the app's EDS plan: measured soft-line efficiencies, an
expected-error column, the 1.5 % systematic term, a low-voltage (5 kV, L/M-line) mode built on the measured pure-element
yields, a pulse-processor choice, and an optional one-standard rate calibration (Sec. I K).

![FIG. 21](docs/figures/fig18_nist_5kev_eds.png)
**FIG. 21.** EDS planner vs. the NIST 5 kV archive<sup>60</sup> (three SDDs, 75 materials). (a) Measured net peak rate vs.
MC-generated rate × one effective solid angle per detector; 1.2–1.8 keV K lines agree to 0.91–1.16 and soft lines
fall below. (b) Detected/generated efficiency of B, C and O K relative to Mg–Si K: old fixed factor 0.1 (dashed)
and the measured curve now used (solid). (c) Error of the DTSA-II normalized mass fractions vs. line energy (179
results; bars: medians of energy bands). (d) Share of results covered by DTSA-II's stated σ when a systematic term
is added in quadrature; 1.5 % brings the 2σ coverage to 94 %.

### M. A real EDS map: NIST platinum-group-mineral ore (`validation/nist_pgm_map.py`)

The NIST data set *SEM/EDS hyperspectral data set from platinum group mineral ore embedded in epoxy*<sup>62</sup> is a 512 × 512 × 2,048-channel spectrum image. It was taken at 20 kV and 1.0 nA with
4 SDDs over 1.3 h, a stated 71 ms live time per pixel summed over the detectors, 2.1 × 10⁸ counts in all. It comes with
14 standards measured at 20 kV on the TESCAN PulseTor SDD, the same detector (by its hash) as one of the three SDDs of
Sec. III L. The cube (1 GB) is not in the repository; the derived spectra, maps (2×2-binned) and tables are, so the
script runs without it. The analysis treats the sample as an unknown. It makes net-count maps of 35 candidate lines,
segments them with PCA + k-means, and quantifies each phase against the standards, first-order and without ZAF.

**TABLE XXII.** Phases found in the NIST platinum-group-mineral spectrum image<sup>62</sup> by PCA +
k-means, with first-order standards-based compositions (no ZAF) and the mineral identification.

| Phase (area) | First-order result (atoms per 4 O) | Mineral |
|---|---|---|
| Mg–Fe silicate (4.6 %) | Mg 0.64, Fe 0.22, Ca 0.10, Si 0.99: (Mg+Fe+Ca)/Si = 0.97 | orthopyroxene (bronzite, Mg# 0.74) |
| Ca–Al silicate (1.8 %) | Ca 0.67, Na 0.14, Al 1.02, Si 1.25 | calcic plagioclase (An ≈ 83) |
| Cr–Fe oxide (7.3 %) | Cr 0.87, Al 0.23, Fe 0.55, Mg 0.12 | chromite (Cr# 0.79) |
| C, O, Cl (49.5 %) | C 91, O 8, Cl 1.3 wt % | epoxy |
| C only (27.1 %) | C 99 wt % | carbon particles in the mount |
| Mixed pixels at chromite rims (5.7 %) | Cr, Fe, C; Ti-rich spots with Ti/Fe ≈ 0.8 | chromite/epoxy edges + an Fe–Ti oxide (ilmenite) |
| Pt + S + Ni, 1 pixel | Pt Mα 46, Pt Lα 15, S 80, Ni 13 net counts | Pt–(Ni) sulfide (cooperite/braggite); ≈6 % of the pixel |

Orthopyroxene + calcic plagioclase + chromite is a chromitite assemblage of the kind that hosts platinum-group
minerals. The Pt grain is the only pixel where Pt L and Pt M are both significant (Poisson p < 10⁻⁷; 0.03 false
expected); S-only pixels (38, in 24 clusters) mark small Fe–Ni sulfides.

What the map says about the planner is summarized in Table XXIII.

**TABLE XXIII.** Tests of the EDS planner against the 20 kV spectrum image and its standards.

| Test | Result | Planner |
|---|---|---|
| Pure Mg, Al, Si, Ti, Cr, Fe, Ni K lines at 20 kV, one solid angle | 0.97–1.18 of MC | MC generation holds at 20 kV and Z 12–28 |
| Same detector's effective solid angle at 5 and 20 kV | 0.043 / 0.032 sr | 25 % lower at 20 kV (deeper generation → absorption, or a different session) |
| C K, O K (MgO) at 20 kV, relative to hard lines | 0.15, 0.22 (were 0.33, 0.69 at 5 kV) | **now E₀-dependent** (0.22, 0.17) |
| Mg K in MgO, Na K in NaCl at 20 kV | 0.77, 0.60 of MC | not modelled (absorption of 1–2 keV lines in oxides/halides at high kV) |
| Net counts per pixel in opx, plagioclase, chromite (lines > 1 keV) | 0.72–1.31 of MC after one overall scale | MC × composition predicts phase intensities |
| Overall scale map / standards | 2.19 | the map's stated live time or current is ~2× off the standards' |
| Pixel-to-pixel noise in epoxy, chromite (neighbour differences) | variance/mean 1.1–1.2 | Poisson, as the planner assumes |
| Same in orthopyroxene, plagioclase | 2.0 / 5.3; rel. s.d. stays 6 % / 18 % after 2×2 binning | real texture: binning beyond 2×2 does not help |
| Pt detection limit per pixel (Mα / Lα) | 1.3–1.7 / 4.5–5.4 wt % | planner 1.7–2.1 / 5.1–6.4 (+15–30 %, conservative) |
| Chromite edge in the Cr map | 20–80 % zone 0.68 px | ≈ a sharp edge sampled by pixels (0.54 px) + σ ≲ 0.3 px: X-ray range is sub-pixel |

Two changes went into the code: the soft-line efficiency now depends on E₀, and heavy elements without a K line use
measured L/M yields (Pt). A third addition, the detection limit per line for a spot and a map pixel, came straight out
of the Pt search. Single map pixels are Poisson-limited, but in real minerals texture, not counts, sets the
precision; the planner's 25 counts/pixel is enough to tell these phases apart, and more dwell is worth it only for
trace elements (Pt needs ≥ 2 wt % in a pixel at this dose). Limits: no pixel size is stored with the data, so spatial
resolution is only bounded (X-ray range < pixel); compositions are first-order (no ZAF), good for mineral
identification, not for formula-grade analysis; the ~2× intensity scale between map and standards is unexplained by
the metadata.

![FIG. 22](docs/figures/fig19_nist_pgm_map.png)
**FIG. 22.** EDS planner vs. a real spectrum image: NIST platinum-group-mineral ore<sup>62</sup> (20 kV, 1 nA, 512 × 512
pixels, 71 ms live time per pixel). (a) Element map: Cr K red (chromite), Si + Mg K green (orthopyroxene), Ca K blue
(plagioclase), C K grey (epoxy and carbon); circle: the single Pt–S grain. (b) Standards at 20 kV vs. MC-generated
rate × one solid angle: K lines of Mg–Ni within 0.96–1.18; absorbed lines below. (c) Net counts per pixel in the
three minerals vs. MC prediction × one overall scale (2.19). (d) Pixel-to-pixel relative standard deviation vs.
counts per binned pixel; dotted: Poisson.

---

## IV. DISCUSSION: LIMITATIONS AND FUTURE IMPROVEMENTS

The validation in Sec. III separates what SEM-Twin predicts from first principles (MC generation of BSE and X-rays,
probe size, counting statistics, k-ratios) from what it had to calibrate on measurements (detector efficiency and
energy response, SE yield of insulators, soft-line X-ray efficiency, astigmatism scale). The limitations below follow
the same split.

### A. Limitations of the physical models

1. **Elastic scattering.** Screened-Rutherford cross sections over-predict η by ~7–19 % for Z > 30, worst at low E₀
   (Table IX). Tabulated Mott cross sections such as ELSEPA<sup>63</sup> are the standard remedy.
2. **Energy loss.** Continuous slowing down neglects discrete losses and straggling; results below ~2 keV are
   qualitative, and for Au at 5 keV the choice of stopping-power law dominates the uncertainty (Table X).
3. **Secondary electrons.** The SE yield is semi-empirical [Eq. (10)] with fitted λ, ε and β, scaled for elements to
   the Lin–Joy trend<sup>15</sup> (Sec. I C). It gives δ_m ≈ 1–2 for metals (Lec 14) but only ≈ 1.8–2.2 for insulators,
   below the 3–30 quoted in Lec 14; E₂ ≈ 3 keV agrees with measured oxides (2–4 keV) rather than the lecture's
   1–2 keV. The insulator SE factor 1.6 was fitted before the Lin–Joy scaling lowered carbon's δ and should be
   re-fitted on new Helios images. SE *contrast mechanisms* (tilt law, SE2) are captured; absolute SE signal is
   order-of-magnitude only.
4. **X-ray emission.** The MC gives *generated* intensities. The EDS planner corrects soft lines (< 1 keV) with
   efficiencies measured at 5 and 20 kV (Secs. III L and III M), but there is no absorption (ZAF or φ(ρz)) correction for
   1–2 keV lines, which the 20 kV standards show is needed in oxides and halides (Mg K in MgO 0.77, Na K in NaCl 0.60
   of the MC), no secondary fluorescence, and no Cliff–Lorimer thin-film k-factors.<sup>64</sup> A full correction needs
   tabulated mass-absorption coefficients.<sup>65</sup> Absolute rates depend on the detector's effective solid
   angle, which differs 4× between instruments; one standard fixes it. The ~2× intensity scale between the NIST map
   and its standards is not explained by the metadata.
5. **Sample physics not modeled.** Charging (only flagged), contamination, beam damage and crystallographic
   (channeling) contrast.
6. **Inversion.** The thin-film inversion is validated on synthetic data generated by the same physics. It tests
   identifiability and uncertainty propagation, not the physics itself; a real film of known thickness is the next
   step.

### B. Limitations of the implementation

Pure NumPy (~1 s per 2000 electrons in Au at 20 kV). The thin-film grid of tab ④ is fixed to Ni–Al on Si and fits
one film on a substrate (rebuild for other systems with `semtwin.build_grid`); for a multilayer it describes the top
layer only. Detector collection efficiencies other than the calibrated CBS, ETD and BSE-diode responses are
representative assumptions. The image calibration comes from one instrument family (Helios), two detectors and two
materials, and the BSE energy response from one alloy family.

### C. Limitations of the focus assistant

It is calibrated on one microscope, one beam energy and one stained-tissue specimen. The Gaussian low-frequency
approximation of Eq. (34) fails beyond ~4 stigmator units (54 µm astigmatism), and the iteration has not been tested
on a live microscope. On new locations (Sec. III J) it resolves stigmator offsets only to ~0.2 units from one pair,
so the final stigmation still needs a second pair or a manual touch-up. The defocus scale varies by ±15 % between
locations (Sec. III K), so beyond 15 µm of defocus a single reading can be off by several µm.

### D. Competing techniques and tools

SEM-Twin plans and interprets SEM imaging and EDS; Table XXIV lists experimental techniques that answer some of
the same questions, and Table XXV the simulation tools it can be compared with.

**TABLE XXIV.** Experimental techniques that compete with or complement SEM imaging and EDS.

| Technique | Gives that SEM-BSE cannot | Cannot give |
|---|---|---|
| EDS/WDS | element identity, quantitative composition (~0.1–1 wt %; WDS better energy resolution) | nm-scale lateral resolution in bulk (X-ray range ~µm) |
| EBSD | crystal orientation, phase by structure | composition of phases with the same structure |
| XRR / ellipsometry | film thickness to < 1 nm over a large area | lateral mapping |
| TEM/STEM-EDS and EELS | atomic-resolution imaging and chemistry | non-destructive, large-area, fast analysis |
| AFM | true 3-D topography | composition |

**TABLE XXV.** Simulation and analysis software that overlaps with SEM-Twin.

| Tool | What it does better | What SEM-Twin adds |
|---|---|---|
| CASINO<sup>24</sup> | MC with Mott cross sections, arbitrary 3-D geometries, SE and X-ray images | acquisition planning from a goal, detector and noise models calibrated on real images |
| PENELOPE<sup>66</sup> | detailed electron–photon transport (discrete losses, bremsstrahlung, fluorescence) | speed, interactive use, imaging statistics |
| NIST DTSA-II<sup>61</sup> | full EDS spectrum simulation and standards-based quantification with ZAF/φ(ρz) | the imaging side, a combined imaging + EDS plan, detection limits per map pixel |
| DeepFocus<sup>58</sup> / MAPFoSt<sup>59</sup> | focus and stigmation by a trained network or a Bayesian fit, tested on a live microscope | a closed-form physical model with stated parameters and error per reading |

### E. Future improvements

Mott (ELSEPA) cross sections; SE cascade transport; a φ(ρz) absorption correction for quantitative EDS and for
1–2 keV lines at high kV; validation of the inversion on a sputtered film of known thickness (profilometry, XRR);
EBSD orientation contrast; multi-detector analysis of the full HCCI release (777 registered images and masks);
testing the focus assistant on a live microscope.

---

## ACKNOWLEDGMENTS

This work was done as the term project of USC MASC 534 (Materials Characterization, Fall 2026, instructor
Dr. Yu-Tsun Shao). We thank the authors who made their data public: D. E. Newbury and N. W. M. Ritchie (NIST 5 kV
spectrum archive) and N. W. M. Ritchie (platinum-group-mineral spectrum image), both U.S. Government works
distributed under the NIST open license; B.-I. Bachmann, M. Stiefel, M. Müller and F. Mücklich (HCCI SEM dataset,
Zenodo); P. J. Schubert, R. Saxena and J. Kornfeld (DeepFocus images); M. Bielicka *et al.* (optimal SEM conditions,
their Table 1); and F. Akbari *et al.* (measured backscatter database). The Helios images were recorded at the USC
Core Center of Excellence in Nano Imaging (CNI). Only derived quantities from these datasets are stored in this
repository; the raw data remain with their authors. The SEM schematic of tab ① and the *SEM-bot* banner are
original drawings made for this project.

### Data availability

The data that support the findings are in `validation/data/` (derived tables, maps and calibrations) and
`docs/validation_results.md`. Raw data are available from the cited sources: Refs. 54, 58, 60
and 62.

### Use of AI tools

Claude (Anthropic) was used to draft code, documentation and validation scripts. The team verified
every implemented equation against the primary references listed under References, checked units and hand-calculated
values (unit tests in `tests/`), and compared outputs against literature fits. _[Team: describe your
own verification here — e.g. who checked which equations against which source.]_

---

## REFERENCES

_Team: before submission, confirm each entry against the original source (journal, volume, first page, year)._

1. J. I. Goldstein, D. E. Newbury, J. R. Michael, N. W. M. Ritchie, J. H. J. Scott, and D. C. Joy, *Scanning Electron Microscopy and X-Ray Microanalysis*, 4th ed. (Springer, New York, 2018). https://doi.org/10.1007/978-1-4939-6676-9
2. L. Reimer, *Scanning Electron Microscopy: Physics of Image Formation and Microanalysis*, 2nd ed. (Springer, Berlin, 1998). https://doi.org/10.1007/978-3-540-38967-5
3. Y.-T. Shao, *MASC 534 Materials Characterization*, lecture notes, Lectures 1–22 (University of Southern California, Los Angeles, CA, Fall 2026).
4. D. C. Joy, *Monte Carlo Modeling for Electron Microscopy and Microanalysis* (Oxford University Press, New York, 1995).
5. D. C. Joy and S. Luo, Scanning **11**, 176 (1989). https://doi.org/10.1002/sca.4950110404
6. M. J. Berger and S. M. Seltzer, in *Studies in Penetration of Charged Particles in Matter*, Nuclear Science Series Report No. 39, NAS-NRC Publication 1133 (National Academy of Sciences, Washington, DC, 1964), p. 205.
7. H. Bethe, Ann. Phys. (Leipzig) **397**, 325 (1930).
8. C. J. Powell, Rev. Mod. Phys. **48**, 33 (1976).
9. W. Bambynek, B. Crasemann, R. W. Fink, H.-U. Freund, H. Mark, C. D. Swift, R. E. Price, and P. V. Rao, Rev. Mod. Phys. **44**, 716 (1972).
10. K. Kanaya and S. Okayama, J. Phys. D: Appl. Phys. **5**, 43 (1972). https://doi.org/10.1088/0022-3727/5/1/308
11. W. Reuter, in *Proceedings of the 6th International Conference on X-Ray Optics and Microanalysis*, edited by G. Shinoda, K. Kohra, and T. Ichinokawa (University of Tokyo Press, Tokyo, 1972), p. 121.
12. H.-J. Hunger and L. Küchler, Phys. Status Solidi A **56**, K45 (1979).
13. F. Arnal, P. Verdier, and P.-D. Vincensini, C. R. Acad. Sci. Paris **268**, 1526 (1969).
14. H. Seiler, J. Appl. Phys. **54**, R1 (1983). https://doi.org/10.1063/1.332840
15. Y. Lin and D. C. Joy, Surf. Interface Anal. **37**, 895 (2005).
16. D. C. Joy, *A Database of Electron–Solid Interactions*, revision 04-02 (University of Tennessee, Knoxville, TN, 2004).
17. C. A. Anderson and M. F. Hasler, in *Proceedings of the 4th International Conference on X-Ray Optics and Microanalysis*, edited by R. Castaing, P. Deschamps, and J. Philibert (Hermann, Paris, 1966), p. 310.
18. J. E. Barth and P. Kruit, Optik **101**, 101 (1996).
19. C. W. Hagen and P. Kruit, J. Vac. Sci. Technol. B **27**, 2654 (2009). https://doi.org/10.1116/1.3237132
20. M. S. Bronsgeest, J. E. Barth, L. W. Swanson, and P. Kruit, J. Vac. Sci. Technol. B **26**, 949 (2008). https://doi.org/10.1116/1.2907780
21. Thermo Fisher Scientific, *Apreo ChemiSEM datasheet* DS0508 (Thermo Fisher Scientific, Hillsboro, OR). https://assets.thermofisher.com/TFS-Assets/MSD/Datasheets/apreo-chemisem-system-ds0508-en.pdf
22. FEI Company, *Inspect S50 product data sheet* (FEI Company, Hillsboro, OR).
23. A. Rose, Adv. Electron. Electron Phys. **1**, 131 (1948).
24. D. Drouin, A. R. Couture, D. Joly, X. Tastet, V. Aimez, and R. Gauvin, Scanning **29**, 92 (2007). https://doi.org/10.1002/sca.20000
25. M. Bielicka, M. Lubecka, A. Wasilewska, U. Klekotka, and B. Kalska-Szostko, Measurement **253**, 117513 (2025).
26. S. Dushman, Phys. Rev. **21**, 623 (1923). https://doi.org/10.1103/PhysRev.21.623
27. R. H. Fowler and L. Nordheim, Proc. R. Soc. London, Ser. A **119**, 173 (1928). https://doi.org/10.1098/rspa.1928.0091
28. D. B. Langmuir, Proc. IRE **25**, 977 (1937).
29. P. W. Hawkes and E. Kasper, *Principles of Electron Optics*, Vol. 1 (Academic Press, London, 1989).
30. W. Glaser, Z. Phys. **117**, 285 (1941). https://doi.org/10.1007/BF01676330
31. D. B. Williams and C. B. Carter, *Transmission Electron Microscopy*, 2nd ed. (Springer, New York, 2009), Sec. 6.6. https://doi.org/10.1007/978-0-387-76501-3
32. University of Melbourne MCFP Learning Centre, *Scanning Electron Microscopy: Stigmatism*. https://eng.unimelb.edu.au/nanomaterials/learning-centre/courses/scanning-electron-microscopy/getting-good-images/stigmatism
33. C. E. Lyman, Microsc. Today **27**(3), 32 (2019). https://doi.org/10.1017/S1551929519000476
34. M. S. Chung and T. E. Everhart, J. Appl. Phys. **45**, 707 (1974). https://doi.org/10.1063/1.1663306
35. G. D. Danilatos, Adv. Electron. Electron Phys. **71**, 109 (1988).
36. H. G. J. Moseley, Philos. Mag. **26**, 1024 (1913).
37. I. Utke, P. Hoffmann, and J. Melngailis, J. Vac. Sci. Technol. B **26**, 1197 (2008).
38. K. Fuchs, Math. Proc. Cambridge Philos. Soc. **34**, 100 (1938).
39. E. H. Sondheimer, Adv. Phys. **1**, 1 (1952).
40. R. Castaing, Ph.D. thesis, University of Paris, 1951.
41. T. E. Everhart and R. F. M. Thornley, J. Sci. Instrum. **37**, 246 (1960). https://doi.org/10.1088/0950-7671/37/7/307
42. D. E. Newbury, "Electron-excited energy dispersive X-ray spectrometry at high speed and at high resolution: silicon drift detectors and microcalorimeters," National Institute of Standards and Technology publication (unpublished).
43. Thermo Fisher Scientific, *Apreo Trinity Detection System*, white paper WP0014 (Thermo Fisher Scientific, Hillsboro, OR). https://assets.thermofisher.com/TFS-Assets/MSD/Reference-Materials/apreo-trinity-detection-system-materials-science-white-paper-wp0014.pdf
44. L. A. Currie, Anal. Chem. **40**, 586 (1968).
45. H. A. Kramers, Philos. Mag. **46**, 836 (1923).
46. F. Akbari, D. Shvydka, and E. I. Parsai, Med. Phys. **50**, 5920 (2023).
47. J. A. Bearden and A. F. Burr, Rev. Mod. Phys. **39**, 125 (1967).
48. H. Niedrig, J. Appl. Phys. **53**, R15 (1982). https://doi.org/10.1063/1.331005
49. J. Immerkær, Comput. Vis. Image Underst. **64**, 300 (1996).
50. SSHADE solid-spectroscopy database, entries for lanthanum phosphate (monazite-(La)) and gadolinium phosphate (monazite-(Gd)). https://www.sshade.eu
51. Rahul V. M., V. Balaji, and S. Narendranath, Results Eng. **18**, 101141 (2023). https://doi.org/10.1016/j.rineng.2023.101141
52. C.-L. Hwang and K. Yoon, *Multiple Attribute Decision Making: Methods and Applications* (Springer, Berlin, 1981).
53. J. Kennedy and R. Eberhart, in *Proceedings of the IEEE International Conference on Neural Networks* (IEEE, Perth, 1995), Vol. 4, p. 1942.
54. B.-I. Bachmann, M. Stiefel, M. Müller, and F. Mücklich, *A Systematically Designed Open-Access SEM Dataset and Robustness Benchmark for Machine Learning-Based Microstructure Segmentation: A High-Chromium Cast Iron Case Study* (Zenodo, 2026), data set, version 1. https://doi.org/10.5281/zenodo.21931379
55. Z. J. Radzimski, Scanning Microsc. **1**(3), 11 (1987).
56. A. Liebel, H. Soltau, R. Eckhardt, *et al.*, Microsc. Microanal. **17**(S2) (2011), abstract only.
57. A. Šakić, L. K. Nanver, G. van Veen, *et al.*, "Solid-state backscattered-electron detector for sub-keV imaging in scanning electron microscopy," TU Delft repository (2011). https://repository.tudelft.nl/record/uuid:70dd658f-eab3-46fb-8485-29b1db43c785
58. P. J. Schubert, R. Saxena, and J. Kornfeld, Nat. Commun. **15**, 948 (2024). https://doi.org/10.1038/s41467-024-45042-3
59. J. Binding, S. Mikula, and W. Denk, Microsc. Microanal. **19**, 38 (2013). https://doi.org/10.1017/S1431927612013852
60. D. E. Newbury and N. W. M. Ritchie, *Data to accompany "Low Electron Beam Energy X-ray Microanalysis: The Adventure Continues!"* (National Institute of Standards and Technology, Gaithersburg, MD, 2023), data set ark:/88434/mds2-2853. https://data.nist.gov/od/id/mds2-2853
61. N. W. M. Ritchie, Microsc. Microanal. **15**, 454 (2009).
62. N. W. M. Ritchie, *SEM/EDS Hyperspectral Data Set from Platinum Group Mineral Ore Embedded in Epoxy* (National Institute of Standards and Technology, Gaithersburg, MD, 2021), data set. https://doi.org/10.18434/mds2-2471
63. F. Salvat, A. Jablonski, and C. J. Powell, Comput. Phys. Commun. **165**, 157 (2005).
64. G. Cliff and G. W. Lorimer, J. Microsc. **103**, 203 (1975).
65. K. F. J. Heinrich, in *Proceedings of the 11th International Congress on X-Ray Optics and Microanalysis*, edited by J. D. Brown and R. H. Packwood (University of Western Ontario, London, Ontario, 1986), p. 67.
66. F. Salvat, *PENELOPE-2018: A Code System for Monte Carlo Simulation of Electron and Photon Transport* (OECD Nuclear Energy Agency, Boulogne-Billancourt, 2019).
