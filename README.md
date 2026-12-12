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

## I. INTRODUCTION

In scanning electron microscopy (SEM), a focused electron beam scans across a specimen one point at a time. Within the
material, electrons change direction through elastic scattering and lose energy through inelastic interactions. Some
escape as backscattered electrons (BSEs), while inelastic interactions can produce secondary electrons (SEs) and
characteristic X-rays. These signals provide information about surface topography, composition, and elemental content.
 
The quality of the resulting image and analytical performance depend on where these signals originate, the size of the
electron probe, and how efficiently the signals are detected. Beam energy influences electron penetration and signal
excitation, while probe current and dwell time determine the number of incident electrons contributing to each
measurement. Together with detector response and counting statistics, these factors affect whether a small feature
can be resolved and distinguished from noise.<sup>1,2</sup> Choosing suitable operating conditions therefore requires
balancing competing effects: a change that improves signal strength may reduce spatial resolution or increase the
electron dose. Although users often develop this judgment through trial and error, understanding the underlying
physics helps them choose conditions suited to the specimen and the measurement goal.
 
To support these decisions, the SEMulator was developed. It is an open-source digital twin implemented as an
interactive Streamlit application. SEMulator combines Monte Carlo (MC) simulations of electron transport with
analytical models and empirical calibration to explore how operating conditions affect SE and BSE imaging, as well as
energy-dispersive X-ray spectroscopy (EDS) of flat, conducting specimens. It estimates interaction volumes and signal
yields, accounts for probe and detector behavior, and predicts SEM images and EDS count rates. It also recommends
starting conditions that users can refine for their material, instrument, and experimental goals. The application
also includes an interactive SEM schematic that allows users to select individual components to learn about their
functions and roles in microscope operation.
 
The models draw on the physical principles covered in the MASC 534 lectures<sup>3</sup> and are evaluated against
published measurements and experimental data. The following subsection presents the governing equations, principal
variables and their units (Table I), and underlying assumptions.

### A. Physical background
 
#### 1. Electron transport and energy loss
 
The model simulates electron transport by tracking individual incident electrons as they change direction and lose
energy while traveling through the specimen. Elastic scattering changes the electron's direction, while inelastic
interactions progressively reduce its energy. Together, these processes determine electron penetration, energy
deposition, and backscattering.<sup>4</sup> A screened Rutherford cross section with a relativistic correction
describes elastic scattering:
 
$$\sigma_{el} = 5.21\times10^{-21}\,\frac{Z^2}{E^2}\,\frac{4\pi}{a_s(1+a_s)}\left(\frac{E+511}{E+1024}\right)^2\ \text{cm}^2,\qquad a_s = 3.4\times10^{-3}\,\frac{Z^{0.67}}{E}. \tag{1}$$
 
Here, $E$ is the electron energy in keV, $Z$ is the atomic number, and $a_s$ is the dimensionless screening parameter.
The cross section represents an effective area associated with the probability of scattering and, based on
Thomas–Fermi screening, $a_s$ approximately accounts for shielding of the nucleus by atomic electrons, which modifies
the electric field experienced by the incident electron, particularly during small-angle scattering.
 
The cross section and atomic number density determine the elastic mean free path. The model samples the distance to
the next elastic event and the deflection angle using:
 
$$\lambda_{mfp} = \Big(\sum_i N_i\,\sigma_{el,i}\Big)^{-1},\qquad N_i = \frac{N_A\,\rho\,w_i}{A_i},$$
 
$$s = -\lambda_{mfp}\ln R_1,\qquad \cos\phi = 1 - \frac{2a_sR_2}{1+a_s-R_2}. \tag{2}$$
 
Here, $N_A$ is Avogadro's constant, $\rho$ is the material density, and $w_i$ and $A_i$ are the mass fraction and molar
mass of element $i$, respectively. With $\rho$ in g/cm³ and $A_i$ in g/mol, $N_i$ is expressed in cm⁻³, and
$\lambda_{mfp}$ and $s$ are expressed in cm.
 
The mean free path is the average distance between elastic scattering events. It decreases as the number density of
scattering centers or the scattering cross section increases. The independent uniform random numbers
$R_1, R_2 \in (0, 1)$ sample scattering distances and deflection angles from their respective probability
distributions. Repeated sampling therefore produces a statistical distribution of electron trajectories.
 
Along each step, the electron also transfers energy to the specimen through inelastic interactions. Their cumulative
effect is represented by the Joy–Luo modified Bethe stopping power:<sup>5,6</sup>
 
$$S(E) \equiv \left|\frac{dE}{ds}\right| = 78\,500\,\frac{\rho}{E}\sum_i \frac{w_i Z_i}{A_i}\ln\!\left[\frac{1.166\,(E + k_iJ_i)}{J_i}\right]\ \text{keV/cm},\qquad k_i = 0.731+0.0688\log_{10}Z_i. \tag{3}$$
 
The mean ionization energy $J_i$ summarizes the electronic excitation response of element $i$ in the stopping-power
calculation. It is estimated as<sup>7</sup>
 
$$J_i = 9.76\,Z_i + 58.5\,Z_i^{-0.19}\ \text{eV}.$$
 
Before evaluation of Eq. (3), $J_i$ is converted to keV so that it has the same units as $E$ and the logarithm has a
dimensionless argument.
 
The Joy–Luo modification improves the behavior of the classical Bethe expression at lower energies, although it
remains approximate. After each step, the simulation updates the electron's position, direction, and energy.
Electrons that leave the specimen through the entrance surface are recorded as backscattered electrons (BSEs).
 
Tracking many incident electrons provides estimates of the interaction volume and the spatial distribution of
deposited energy. The term *single-scattering Monte Carlo* refers to the explicit treatment of individual elastic
scattering events; each electron can undergo many successive events along its trajectory.
 
The simulated penetration is also compared with the Kanaya–Okayama range estimate:<sup>8</sup>
 
$$R_{KO} = \frac{0.0276\,A\,E_0^{1.67}}{Z^{0.89}\,\rho}\ \ \mu\text{m},$$
 
where $E_0$ is the incident energy in keV, $A$ is the molar mass in g/mol, and $\rho$ is the density in g/cm³. This
expression provides an approximate penetration range; it does not directly represent image resolution or the depth of
information for every detected signal.
 
#### 2. Backscattered and secondary electrons
 
Backscattered electrons are incident electrons that scatter sufficiently within the specimen to reverse direction and
exit through the entrance surface. Their yield is commonly described by the backscattered-electron coefficient, which
represents the fraction of incident electrons that are backscattered from the material:
 
$$\eta = \frac{N_{BSE}}{N_{incident}}.$$
 
The empirical BSE coefficient is represented by the Hunger–Küchler fit:<sup>9</sup>
 
$$\eta = C_{HK}\,E_0^{m},\qquad m = 0.1382 - \frac{0.9211}{\sqrt{Z}},$$
 
$$C_{HK} = 0.1904 - 0.2236\ln Z + 0.1292(\ln Z)^2 - 0.01491(\ln Z)^3. \tag{4}$$
 
The incident energy $E_0$ is entered numerically in keV, following the convention of the empirical fit. For compounds,
the model uses the mass-fraction-weighted approximation:
 
$$\eta = \sum_i w_i\,\eta_i.$$
 
Elements with higher atomic numbers generally scatter more electrons through large angles, making them more likely to
escape back through the surface. Under comparable imaging conditions, higher-Z phases therefore tend to appear brighter
in BSE images. This difference in brightness is known as atomic-number contrast, and this can be realized by the
following equation:
 
$$\eta_{compound} = \sum_i w_i\,\eta_i,\qquad \sum_i w_i = 1.$$
 
Here, $w_i$ is the mass fraction of element $i$, and $\eta_i$ is its elemental BSE coefficient at the selected beam
energy. Because the BSE coefficient generally increases with atomic number, differences in BSE intensity can reveal
compositional variations.
 
The secondary-electron (SE) yield follows a semi-empirical model based on Seiler:<sup>10</sup>
 
$$\delta = \frac{1}{2}\,S(E)\,\frac{\ell_{esc}}{\varepsilon}\left(1 - e^{-R_{KO}/\ell_{esc}}\right)F_{tilt}(\theta)\,(1+\beta\eta). \tag{5}$$
 
Here,
 
$$\ell_{esc} = \frac{9\ \text{nm g cm}^{-3}}{\rho},\qquad \varepsilon = 30\ \text{eV},\qquad \beta = 2.$$
 
The escape length $\ell_{esc}$ describes the characteristic distance over which SEs can reach the surface. The
dimensionless factor $F_{tilt}(\theta)$ represents the tilt-dependent correction and introduces topographic contrast.
The $\beta\eta$ term accounts for SE generation associated with the exit of BSEs and contributes to material contrast.
For elemental specimens, the predicted SE yields are scaled to measured values.<sup>11</sup>
 
All quantities in Eq. (5) are evaluated using compatible units. When $S(E)$ is expressed in keV/cm, $\ell_{esc}$ is
converted to cm and $\varepsilon$ to 0.030 keV. The range and escape length in the exponential must also use the same
length units.
 
#### 3. Probe formation and counting statistics
 
In practice, the electron beam cannot be focused to an infinitely small point. Instead, the beam size at the
specimen, referred to as the probe diameter, is limited by the characteristics of the electron source, diffraction,
and lens aberrations. Our developed model, SEMulator, combines these effects to estimate the minimum probe diameter
achievable at a specified accelerating voltage and beam current. The model defines $d_p$ as the probe diameter
containing 50% of the total probe current, also called FW50, which sums the source, diffraction, spherical, and
chromatic aberration terms after Barth and Kruit:<sup>12,13</sup>
 
$$d_p = \sqrt{\Big[d_I^{1.3} + \big(d_A^4 + d_S^4\big)^{1.3/4}\Big]^{2/1.3} + d_C^2}, \tag{6}$$
 
where
 
$$d_I = \frac{1}{\alpha_p}\sqrt{\frac{4I_p}{\pi^2B_rV}},\qquad d_A = \frac{0.54\,\lambda_e}{\alpha_p},\qquad d_S = 0.18\,C_s\,\alpha_p^3,\qquad d_C = 0.34\,C_c\,\frac{\Delta E}{eV}\,\alpha_p.$$
 
These four terms represent different mechanisms that broaden the electron probe. Because each mechanism produces a
different intensity distribution, their contributions are combined using this approximation rather than by directly
adding the individual diameters. This provides a more realistic estimate of the resulting probe size.
 
The source-size contribution, $d_I$, describes the limitation imposed by the finite brightness of the electron source.
It depends on the probe current $I_p$, the reduced source brightness $B_r$, the accelerating voltage $V$, and the
convergence semi-angle $\alpha_p$. The convergence semi-angle is the half-angle of the electron beam cone as it
approaches the specimen. At a fixed voltage and convergence angle, increasing the probe current increases this
contribution to the probe diameter.
 
The diffraction contribution, $d_A$, describes broadening caused by diffraction at the aperture. Even with an ideal
lens system, diffraction prevents the beam from being focused to a perfect point. This contribution depends on the
electron wavelength $\lambda_e$ and decreases as the convergence semi-angle increases. Here, $\lambda_e$ denotes the
electron wavelength, while $\lambda_{mfp}$, introduced earlier, denotes the elastic mean free path.
 
The spherical-aberration contribution, $d_S$, arises because electrons traveling farther from the optical axis are
focused at a different position from those traveling close to the axis. This contribution depends on the
spherical-aberration coefficient $C_s$ and increases with the cube of the convergence semi-angle. Increasing
$\alpha_p$ therefore reduces diffraction broadening while increasing spherical-aberration broadening.
 
The chromatic-aberration contribution, $d_C$, arises because electrons with different energies are focused at
slightly different positions. It depends on the chromatic-aberration coefficient $C_c$, the convergence semi-angle,
and the energy spread $\Delta E$ relative to the beam energy $eV$. For the coefficient of 0.34 used here, $\Delta E$ is
expressed as the full width at half maximum (FWHM) of the energy distribution. This contribution increases as either
the relative energy spread or the convergence semi-angle increases.
 
To determine the minimum probe diameter, the model varies $\alpha_p$ and identifies the minimum of the combined
expression. This optimization balances the decreasing source-size and diffraction contributions against the
increasing spherical- and chromatic-aberration contributions. All diameter contributions are converted to a common
length unit before combination. The ratio $\Delta E/(eV)$ is dimensionless and can be evaluated numerically using
$\Delta E$ in electronvolts and $V$ in volts.
 
A feature with image contrast
 
$$C_{img} = \frac{|S_2 - S_1|}{S_{max}}$$
 
is considered detectable when it satisfies the adopted Rose criterion:<sup>14</sup>
 
$$C_{img}\sqrt{N} \ge 5,$$
 
where $S_1$ and $S_2$ are the compared signal levels, $S_{max}$ is the normalization signal, and $N$ is the number of
detected electrons contributing to the measurement over the feature area.
 
A solid-state BSE detector produces a response that depends on the energy deposited by each electron above a
threshold, with an additional contribution from amplifier noise.<sup>15</sup> The model expresses this response as an
effective number of detected electrons:
 
$$n_{eff} = N\,\frac{E_{dep}^2}{E_{dep}^2 + K\,I_{ref}/I_p},\qquad E_{dep} = 0.69\,E_0 - E_{th}. \tag{7}$$
 
The factor $0.69E_0$ represents the mean BSE energy estimated from the Monte Carlo simulations. The threshold energy
$E_{th}$ and noise parameter $K$ are fitted for each instrument (Sec. III C), and $I_{ref}$ is a reference current.
Both currents use the same units. When energies are expressed in keV, $K$ has units of keV². The effective count
$n_{eff}$ accounts for the reduction in statistical information caused by detector noise and is used in the planner's
signal-to-noise and contrast-to-noise calculations.
 
Together, these models explain the balance between sharpness and noise: a smaller probe helps preserve fine detail,
while enough effective counts allow that detail to be seen clearly.
 
#### 4. X-ray generation and EDS
 
Characteristic X-rays are generated when an incident electron ejects an electron from an inner atomic shell. An
electron from a higher energy level can fill the vacancy, releasing the energy difference as an X-ray photon. These
photon energies are specific to each element, allowing EDS to identify the elements in the specimen.
 
The developed model estimates the probability of K-shell ionizations that are tallied along each electron trajectory
using the cross section<sup>16</sup>
 
$$Q_K = 6.51\times10^{-20}\,\frac{n_s\,b_s\ln U}{U\,E_c^2}\ \text{cm}^2,$$
 
where $U = E/E_c$ is the overvoltage ratio, $E_c$ is the K-shell ionization energy, $n_s = 2$, and $b_s = 0.35$. Both
$E$ and $E_c$ are expressed in keV, consistent with the prefactor's units of cm² keV². Here the parameter $n_s = 2$
represents the two K-shell electrons, while $b_s = 0.35$ is the model's chosen coefficient. The overvoltage $U$
describes how far the electron energy lies above the excitation threshold. For $U \le 1$, K-shell ionization is set to
zero.
 
Now, not every vacancy generates an X-ray photon; some may relax by emitting an Auger electron instead. The model
accounts for this using the approximate fluorescence yield. The adopted fluorescence-yield approximation
is<sup>17</sup>
 
$$\omega_K \approx \frac{Z^4}{Z^4 + 10^6}.$$
 
The above expression represents the probability that a K-shell vacancy relaxes through X-ray emission. It generally
increases with atomic number, so a larger fraction of K-shell vacancies produces X-rays in heavier elements.
 
The geometrical X-ray count-rate estimate and the Currie detection limit<sup>18</sup> are
 
$$R_X = \frac{I_p}{e}\,N_x\,\frac{\Omega}{4\pi},\qquad c_L = \frac{3.29\sqrt{B}}{R_{100}\,t_{live}}. \tag{8}$$
 
Here, $N_x$ is the number of generated photons per incident electron, $\Omega$ is the detector solid angle, $B$ is the
number of continuum counts within the peak window during live time $t_{live}$, and $R_{100}$ is the pure-element count
rate. With $I_p$ in amperes and $t_{live}$ in seconds, the count rates are expressed in s⁻¹.
 
Thus, the model uses the generated X-ray yield to estimate the count rate ($R_X$) reaching the detector. In Eq. (8),
$I_p/e$ gives the number of incident electrons per second, $N_x$ is the number of photons generated per incident
electron, and $\Omega/(4\pi)$ describes the fraction collected by the detector. According to the equation, increasing
the probe current or the detector solid angle increases the expected count rate. But this expression assumes isotropic
emission; hence one should account for X-ray absorption and detector efficiency separately. Furthermore, the model
reports the Currie detection limit ($c_L$), which provides its user with an estimate of the lowest elemental
concentration that can be distinguished from fluctuations in the spectral background. In the Currie expression of
Eq. (8), $B$ is the background count within the peak window during live time $t_{live}$, and $R_{100}$ is the
pure-element count rate measured under the same conditions. A stronger elemental signal makes lower concentrations
detectable, while a larger background makes them harder to distinguish. For a steady background rate, collecting data
for longer lowers the detection limit approximately as $1/\sqrt{t}$. The factor 3.29 reflects the statistical
assumptions used in this approximation.
 
The count-rate expression assumes isotropic emission and includes the geometrical collection fraction. Measured
soft-line efficiency corrections are applied separately. The detection limit $c_L$ is obtained as a concentration
fraction and is multiplied by 100 when reported as a percentage on the corresponding concentration basis.
 
The planner adopts an overvoltage criterion of $U \ge 2$ for the lines included in the analysis. This operating
criterion is distinct from the physical ionization threshold at $U = 1$.
 
#### 5. Variables, units, and assumptions
 
**Table I** lists the principal symbols and units. Distinct notation separates the scattering parameter $a_s$ from the
probe convergence semi-angle $\alpha_p$, and the elastic mean free path $\lambda_{mfp}$ from the electron wavelength
$\lambda_e$. Film thickness, pixel dwell time, and EDS live time are denoted by $t_f$, $\tau$, and $t_{live}$,
respectively.
 
**TABLE I.** Principal symbols and units.
 
| Symbol | Meaning | Units |
|---|---|---|
| $E,\ E_0$ | Electron energy and incident beam energy | keV |
| $J_i$ | Mean ionization energy | keV in Eq. (3) |
| $Z_i,\ A_i$ | Atomic number and molar mass | dimensionless; g/mol |
| $w_i,\ \rho$ | Mass fraction and material density | dimensionless; g/cm³ |
| $N_i,\ \sigma_{el,i}$ | Atomic number density and elastic cross section | cm⁻³; cm² |
| $a_s$ | Screening parameter | dimensionless |
| $\lambda_{mfp},\ s$ | Elastic mean free path and sampled step length | cm |
| $S(E)$ | Stopping-power magnitude | keV/cm |
| $\eta,\ \delta$ | BSE coefficient and SE yield | dimensionless |
| $\ell_{esc},\ R_{KO}$ | SE escape length and penetration-range estimate | nm; µm, converted as required |
| $d_p,\ \lambda_e$ | FW50 probe diameter and electron wavelength | common length unit |
| $\alpha_p,\ \phi,\ \theta$ | Probe convergence, scattering, and specimen tilt angles | rad |
| $B_r$ | Reduced brightness | A m⁻² sr⁻¹ V⁻¹ |
| $C_s,\ C_c$ | Spherical- and chromatic-aberration coefficients | common length unit |
| $I_p,\ \tau$ | Probe current and pixel dwell time | A; s |
| $C_{img},\ N,\ n_{eff}$ | Image contrast, detected count, and effective detected count | dimensionless |
| $E_{th},\ K$ | Detector threshold energy and noise parameter | keV; keV² |
| $t_f,\ x$ | Film thickness and Ni atomic fraction | nm; dimensionless |
| $\Omega,\ \omega_K$ | Detector solid angle and fluorescence yield | sr; dimensionless |
| $R_X,\ R_{100},\ t_{live}$ | X-ray count rates and EDS live time | s⁻¹; s |
| $c_L,\ k$ | Detection limit and X-ray intensity ratio | concentration fraction or %; dimensionless |
 
The models assume flat, amorphous, laterally homogeneous layers and continuous energy loss between elastic scattering
events. A semi-empirical yield model represents SE emission without explicitly accounting for cascade transport.
Samples are assumed to be conducting; charging is flagged but is not simulated. Generated X-ray intensities are
corrected using measured soft-line efficiencies, without an explicit specimen absorption correction. These assumptions
define the scope of the predictions and the limitations discussed in Sec. IV A.
 
#### 6. Relation to MASC 534 lectures
 
Table II maps the course results to the place where SEMulator implements them.
 
**TABLE II.** MASC 534 lecture results and where each is implemented in SEMulator.
 
| Lecture | Course result | Where it lives in SEMulator |
|---|---|---|
| 6 Vacuum systems | gas mean free path; monolayer time ≈ 2.5×10⁻⁶ Torr·s / p | tab ① Vacuum; gas-skirt model |
| 7 Beer's law | $P = 1 - e^{-x/\lambda}$, $\lambda = 1/N\sigma$ | MC free path [Eq. (2)]; beam loss in gas |
| 8 RBS / two-body kinematics | $E_2/E_0 = 4m_1m_2/(m_1+m_2)^2$, displacement ~25 eV | knock-on check in tab ② (SEM cannot displace atoms heavier than H) |
| 9–10 Cross sections, form factor | Thomas–Fermi screening $\mu = Z^{1/3}/a_0$, Rutherford high-*q* limit | screening parameter of the MC [Eq. (1)]; uncertainty ±20% on $a_s$ |
| 12–13 Inelastic scattering, range | CSDA stopping power, Kanaya–Okayama range, beam spreading | Eq. (3) and the Kanaya–Okayama range, Sec. III A |
| 14 Secondary electrons | δ = δ_PE(1+βη), δ(E₀) maximum, E₁/E₂ crossovers, λ_SE | Eq. (5), charging check (tab ②) |
| 15 SE yield & contrast | δ(θ) = δ(0)e^{(t/λ)(1−cos θ)}; coatings (Au ≥ 10 nm, Au/Pd 3–5 nm) | Eq. (5), simulated images, coating check |
| 16 SEM detectors & imaging | ETD chain (3.6 eV/pair, 1–3% radiative, 10⁶ gain), SE1/SE2/SE3, contamination vs charging | tab ① ETD / in-lens pages, tab ② notes |
| 17 BSE | Niedrig thin-film η, Z and tilt dependence, diode 3.6 eV/pair | Sec. III A (η vs. Z, thin films), BSE detector page |
| 18 Statistics | Poisson noise, Rose SNR > 5, error propagation in quadrature | Rose criterion and Eq. (7); uncertainty budget (Table VII) |
| 19–21 Core-level spectroscopy, X-ray quantification & detectors | ionization → fluorescence yield ω, Anderson–Hasler range, k-ratios, Fano-limited EDS resolution | thin-film EDS (`examples/unknown_sample_demo.py`), EDS page, Eq. (8) |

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
 
SEMulator was evaluated using analytical estimates, published measurements, experimental images, and a synthetic
thin-film challenge. The comparisons below distinguish model predictions from fitted calibrations and tests on data
excluded from fitting.
 
### A. Electron transport, probe size, and uncertainty
 
The Monte Carlo (MC) simulations show how beam energy and atomic number change electron penetration and energy
deposition (Fig. 4). At higher beam energies, electrons can travel farther into the specimen before slowing down. At
the same beam energy, the interaction volume is more compact in Au than in Si because electrons are deflected more
strongly and lose energy over a shorter distance, limiting how deeply they penetrate.
 
Across the tested energies, the deepest trajectories reached 0.83–0.94 of the Kanaya–Okayama range in Al and 0.62–0.77
in Au. Thus, the analytical range provided a conservative comparison for these simulations, rather than a direct
estimate of image resolution. This observation on the analytical range makes sense because electrons change direction
as they scatter, so they can travel a considerable distance without reaching the same depth below the surface. Thus,
the maximum depth observed also depends on how many electrons are simulated, so it should be viewed as a result of
these simulations rather than a fixed penetration limit.
 
![FIG. 4](docs/figures/fig1_interaction_volume.png)
 
**FIG. 4.** Simulated trajectories and energy-deposition maps for Si at 5 and 20 keV and Au at 20 keV. Dashed lines
mark the Kanaya–Okayama range; higher beam energy increases penetration, while the higher-Z material produces a more
compact interaction volume.
 
For 13 elements at 10, 20, and 30 keV, the mean absolute relative deviation of the BSE coefficient from the
Hunger–Küchler fit to measurements was 7.8% for Z ≤ 30 and 11.9% for Z > 30 (Fig. 5).<sup>9</sup> The predominantly
positive bias becomes larger for heavy elements and lower energies, identifying a limitation of the
screened-Rutherford model. This limitation can be understood as follows. The BSE yield depends on how many electrons
are scattered back toward the surface and escape. Hence if the model predicts their scattering angles inaccurately, it
can overestimate this yield. More accurate descriptions, such as Mott cross sections, may improve the prediction.
However, energy loss also affects whether electrons can escape, so scattering is not the only possible source of
error. Therefore, the point to note here is that the plotted error bars reflect only the uncertainty due to the
limited number of simulated electrons, not errors in the underlying physics models (Table VI).
 
![FIG. 5](docs/figures/fig2_eta_vs_Z.png)
 
**FIG. 5.** MC BSE coefficients versus atomic number at three energies, compared with the measurement-based Reuter and
Hunger–Küchler fits.<sup>9,27</sup> Error bars represent MC counting uncertainty for 4000 incident electrons, not total
model uncertainty.
 
**TABLE VI.** Selected BSE coefficients at 20 keV. Uncertainties are one statistical standard deviation.
 
| Element | MC coefficient | Hunger–Küchler fit | Relative deviation |
|---|---|---|---|
| Al | 0.163 ± 0.006 | 0.152 | +7.8% |
| Cu | 0.327 ± 0.007 | 0.302 | +8.2% |
| Au | 0.547 ± 0.008 | 0.484 | +13.0% |
 
The thin-film and probe calculations also illustrate practical limits. At 20 keV, the BSE coefficient of Au on Si
reached 90% of its thick-film value at approximately 200 nm, well below the estimated electron range. At 20 kV and
1 nA, the optimized probe diameters were 2.7 nm for a Schottky FEG and 32.7 nm for tungsten. These results show why
penetration depth, signal information depth, and probe size must be considered separately.
 
Furthermore, the uncertainty analysis reveals that different factors are important under different operating
conditions. As in Table VII, the predicted BSE coefficient for Cu at 20 keV was 0.321 with an estimated uncertainty of
0.016. The most important factor was the mean ionization energy J, which determines the rate of energy loss of
electrons passing through the material, and thus whether they escape. Whereas for Au at 5 keV, the predicted
coefficient was 0.577, with a much larger uncertainty of 0.159. Here, the choice of stopping-power model had the
greatest effect. These models provide significantly different estimates of energy loss at low energies and predict
different electron trajectories through the specimen and different numbers of electrons emerging as BSEs.
 
**TABLE VII.** Total estimated uncertainty in the BSE coefficient, in absolute coefficient units.
 
| Case | BSE coefficient | Total uncertainty | Largest contribution |
|---|---|---|---|
| Cu, 20 keV | 0.321 | 0.016 | Mean ionization energy |
| Au, 5 keV | 0.577 | 0.159 | Stopping-law/model choice |
| C, 10 keV | 0.067 | 0.013 | Model choice |
 
Ultimately, the uncertainty analysis shows that increasing the number of simulated electrons alone cannot eliminate
uncertainty arising from the physical approximations.
 
### B. Image simulation and thickness–composition analysis
 
The Al–Cu example distinguishes composition contrast from topography: BSE imaging emphasizes the Cu inclusions,
whereas SE imaging emphasizes the bump and scratch. This indicates that around these features, changes in surface
inclination and the availability of nearby surfaces affect how many low-energy electrons escape and reach the
detector. These images therefore illustrate how composition and surface geometry contribute differently to the two
signals. Reducing current increases noise (Fig. 6), because fewer electrons contribute to each pixel. A separate
12-sample gallery checks consistency between the planner and renderer; simulated pixel SNR agrees with the planner to
within approximately 10%. This agreement indicates that the planner and renderer treat signal collection and noise in
a reasonably consistent manner. Yet, this is an internal consistency check, rather than independent experimental
validation.
 
![FIG. 6](docs/figures/fig8_simulated_images.png)
 
**FIG. 6.** Simulated Al with 0.25–2 µm Cu inclusions, a bump, and a scratch. Panels compare BSE at 15 and 20 kV, SE
imaging, and a tenfold reduction in current. The demonstration uses 0.1 nA and 1 µs for the baseline images; these
differ from the worked-example planner recommendation of 1.6 nA.
 
The second part tests whether the model can estimate film thickness and phase compositions when the material system
is already known. The sample is a two-phase Ni–Al film on Si, and the unknowns are the shared film thickness and the
Ni atomic fraction in each phase. For this test, synthetic observations were generated for a 120 nm film with Ni
atomic fractions of 0.50 and 0.75. A separate Monte Carlo run, with added 2% calibration noise, produced the data used
for fitting. The recovered estimates could then be compared with these known input values. BSE data at 20 kV alone
gave a thickness estimate of 180 nm, with a broad 68% credible interval of 87–309 nm. This uncertainty reflects the
difficulty of separating thickness from composition at a single beam energy. More Ni generally increases
backscattering, while changes in thickness alter how much the film and substrate contribute to the signal. Different
combinations can therefore give similar BSE yields. Each energy level samples the film and substrate differently,
providing more information for separating the effects of thickness and composition. Adding EDS k-ratios further
constrained the compositions, giving a thickness of 121 [120, 122] nm and Ni fractions close to the original inputs
(Fig. 7; Table VIII).
 
![FIG. 7](docs/figures/fig7_unknown_sample.png)
 
**FIG. 7.** Synthetic Ni–Al film challenge. Simulated measurements and fitted BSE curves are shown alongside
uncertainty regions illustrating how multiple beam energies and EDS constrain film thickness and composition.
 
**TABLE VIII.** Posterior means and 68% credible intervals. True values: thickness 120 nm; Ni atomic fractions 0.50
and 0.75.
 
| Data used | Thickness (nm) | Ni fraction, phase A | Ni fraction, phase B |
|---|---|---|---|
| BSE, 20 kV only | 180 [87, 309] | 0.34 [0.14, 0.57] | 0.52 [0.27, 0.81] |
| BSE, 3–25 kV | 119 [110, 127] | 0.51 [0.48, 0.54] | 0.80 [0.72, 0.88] |
| BSE + EDS, 3–25 kV | 121 [120, 122] | 0.50 [0.49, 0.51] | 0.75 [0.74, 0.75] |
 
These results demonstrate that measurements at multiple beam energies, combined with BSE and EDS signals, can separate
thickness from composition when a single image cannot. But in the analysis, the narrow uncertainty interval is model-
and error-dependent. The test data were generated by another Monte Carlo simulation, with added calibration noise. The
results show recovery of the input parameters under those assumptions. The experimental verification of the method
will require a real film of known thickness and composition measured independently.
 
### C. Comparison with real SEM images
 
Helios G4 images of GdPO₄ and LaPO₄ powders were used to calibrate particle appearance and detector response (Fig. 8).
For a GdPO₄ BSE image excluded from calibration, the simulated per-pixel contrast-to-noise ratio (CNR) was 65, compared
with 63 measured. Agreement was weaker for the LaPO₄ SE example: 70 predicted versus 45 measured. Surface texture and
charging remain sources of disagreement.
 
![FIG. 8](docs/figures/fig10_real_vs_simulated.png)
 
**FIG. 8.** Real Helios G4 images from USC CNI (left) and simulations using their acquisition settings (right): GdPO₄
in BSE mode and LaPO₄ in SE mode. Appearance and detector parameters are partly calibrated; visual similarity alone
does not establish predictive accuracy.
 
The HCCI dataset provided 774 annotated images from four SEMs.<sup>23</sup> For matched short-dwell carbide/matrix
fields, median BSE CNR increased by factors of 3.5 and 7.2 from 5 kV to 10 and 20 kV. The ideal-detector model
predicted only 1.04 and 1.08. Including detector energy response reproduced the strong voltage dependence (Fig. 9).
This variation can be explained by the detector's response. As per the MASC 534 lectures, the energy deposited by each
electron in the active region of a solid-state BSE detector produces a charge. At low beam energies, losses near the
detector entrance reduce the energy available to produce a signal, thereby increasing the effect of electronic noise.
So, higher-energy BSEs tend to give a stronger signal relative to that noise. Thus, the measured phase CNR can
increase dramatically even for small changes in BSE yield difference between the phases. Including this
energy-dependent response in the model gave a better agreement with the measured voltage dependence (Fig. 9).
 
![FIG. 9](docs/figures/fig12_kv_dataset.png)
 
**FIG. 9.** Carbide/matrix CNR versus beam energy in the HCCI dataset.<sup>23</sup> Panels compare measured BSE ratios
with the fitted detector response, SE/InLens trends with the unchanged SE model, and the frequency with which each
voltage provides the highest CNR.
 
When fitted to Nital-etched fields and applied to Vilella-etched fields, the model predicted aggregate CNR ratios of
3.56 and 6.95, compared with measured values of 3.25 and 7.61, respectively. Predictions for individual fields were
less accurate, with a typical error of about a factor of 1.9 even after instrument-specific calibration. Differences in
feature size, surface relief, and microstructure may contribute to this scatter by affecting both phase contrast and
signal variation within each phase—effects that a single detector-response curve cannot fully capture.
 
The literature benchmark reproduced several trends for Ag, Cu, and Sn but disagreed for Al and brass.<sup>20</sup> A
separate image classifier still distinguished real from simulated tiles with 96% accuracy, confirming that the
simulations do not reproduce all image texture. Together, these comparisons support the model's usefulness for
explaining imaging trends and estimating starting conditions, while showing that realistic appearance and accurate
prediction across specimens still require further validation.
 
### D. Focus and stigmator estimation
 
The two-image focus model was calibrated using 1260 DeepFocus images from 17 locations on a Zeiss
Merlin.<sup>26</sup> It uses two images of the same field, acquired at known working-distance offsets, to estimate
defocus and stigmator corrections. Changing focus alters the blur produced by the probe. Defocus mainly changes its
overall size, while astigmatism introduces directional blur because the beam focuses differently along two
perpendicular directions. Comparing the image pair helps separate these effects.
 
The model was then applied without refitting to 230 image pairs from 23 new locations on the same microscope. The
physics-only model reduced median defocus error from 11.0 to 0.94 µm and median stigmator error from 0.38 to 0.22
units (Fig. 10). Defocus error was below 5 µm for 96% of states. These results suggest that the calibration transfers
reasonably well between specimen locations under the same instrument conditions.
 
![FIG. 10](docs/figures/fig15_deepfocus_external_validation.png)
 
**FIG. 10.** Frozen focus model tested on 23 new DeepFocus locations, using images taken at working-distance offsets
of ±5 µm.<sup>26</sup> Panels show defocus and stigmator predictions, defocus-dependent errors, and errors by
location. No parameters were refitted.
 
A separate, strongly aberrated test location gave a larger median defocus error of 4.3 µm with the default ±5 µm pair;
increasing the offset to ±10 µm reduced it to 1.65 µm. One possible explanation is that a larger focus adjustment
makes the difference between two blurred images easier to measure, helping the model to estimate large defocus more
accurately. Strong aberrations also make it difficult for the model's simplified assumptions to represent the actual
probe shape.
 
This test covered only one complete location. The results support an initial correction followed by another image
pair, but iterative operation on a live microscope has not yet been tested.
 
### E. EDS generation, detection, and limits
 
The EDS model was compared with the NIST 5 kV archive using one effective solid-angle calibration per
detector.<sup>24</sup> For 19 Mg–Si K-line measurements, measured/predicted count-rate ratios ranged from 0.91 to 1.16.
The tested compound-to-element k-ratios agreed within approximately 2%–4% (Fig. 11; Table IX). For example, the
predicted Al₂O₃/Al ratio was 0.506, compared with a measured value of 0.497. Ratios can agree more closely than
absolute rates because some instrumental factors cancel when the sample and standard are measured under comparable
conditions. However, differences in electron transport and X-ray absorption between the materials still affect the
result.
 
**TABLE IX.** Selected k-ratio comparisons at 5 kV.
 
| Compound/element and line | Measured | SEMulator |
|---|---|---|
| Al₂O₃/Al, Al K | 0.497 | 0.506 |
| SiO₂/Si, Si K, JEOL | 0.434 | 0.448 |
| SiO₂/Si, Si K, PulseTor | 0.457 | 0.448 |
 
![FIG. 11](docs/figures/fig18_nist_5kev_eds.png)
 
**FIG. 11.** Comparison with the NIST 5 kV archive.<sup>24</sup> Panels show calibrated count rates, measured soft-line
efficiencies, errors in the archive's DTSA-II compositions, and uncertainty coverage. The composition-error panels
describe the reference quantification, not a separate SEMulator composition fit.
 
The analysis gave relative soft-line efficiencies of approximately 0.12, 0.51, and 0.53 for B, C, and O K lines at
5 kV. This means that low-energy X-rays are more readily absorbed by the specimen or the detector's entrance window, so
some are never recorded. These corrections account for these losses, helping the simulation estimate how many of the
generated X-rays the detector will actually measure. Adding a 1.5% systematic term in quadrature to the archive's
stated uncertainties increased 2σ coverage from 66% to 94%; this informs the planner's uncertainty estimates rather
than proving universal coverage.
 
At 20 kV, the separate NIST mineral dataset gave pure-element K-line intensities within approximately 0.97–1.18 of the
MC predictions after calibration.<sup>25</sup> Its element maps also supported phase separation and trace-Pt
detection. However, specimen absorption and an unexplained approximately twofold difference in map/standard intensity
scales limit absolute quantification. The EDS results therefore support calibrated starting estimates, with
instrument-specific standards needed for reliable absolute rates. Hence, the combined comparisons support the use of
the EDS model to estimate starting conditions and expected count rates. However, reliable absolute predictions still
require standards measured on the user's instrument and proper treatment of X-ray absorption.
 

---

## IV. DISCUSSION

The validation in Sec. III separates what SEM-Twin predicts from first principles (MC generation of BSE and X-rays,
probe size, counting statistics, k-ratios) from what it had to calibrate on measurements (detector efficiency and
energy response, SE yield of insulators, soft-line X-ray efficiency, astigmatism scale). The limitations below follow
the same split.

### A. Limitations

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

We thank Dr. Yu-Tsun Shao for his valuable feedback and guidance, which helped shape this project from an acquisition planner into a validated digital simulator. His suggestions, including the use of literature benchmarks and uncertainty analysis, which signifciantly strengthened the project. We also acknowledge the authors of References 23–26 for making their data publicly available and the USC Core Center of Excellence in Nano Imaging (CNI) for providing access to instrumentation.
Claude (Anthropic) was used to assist with code, documentation, and validation-script development. ChatGPT was used to verify the sources used by Claude as well as search for relevant data sets for training the model. All generated work was reviewed by the team, which independently checked equations against the cited literature, verifeid units and hand calculations, and compared model outputs with published data.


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

1. J. I. Goldstein, D. E. Newbury, J. R. Michael, N. W. M. Ritchie, J. H. J. Scot,t and D. C.
Joy, Scanning Electron Microscopy and X-Ray Microanalysis, 4th ed. (Springer, New York, 2018). htpts://doi.org/10.1007/978-1-4939-6676-9
2. L. Reimer, Scanning Electron Microscopy: Physics of Image Formation and
Microanalysis, 2nd ed. (Springer, Berlin, 1998). htpts://doi.org/10.1007/978-3-540-38967-5
3. Y.-T. Shao, MASC 534 Materials Characterization, lecture notes, Lectures 1–22
(University of Southern California, Los Angeles, CA, Fall 2026).
4. D. C. Joy, Monte Carlo Modeling for Electron Microscopy and Microanalysis (Oxford
University Press, New York, 1995).
5. D. C. Joy and S. Luo, Scanning 11, 176 (1989). htpts://doi.org/10.1002/sca.4950110404
6. H. Bethe, Ann. Phys. (Leipzig) 397, 325 (1930).
7. M. J. Berger and S. M. Seltzer, in Studies in Penetration of Charged Particles in Matetr,
Nuclear Science Series Report No. 39, NAS-NRC Publication 1133 (National Academy of Sciences, Washington, DC, 1964), p. 205.
8. K. Kanaya and S. Okayama, J. Phys. D: Appl. Phys. 5, 43 (1972).
htpts://doi.org/10.1088/0022-3727/5/1/308
9. H.-J. Hunger and L. Küchler, Phys. Status Solidi A 56, K45 (1979).
10. H. Seiler, J. Appl. Phys. 54, R1 (1983). htpts://doi.org/10.1063/1.332840
11. Y. Lin and D. C. Joy, Surf. Interface Anal. 37, 895 (2005).
12. J. E. Barth and P. Kruit, Optik 101, 101 (1996).
13. C. W. Hagen and P. Kruit, J. Vac. Sci. Technol. B 27, 2654 (2009).
htpts://doi.org/10.1116/1.3237132

14. A. Rose, Adv. Electron. Electron Phys. 1, 131 (1948).
15. Z. J. Radzimski, Scanning Microsc. 1(3), 11 (1987).
16. C. J. Powell, Rev. Mod. Phys. 48, 33 (1976).
17. W. Bambynek, B. Crasemann, R. W. Fink, H.-U. Freund, H. Mark, C. D. Swif,t R. E. Price,
and P. V. Rao, Rev. Mod. Phys. 44, 716 (1972).
18. L. A. Currie, Anal. Chem. 40, 586 (1968).
19. D. Drouin, A. R. Couture, D. Joly, X. Tastet, V. Aimez, and R. Gauvin, Scanning 29, 92
(2007). htpts://doi.org/10.1002/sca.20000
20. M. Bielicka, M. Lubecka, A. Wasilewska, U. Klekotka, and B. Kalska-Szostko,
Measurement 253, 117513 (2025).
21. Thermo Fisher Scientifci, Apreo ChemiSEM datasheet DS0508 (Thermo Fisher
Scientifci, Hillsboro, OR). htpts://assets.thermofsiher.com/TFS-Assets/MSD/Datasheets/apreo-chemisem-system -ds0508-en.pdf
22. FEI Company, Inspect S50 product data sheet (FEI Company, Hillsboro, OR).
23. B.-I. Bachmann, M. Stiefel, M. Müller, and F. Mücklich, A Systematically Designed
Open-Access SEM Dataset and Robustness Benchmark for Machine Learning-Based Microstructure Segmentation: A High-Chromium Cast Iron Case Study (Zenodo, 2026), data set, version 1. htpts://doi.org/10.5281/zenodo.21931379
24. D. E. Newbury and N. W. M. Ritchie, Data to accompany "Low Electron Beam Energy
X-ray Microanalysis: The Adventure Continues!" (National Institute of Standards and Technology, Gaithersburg, MD, 2023), data set ark:/88434/mds2-2853. htpts://data.nist.gov/od/id/mds2-2853
25. N. W. M. Ritchie, SEM/EDS Hyperspectral Data Set from Platinum Group Mineral Ore
Embedded in Epoxy (National Institute of Standards and Technology, Gaithersburg, MD, 2021), data set. htpts://doi.org/10.18434/mds2-2471
26. P. J. Schubert, R. Saxena, and J. Kornfeld, Nat. Commun. 15, 948 (2024).
htpts://doi.org/10.1038/s41467-024-45042-3
27. W. Reuter, in Proceedings of the 6th International Conference on X-Ray Optics and
Microanalysis, edited by G. Shinoda, K. Kohra, and T. Ichinokawa (University of Tokyo Press, Tokyo, 1972), p. 121.
28. A. Šakić, L. K. Nanver, G. van Veen, et al., "Solid-state backscatetred-electron detector
for sub-keV imaging in scanning electron microscopy," TU Delf trepository (2011). htpts://repository.tudelf.tnl/record/uuid:70dd658f-eab3-46f-b8485-29b1db43c785
29. N. W. M. Ritchie, Microsc. Microanal. 15, 454 (2009).
30. F. Salvat, PENELOPE-2018: A Code System for Monte Carlo Simulation of Electron and
Photon Transport (OECD Nuclear Energy Agency, Boulogne-Billancourt, 2019).
31. F. Salvat, A. Jablonski, and C. J. Powell, Comput. Phys. Commun. 165, 157 (2005).
