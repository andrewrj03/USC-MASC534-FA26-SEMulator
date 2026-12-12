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
