# Writing in Tyler N. Shendruk's style: a guide built from nine of his papers

Source: the PDFs in `~/Papers/`. I extracted the full text and read the abstract, introduction, results, methods, captions, conclusion and acknowledgments of each paper.
Compiled 2026-12-16. Quotes are verbatim, except that PDF extraction drops ligatures and line-break hyphens.

## 0. The corpus

| File | Paper | Journal, year | Authors | Loewe? | Tyler's role | Weight |
|---|---|---|---|---|---|---|
| full_text-6.pdf | *Topological kicks enhance colloidal diffusivity in topological turbulence* | arXiv:2503.19664 (2025), PRL-format letter, SI referenced as "§ S…" | Kozhukhov, **Loewe**, Thijssen, Shendruk | **YES** | last (senior) | **Highest**: same format (letter + SI), same method (nematic MPCD), same topic (colloids/defects) |
| full_text-2.pdf | *Helical flow states in active nematics* | Phys. Rev. E 106, L012602 (2022), **Letter** | Keogh, Chandragiri, **Loewe**, Ala-Nissila, Thampi, Shendruk* | **YES** | last + corresponding (*) | **Highest**: APS Letter; shows the APS house conventions |
| PhysRevE111015416.pdf | *Multiparticle collision framework for active polar fluids* | Phys. Rev. E 111, 015416 (2025) | Baziei, **Loewe** (as "Benjamín"), Shendruk* | **YES** | last + "Contact author" | High: MPCD methods wording, APS long paper |
| full_text-4.pdf | *Mitigating density fluctuations in particle-based active nematic simulations* | Commun. Phys. 7, 251 (2024) | Kozhukhov, **Loewe**, Shendruk | **YES** | last, correspondence | High: **canonical AN-MPCD methods paragraph** (U, γ_R, χ, λ, units) |
| full_text-1.pdf | *Passive Janus particles are self-propelled in active nematics* | New J. Phys. 24, 012001 (2022), Fast Track Comm. | **Loewe**\*, Shendruk | **YES (first, corr.)** | second/last | High, but the voice is partly Loewe's own (analytical; "Notice…", "As it can be seen…") |
| full_text-3.pdf | *Anisotropic run-and-tumble-turn dynamics* | Soft Matter 20, 1133 (2024) | **Loewe**\*, Kozhukhov, Shendruk | **YES (first, corr.)** | last | Medium-high: Loewe voice, Tyler-edited |
| full_text-5.pdf | *Spontaneous self-constraint in active nematic flows* | Nat. Phys. 20, 492 (2024) | Head, Doré, Keogh, Bonn, Negro, Marenduzzo, Doostmohammadi, Thijssen, López-León, Shendruk | no | last + e-mail | Medium: his most polished prose (Nature house style, British spelling) |
| full_text.pdf | *Submersed micropatterned structures control active nematic flow, topology and concentration* | arXiv:2102.10184 = PNAS 118, e2106038118 (2021) | Thijssen*, Khaladj*, Aghvami, Gharbi, Fraden, Yeomans, Hirst†, Shendruk‡ | no | last, co-corresponding (‡) | Medium: has a visible SI + movie captions |
| full_text-7.pdf | *Dancing disclinations in confined active nematics* | Soft Matter 13, 3853 (2017) | **Shendruk**‡, Doostmohammadi‡, Thijssen‡, Yeomans* | no | **first (equal)** | Medium: most direct early "Tyler voice" (coins "Ceilidh dynamics") |

Six of the nine papers include Benjamin Loewe. Tyler is last or corresponding author on eight of them; he is first author only on *Dancing disclinations* (2017), where his voice is least filtered by students. On the two Loewe-first papers (NJP 2022, Soft Matter 2024), some habits are Loewe's rather than Tyler's: "Notice how…", "As it can be seen in…", "we learn that…". Where the two voices differ, this guide follows the Tyler-corresponding papers.

---

## 1. Titles

- Titles are short, with **5–10 words**. **None of the nine uses a colon.**
- Two templates:
  1. **Claim sentence in the present tense**, with the result as the verb: *"Passive Janus particles are self-propelled in active nematics"*; *"Topological kicks enhance colloidal diffusivity in topological turbulence"*; *"Submersed micropatterned structures control active nematic flow, topology and concentration"*.
  2. **Noun phrase plus "in active nematics"**: *"Helical flow states in active nematics"*; *"Spontaneous self-constraint in active nematic flows"*; *"Dancing disclinations in confined active nematics"*.
- Wit comes through paradox (*passive* objects that are *self-propelled*), alliteration (*Dancing disclinations*) and repetition (*topological kicks … topological turbulence*). There are no puns that need explaining and no question titles.
- **For us:** use a claim sentence that names the mechanism and the arena, for example "<Phenomenon> <verb> <defects> in active nematic cavities". Pair a paradox with "active nematic" if one is available.

## 2. Abstract

These are single paragraphs of **~100–150 words**, with no citations (the NJP abstract has one exception). The voice is first person plural. The structure is nearly fixed:

1. **A broad context fact** in one sentence: *"Colloidal inclusions in nematic fluids induce topological defects that govern their dynamics."* (2025 letter)
2. **What is known, then "but" the open interplay**: *"These defects create well-understood rheological behavior in passive nematics, but the interplay between colloid-associated defects and spontaneously generated activity-induced defects introduces new dynamical regimes in active nematic turbulence."*
3. **Method plus headline result in one sentence**, with a strong adjective: *"Using mesoscale simulations, we study the motion of colloids with strong anchoring in an active nematic and find effective colloid diffusivity exhibits a **striking** non-monotonic dependence on activity."*
4. **The mechanism, one regime per sentence**: *"At low activities, topological kicks from the motile activity-induced bulk defects drive frequent rearrangements … At high activity, defect interactions become isotropic, decorrelating colloidal motion and reducing the effective diffusivity."*
5. **A closing "Our results reveal how …" sentence** with a general verb: *"Our results reveal how the competition between colloid-associated and activity-induced defects **fundamentally shapes** transport in active nematics."*

The APS-Letter variant opens directly with the result, and its middle sentences use an **em-dash plus a coined name**:
> *"We show that confining extensile nematics in three-dimensional (3D) channels leads to the emergence of two self-organized flow states with nonzero helicity. The first is a pair of braided antiparallel streams—this double helix occurs when the activity is moderate, anchoring negligible, and reduced temperature high. The second consists of axially aligned counter-rotating vortices—this grinder train arises between spontaneous axial streaming and the vortex lattice. These two unanticipated helical flow states illustrate the potential of active fluids to break symmetries and form complex but organized spatiotemporal structures in 3D fluidic devices."*

The longer-paper variant states a gap and then "To this end, we…": *"…has lagged behind. … To this end, we advance the Active-Nematic Multi-Particle Collision Dynamics algorithm…"* (Commun. Phys.). The Nature Physics variant uses *"However, the mechanisms … are not known. Here, by studying …, we demonstrate the existence of …"*.

The main result is stated as **what happens** (a verb about the system) plus the **controlling parameter** (activity). It is never a number.

## 3. Introduction

**The first sentence** is a broad statement about biological or active materials, usually followed by a list of examples with one citation group per example:
- *"Many intrinsically out-of-equilibrium biological materials have recently been shown to exhibit nematic symmetry [1]. Examples include subcellular filaments [2–4], bacterial biofilms [5, 6] and cell monolayers [7–10]."* (2025 letter)
- *"Because active materials are composed of microscopic constituents, which locally transmute internal energy into mechanical forces that are dissipated by the surrounding medium, they can possess broken symmetries and emergent dynamic properties on macroscopic scales."* (PRE Letter)
- *"Active fluids are inherently out-of-equilibrium; they locally transform internal energy into material stresses that can result in spontaneous, hydrodynamic motion."* (PNAS)
- *"Active fluids spontaneously flow because they are composed of a continuum of microscopic motors that everywhere convert internal fuel into mechanical work [1,2]…"* (PRE 2025)

**Citation density is very high.** Almost every noun phrase carries a bracket group, as in *"…influencing apoptosis [17], neural mound formation [18], and limb development in Hydra [4]."* Citations are grouped by sub-topic, with ranges ([14–18]), and placed right after the noun they support, not at the end of the sentence. A 4–5 paragraph letter introduction cites about 40 references.

**The arc runs over 3–4 paragraphs:** (i) biology and why defects matter, including the phrase *"Defects act as biological hotspots"*; (ii) the passive analogue, *"Defects can be induced in passive liquid crystals by strong anchoring to boundaries…"*; (iii) the active analogue, *"Another strategy for creating defects is through energy injection…"*; (iv) **the gap**, followed by the contribution.

**How the gap is phrased:**
- *"Despite extensive studies of both active nematics and colloidal systems, the interplay between colloid-induced surface defects and bulk defects in active fluids remains uninvestigated."*
- *"However, few studies have explored systems in which … This represents an unexplored avenue for potentially anomalous behaviors."*
- *"Nevertheless, the ability to control disclination dynamics in active matter is currently lacking and is a necessary prerequisite to…"* (2017)
- *"Together, these two approaches have made substantial progress …, but the crucial mesoscale bridge between them remains to be developed."* (Nat. Phys.)

**How the contribution is phrased.** Tyler does **not** use the bare "Here we show". His variants:
- *"In this manuscript, we investigate how … We uncover striking results for …, revealing a non-monotonic dependence on dimensionless activity, which arises due to interactions between …"*
- *"We report long-lived, nonzero helical active dissipative 3D structures that spontaneously break chiral symmetry."*
- *"In this article, we reveal that nonlinear coupling between flow and orientational fields in active nematics leads to a strong, two-way, spontaneous self-constraint."*
- *"Here, we confine an active nematic within a two dimensional micro-channel."* (with the comma)
- *"We propose a new micropattern-based method for…"*

## 4. Voice

- **Person and tense.** The text is first person plural throughout, including Methods: "we vary", "we find", "we refer to". Results are in the **present tense**: "the colloid … moves", "the distribution becomes radially symmetric". The past tense appears only for procedures in methods ("were assembled") and for prior work ("Previous studies observed…").
- **Sentences are medium to long (20–35 words)** and chained with subordinate clauses ("which…", "such that…"). Topic sentences are short declarative claims: *"The colloidal dynamics are due to changes to the colloid-companion complex structure."*
- **Hedging is moderate, and certainty is graded with verbs.** Strong claims use *reveal, demonstrate, uncover, show*. Inferences use *suggesting*, as in *"…suggesting the loss of one companion −1/2 defect is facilitated by the topological turbulence."* Outlook uses *may, could, might*. Hedge words do not pile up.
- **Adjectives are vivid but few.** Examples: *striking, profound, rich, crucial, intriguing, unanticipated, ephemeral, self-motile*. Examples of tone: *"a striking non-monotonic dependence"*; *"This change in topological configuration will be shown to have profound effects on the dynamics"*; *"a sea of topological defects surrounds the colloid"*.
- **Metaphors and coined names are a signature.** Every paper names its phenomenon with a memorable image, introduced explicitly:
  - *"We refer to the colloid-associated defects as **companion defects** and the structure as a **colloid-companion complex**."*
  - *"…leading us to **dub** this state **topological Ceilidh dynamics**, in rough analogy to traditional Gaelic dances in which participants form two inward-facing parallel lines and pairs of dancers continually exchange partners…"*
  - *"the +1/2 defect performs a **topological kick** to the colloid"*; *"this **grinder train** arises…"*; *"this **double helix**"*; *"We refer to the lines of 𝒬=0 as **viscometric surfaces**"*; *"which we **term** lattice defects"*.
- **Mechanism sentences use a colon reveal**: *"It is by this very mechanism that the colloid-companion complex is kicked through the topological turbulence with enhanced diffusion: +1/2 defects are attracted to the companion defect of the colloid, seeking to annihilate, but are instead deflected by the elastic forces from colloidal anchoring."*
- **A naive expectation is set up and then overturned**: *"…one might suppose that the net +1/2 topological charge … endows it with the self-motility of an effective +1/2 defect… **Surprisingly**, this effective +1/2 far-field director pattern would imply motion in the opposite direction to the observed colloidal motion. Thus, the enhanced diffusion is not directly due to …, but due to a secondary effect."* Also *"…is at odds with the expectation from passive nematics [19], suggesting…"*.
- **Punctuation.** Em-dashes without spaces are used for appositive definitions: *"active—or topological—turbulence"*, *"colloidal inclusions—through anchoring and defect interactions—reciprocally influence…"*, *"spontaneously flowing systems that exhibit apolar orientational order — has made great strides"*. Semicolons are frequent (~300 in the corpus): *"Active fluids are inherently out-of-equilibrium; they locally transform…"*. Parentheses carry cross-references and short glosses, and *i.e.* is common: *"i.e. A = A∗ ≃ 1"*.
- **Emphasis** comes from word choice, not italics. Italics in the PDFs are only for mathematics.

**Recurring transitions and verbs** (corpus counts in brackets where useful):
*However* (67) · *Thus,* (31) · *As such* (31) · *Furthermore* (27) · *Indeed* (17) · *Moreover* (12) · *Likewise* (12) · *In contrast* (12) · *Similarly* (10) · *On the one hand … On the other hand* · *Crucially* · *Specifically* · *Namely* · *Consequently* · *Interestingly* · *Surprisingly* · *Ultimately* · *To this end* · *This is because* · *Since …* / *Because …* (to open sentences, 40+) · *not only … but also* · *rather than* · *comparable to* (16) · *sufficiently small/large activity* (15) · *spontaneous(ly)* (64) · *reveal* (29) · *demonstrate* (49) · *uncover* · *give rise to* · *arise(s) due to / from* · *drive(s)* · *the interplay between* · *profound effects* · *pave(s) the way* · *opens the door to* · *a pathway for/toward* · *reminiscent of* · *We refer to X as Y* · *we term* · *one might suppose* · *at odds with* · *It is by this very mechanism that* · *Our results begin to extend this understanding to…* · *operational regime* (for the method's valid window).

## 5. Presenting results

- **Paragraphs are figure-driven.** Each one opens with a claim and then walks the panels: *"Example trajectories illustrate that the displacement … increases as activity increases (Fig. 1b.i-ii) to a maximum (Fig. 1b.iii) but reduces once the colloid loses both companion defects (Fig. 1b.iv)."*
- **Figure call-outs:**
  - In the APS Letter (PRE-L 2022) the APS form appears inside square brackets when nested: **"[Fig. 1(a); Movie 1 [59]]"**, **"[Figs. 2(b) and 2(c)]"**, "(SM 3 [59])", "[Eq. SM(25) [59]]".
  - In the 2025 Loewe letter: **"(Fig. 1a.ii, Movie M1)"**, "(Fig. 1b.i-ii)", **"(§ SV; Fig. S5a)"**, "(Fig. 3a inset)", "(Eq. S9)", "(MPCD; § SI)". Sub-panels use roman numerals: *a.i, a.ii…*.
  - **Recommendation for a PRL:** use APS **Fig. 1(a)** (and Fig. 1(a.ii) when needed). Put SI pointers in the same parentheses as the figure ("§ S3; Fig. S5(a)" or "Sec. S3 of the SM [SM]"). Put a movie pointer in nearly every results paragraph.
- **Numbers.** Values in text are rounded and use ≃ or ≈: *"A∗ ≃ 0.67"*, *"approximately 26%"*, *"σ = 0.85 ± 0.05"*. Times are given in time steps: *"3 × 10^5 timesteps"*, *"t = 1680δt"*. Uncertainty is described once in the caption, not in every sentence: *"Shaded regions represents the standard deviation between realizations"*; *"averaged over ten random initializations"*. Scaling laws are written with ∼: *"ℓ_d ∼ α^{−1/2}"*, *"v_av ∼ α^{1/2}"*.
- **Units.** *"Results are reported in MPCD units."* (Commun. Phys.) and *"All results are reported in simulation units"* (PRE 2025). Simulation values are written without explicit units after that: "R = 8", "L = 100".
- **Naming parameters** (MPCD papers): *activity α* (for LB papers ζ); *active length scale ℓ_α ∼ (K/α)^{1/2}* (2025 letter), sometimes ℓ_act (PRE-L) or ℓ_ζ (Nat. Phys.); *system size ℓ_sys*; *Frank (elastic) constant K*; *"mean field potential U"*; *"rotational friction coefficient γ_R"*; *"hydrodynamic susceptibility χ"*; *"tumbling parameter λ"* or *"alignment parameter λ"*. **Dimensionless groups are named "… number":** *"dimensionless activity number A"*, *"active inertia number"*, *"the activity number K̃^{−1/2} = L/ℓ_act"*. A dimensionless number is always explained as a ratio of lengths: *"each component of which can be interpreted as a ratio of system size to a characteristic length scale"*; *"A compares the colloidal area πR_C² to the area of an annulus of width ℓ_α around the colloid"*.
- **Defect notation:** "+1/2 and −1/2 defects" with an explicit sign and a true minus; "±1/2". The prose name "**Plus-half** (minus-half) defects" is used at sentence starts (Nat. Phys., PNAS): *"Plus-half defects are constrained to viscometric surfaces"*. Charge is k: *"k = ±1/2 defects"*, *"effective topological charge k"*. Winding is *"windings of ±π"* / *"winding cannot be untangled"*. Further names are *"self-motile +1/2 defects"*, *"activity-induced defects"*, *"companion defects"*, *"topological turbulence"* (used interchangeably with *"active turbulence"*).
- **Colours in prose:** *"Red and blue dots denote +1/2 and −1/2 defects, respectively."*; PNAS and 2017 use *"dark green / magenta"*.

## 6. Methods: canonical MPCD and AN-MPCD sentences

**Letter, main text** (2025 letter). The method takes **two sentences**, and all details go to the SI:
> *"The coarse-grained mesoscale simulation technique Multi-Particle Collision Dynamics (MPCD; § SI) is used to model the orientational fluid in the limit of a one-viscosity and one-elastic constant approximation, K [39]. This approach has been employed to simulate polymer-nematic mixtures [40] and colloidal liquid crystals [20]."*
> *"The nematic MPCD fluid is given extensile activity by including a local active stress α ≥ 0, resulting in an active length scale ℓ_α ∼ (K/α)^{1/2} corresponding to the average spacing between nematic defects [41]."*
([39] = Shendruk & Yeomans, Soft Matter 11, 5101 (2015); [41] = Hemingway et al., Soft Matter 12, 7943 (2016).)

**APS Letter with continuum model** (PRE-L 2022). The model is condensed into one paragraph of nondimensionalisation, and *"Further technical details of the model are provided in SM 1 [59]."*

**Long-form AN-MPCD methods** (Commun. Phys. 2024, Kozhukhov/Loewe/Shendruk). This is the template for our SI:
> *"Multi-Particle Collision Dynamics (MPCD) discretizes a continuous fluid into point-like particles with no steric repulsion, which propagate through streaming and collision steps."*
> *"Collisions between particles are encoded by the collision operation Ξ_{i,C}, which stochastically exchanges momenta and other particle properties within a given MPCD cell C of size a on a square lattice, while ensuring that all appropriate conservation laws are satisfied locally within each cell."*
> *"…R_{i,C} possesses a component that reorients particle i by a random orientation drawn from a locally equilibrated Maier-Saupe distribution ∼ e^{U S_C (u_i·n_C)²} about the cellular director n_C with scalar order S_C for an interaction potential U [24]. Additionally, the rotation of the particles is coupled to their flow because the strain rate and vorticity rotate the orientation of the particles, modeled as slender rods, through the Jeffery's equation with tumbling parameter λ and hydrodynamic susceptibility χ. The stochastic operation and Jeffery's equation generate angular momentum δL_N = γ_R Σ u_j × u̇_j for a rotational friction coefficient γ_R. … Conservation of angular momentum induces nematic backflow. Passive nematic MPCD (N-MPCD) simulates the Qian-Sheng model for nematohydrodynamics [43]."*
> *"Activity is introduced through a local cell-based active force dipole … [23]. … The induced local force dipole reproduces the bending instability, unbinding of topological defects, and active turbulence [23]. Since the collision algorithm injects energy but conserves momentum, the algorithm simulates wet active nematics."*
> **Units:** *"Results are reported in MPCD units. The unit of length is the MPCD cell size a ≡ 1, the unit of energy is thermal energy k_BT ≡ 1, and the unit of mass is particles' mass m. … the unit of time is a√(m/k_BT) = 1. The time step size is set to δt = 0.1. The average number of particles per cell is set to N_av = ⟨ρ_C⟩ = 20 throughout…"*
> *"Due to the point-like nature of MPCD particles with no interaction potentials, the mean particle number per cell N_av is not connected to a volume fraction. Instead, the primary role of the mean particle number per cell is to control fluid transport coefficients [38]."*
> **Parameters:** *"The mean field potential is set to U = 10, which puts the system deep in the nematic phase [24]. The rotational friction coefficient is γ_R = 0.01, hydrodynamic susceptibility is χ = 0.5 and tumbling parameter is λ = 2 for a flow-aligning nematic. While N-MPCD is composed of point-particles, the mean field parameter U, rotational drag coefficient γ_R, and tumbling parameter λ are related to an effective aspect ratio [47,48]."*
> **Protocol:** *"Particles are initialized with random positions, thermally sampled velocities and uniform orientation aligned along the ŷ axis. All simulations include 10^4 warmup steps and run for an additional 5 × 10^4 data collection steps. A summary of all simulation parameters is provided in Table S1."*

**Standard citations:** Shendruk & Yeomans 2015 (nematic MPCD); Kozhukhov & Shendruk, Sci. Adv. 8, eabo5788 (2022) (AN-MPCD); Kozhukhov, Loewe & Shendruk, Commun. Phys. 7, 251 (2024) (density-mitigating activity); Gompper, Ihle, Kroll & Winkler, Adv. Polym. Sci. 221 (2009) (MPCD review); Noguchi, Kikuchi & Gompper, EPL 78, 10005 (2007) (Andersen with angular momentum); Hemingway et al. 2016 (active length scale).

Note the naming: in the corpus χ is the **"hydrodynamic susceptibility"**. "Shear susceptibility" never appears. Use "hydrodynamic susceptibility χ" (χ_HI in code) to match.

## 7. Structure

- **Letters (APS PRE-L 2022, 2025 letter): no section headings and no \paragraph* run-ins.** The text is continuous prose, with each paragraph's first sentence acting as the heading. The order is: introduction (3–4 paragraphs) → *"We numerically confine…"* / *"The coarse-grained mesoscale simulation technique…"* (method in 1 paragraph) → results paragraphs keyed to Figs. 1–4 → **mechanism** (simple model in the SI, with the result in the main text) → 1–2 closing paragraphs. There are **four figures** in both letters.
- **PNAS:** short one-word headings ("Trench", "Stairs", "Pillars"), then "CONCLUSIONS", then "MATERIALS AND METHODS".
- **Nature Physics:** headings are full claim sentences: *"Plus-half defects are constrained to viscometric surfaces"*, *"Self-constraint violates ideal view of defect-generated flow"*, *"Bend walls and viscometric surfaces are …"*. Methods use **bold run-in paragraph heads ending in a full stop**: *"Defect analysis."*, *"Imaging and image processing."*, *"Simulation units and parameters."* (Commun. Phys.).
- **Long papers** (PRE 2025, Soft Matter): numbered sections, Introduction → Methods → result sections named by topic → Conclusion(s). The end of the introduction is a roadmap: *"…which we introduce in Sec. II A. We then review … (Sec. II B) before using it as the basis for … in Sec. III…"*
- **SI** (PNAS, visible): topic-named sections ("Sinusoidal Microstructures", "Depletion in Contractile Active Nematic Systems", "Microstructure Pits Can Trap Defects", which is again a claim). Each section opens *"In the main text, we explain/argue …"*. There is a final **"Movie Captions"** list: *"Movie S1. Micropatterned trench geometry. …"*. SI figures are captioned "FIG. S4. Rectangular pillar causes depletion. Same as …". The 2025 letter numbers SI sections § SI–§ SVIII, each keyed to one claim in the main text.
- **For us:** remove the `\paragraph*{…}` run-ins from the PRL main text, or keep at most a few claim-style ones, and let topic sentences carry the structure. Run-in heads are fine in the SI methods.

## 8. Captions

- **Structure:** a **bold title that states the result as a full sentence**, then panel-by-panel description:
  - *"FIG. 1. **Topological turbulence enhances displacement of strongly anchored colloids.** (a) Director field snapshots for varying activity number, A. Red and blue dots denote +1/2 and −1/2 defects, respectively. i. A = 0 ii. 0.27 iii. 0.67 iv. 2.37 (b) Colloid trajectories over 3 × 10^5 timesteps. …"*
  - *"FIG. 4. **Attempted annihilation of a −1/2 companion defect by an activity-induced +1/2 defect results in enhanced colloidal diffusivity.** (a) Simulation snapshots of velocity (black arrows) and vorticity (color map) at the critical activity A∗ ≃ 0.67. …"*
  - *"Fig. 1 | **Alternative formulations of cellular activity do not affect bulk active nematic turbulence.**"* (Commun. Phys.)
  - *"FIG. 5. **Pillars cause local high friction regions which result in active matter depletion.**"* (PNAS)
  - Older and plot-type captions use a noun phrase: *"FIG. 2. Mean-squared displacement (MSD) dynamics of passive colloids in topological turbulence."*, *"FIG. 4. Active dissipative structure phase diagrams."*
- **Panels:** "(a) …. (b) …." with symbols, colours and parameters defined inside, and the uncertainty convention stated once (*"Shaded regions represents the standard deviation between realizations, and the dashed line represents A = A∗"*). The **last sentence often restates the take-home**: *"Strongly anchored homeotropic colloids exhibit non-monotonicity, whereas unanchored colloids do not."* Movie links go in the caption: *"(Movie 2 [59])"*, *"visible in Movie M4"*, *"Corresponds to frame 75 of Supplementary Movie 1."*
- **Length:** 60–130 words per letter figure.

## 9. Closing

- In letters there is no "Conclusion" heading. The first closing paragraph **places the result in a lineage**: *"There is a rich history of research investigating the dynamics of colloidal particles in passive nematics… Activity restructures the topological environment of the colloid from … to … to … Our results begin to extend this understanding to active nematics…"*. It ends with a novelty claim: *"…reveals a novel mechanism by which the colloid-defect interactions are fundamentally altered…"*.
- The second paragraph gives **one honest limitation plus a generalisation**: *"This study focused on strong normal anchoring at the surface, but planar anchoring is also common … and may similarly lead to enhanced diffusivity."* It then gives a reciprocal or "dual" view and a **forward-looking final clause**: *"This dual interaction opens the door to using colloids as a means of manipulating and controlling defect behavior in active systems, ultimately paving the way for the exploration of colloidal self-assembly in topological turbulence as an emergent and tunable phenomenon."*
- Outlook to experiments and biology appears explicitly: *"The experimental realization of 3D active nematics [47] promises many opportunities to explore…"*; *"…may play critical but previously overlooked roles in precisely controlling the collective dynamics of biological systems, such as cellular monolayers or embryonic epithelial layers and may be relevant to the design of active microfluidic devices."*
- A **one-line restatement** sometimes closes the paper: *"This Letter reports spontaneous chiral symmetry breaking in active nematics leading to a steady state helical flow."*
- Broad claims are allowed in Nature-type venues (*"Ultimately, neither defects nor hydrodynamics alone govern…"*). In letters they are kept to the final sentence.

## 10. Acknowledgments and affiliations (copy these formats)

**Tyler's ERC grant, verbatim (the standard sentence):**
> *"This research has received funding from the European Research Council (ERC) under the European Union's Horizon 2020 research and innovation programme (Grant agreement No. 851196)."* (2025 letter, Commun. Phys.)

APS variant (PRE 2025): *"This research has received funding from the European Research Council under the European Union's Horizon 2020 research and innovation program (Grant Agreement No. 851196)."* When several funders are listed, the initials come first: *"This research has received funding (TNS) from the European Research Council…"* (PRE-L 2022), or *"(Grant Agreement Nos. 851196 (T.N.S.) and 101029079 (K.T.))"* (Nat. Phys.).

**UK open-access clause** (always appended since 2023):
> *"For the purpose of open access, the author has applied a Creative Commons Attribution (CC BY) license to any Author Accepted Manuscript version arising from this submission."*

**Discussions sentence first:** *"We acknowledge useful discussions with Davide Marenduzzo."* (2025 letter; in PRL style a run-in "Acknowledgments" head precedes it); *"We thank T. Kozhukhov, Z. Valei, … for helpful discussions."* (PRE 2025); *"We thank Kevin Stratford and Kristian Thijssen for invaluable help."* (PRE-L 2022).

**Other funders** use the format *"S.P.T. acknowledges the support by the Department of Science and Technology, India, via Research Grant No. CRG/2018/000644."* and *"This work was further supported by the Novo Nordisk Foundation grants no. NNF18SA0035142 and NNF23OC0085012."*

**Computing:** none of the six Loewe or Edinburgh MPCD papers acknowledges computing time. The only example is in Nat. Phys.: *"G.N. acknowledges a CINECA award under the ISCRA initiative (Award No. ISCRA IsCb1 AcT) for the availability of high-performance computing resources and support."* **For us:** add a sentence in that format for any Chilean grant or cluster, for example *"B.L. acknowledges funding from ANID … (Grant No. …)"*. **[TO FILL: Benjamin's own grant numbers and any computing acknowledgment. None of the PDFs contains a Chilean grant for him.]**

**Data/code statements:** *"All data needed to evaluate the conclusions in the paper are present in the paper and the Supplementary Materials. Code available upon polite request."* (Commun. Phys.). The NJP version is *"All data that support the findings of this study are included within the article (and any supplementary files)."*

**Affiliations:**
- Tyler: *"School of Physics and Astronomy, The University of Edinburgh, Peter Guthrie Tait Road, Edinburgh EH9 3FD, United Kingdom"* (APS); short form *"…Edinburgh, EH9 3FD, UK."*. Older papers prefix "SUPA,". The e-mail line is `t.shendruk@ed.ac.uk` with "*" (PRE-L) or "Contact author:" (PRE 2025).
- Benjamin Loewe: 2022 *"SUPA, School of Physics and Astronomy, University of Edinburgh…"*. From 2024: **"Facultad de Física, Pontificia Universidad Católica de Chile, Santiago 7820436, Chile."** Commun. Phys. 2024 lists both Edinburgh (1) and PUC (2). The name is printed **"Benjamín Loewe"** (with accent) in PRE 2025 and "Benjamin Loewe" elsewhere. **Choose one and use it consistently.**

## 11. Spelling

Spelling follows the **journal**, not the author:
- **APS, Commun. Phys., Soft Matter 2024, and all recent Loewe-coauthored papers use American spelling**: *behavior, color, modeled, recognized, organized, normalized*. In the 2025 letter: "behavior" (5), "color" (2), and no "-our" forms.
- Nature Physics uses British spelling (*characterising, colour, visualised, modelled, behaviour*), and so do the 2017 Soft Matter paper and the PNAS preprint.
- **For a PRL: use American spelling**, with consistent "-ize" and "modeled". Keep "programme" only inside the verbatim ERC sentence, where the 2025 letter keeps it.

## 12. What he avoids

1. Colons in titles, and question titles.
2. Section headings or `\paragraph*` run-ins inside a letter's main text.
3. Bare "Here we show…" in the abstract or introduction. He uses "We show that…", "In this manuscript, we investigate…", "We report…", or "Here, by …, we demonstrate…".
4. Raw numbers as headline results. Results are behaviours (non-monotonic, enhanced, bound/unbound) controlled by a dimensionless number.
5. Long caveat paragraphs and defensive hedging in the main text. Limitations get a single sentence near the end, and the method's validity sits in an "operational regime" discussion in the SI.
6. Unnamed phenomena. Every new state, object or event gets a coined, defined name ("companion defect", "grinder train", "topological kick").
7. Dimensionless numbers without a geometric reading. Each one is explained as a ratio of lengths or areas.
8. Error bars written in every sentence. Spread is stated once in the caption ("standard deviation between realizations").
9. Citation-free sentences in the introduction. Nearly every example carries a bracket.
10. Lists or bullets in the text, except an enumerated "(i) … (ii) … (iii)" inside a sentence.
11. Long methods in the main text of a letter (at most 2–3 sentences there, everything else in the SI).
12. Jargon from the code (variable names, file names, internal labels such as χ_HI). He uses physical names ("hydrodynamic susceptibility χ").

---

## Checklist: making a draft read like Tyler (15 items)

1. **Title:** a 5–10 word claim sentence or "X in active nematics". No colon. Paradox or alliteration if it comes naturally.
2. **Abstract** (≤ 150 words) in five moves: context fact → known "but" interplay → "Using mesoscale simulations, we … and find … *striking* …" → one sentence per regime or mechanism → "Our results reveal how … fundamentally shapes …".
3. **Opening:** start with biology or active materials and a cited list of examples ("Examples include … [2–4], … [5,6] and … [7–10]"). "Defects act as biological hotspots" is the kind of line he uses.
4. **Introduction arc:** passive analogue (anchoring-induced defects) → active analogue (energy injection, self-motile +1/2) → gap ("…remains uninvestigated", "This represents an unexplored avenue…") → "In this manuscript, we investigate … We uncover …".
5. **Name the phenomena:** "We refer to … as …" or "we dub/term …". Use the names consistently afterwards.
6. **Method in the main text:** two sentences ("The coarse-grained mesoscale simulation technique Multi-Particle Collision Dynamics (MPCD; § S1) is used to model…"; "The nematic MPCD fluid is given extensile activity by including a local active stress α ≥ 0, resulting in an active length scale ℓ_α ∼ (K/α)^{1/2}… [Hemingway]"). Everything else goes to the SI using the Commun. Phys. template ("Results are reported in MPCD units…").
7. **Define a dimensionless control number** and read it geometrically ("A compares … to …"). Then report results against it ("when A > 1, the colloid is large compared to…").
8. **No `\paragraph*` heads in the PRL body.** Each paragraph opens with a one-line claim and then walks the panels in order: (Fig. 2(a)) → (Fig. 2(b)) → movie.
9. **Call-out format:** APS "Fig. 1(a)", "[Fig. 1(a); Movie S1]" when nested, SI as "(§ S3; Fig. S5(a))". Point to a movie in nearly every results paragraph.
10. **Mechanism paragraph:** set up the naive expectation ("one might suppose…"), overturn it ("Surprisingly, … would imply the opposite…"), then reveal ("It is by this very mechanism that …: …").
11. **Voice:** we/present tense. Use *Indeed, Thus, As such, Likewise, Crucially, In contrast, However* as connectors. Use em-dashes for appositives and semicolons for paired clauses, with a handful of vivid adjectives (*striking, profound, rich*). No stacked hedges.
12. **Captions:** a bold claim sentence as the title, panel-by-panel definitions, the error convention once, and a final take-home sentence.
13. **Numbers:** "≃ 0.67", times in δt, scaling with ∼. Uncertainty only in captions or SI tables. Parameters by physical name (activity α, hydrodynamic susceptibility χ, mean-field potential U, rotational friction γ_R, tumbling parameter λ, Frank constant K).
14. **Close** with a lineage paragraph ("There is a rich history of … Our results begin to extend this understanding to …"), then one limitation sentence plus a generalisation, ending with "…opens the door to… / ultimately paving the way for…" and an experiment or biology outlook.
15. **Back matter:** American spelling. The acknowledgments are "We acknowledge useful discussions with …" + the verbatim ERC 851196 sentence + the CC-BY open-access sentence + Benjamin's Chilean funding (to fill). Affiliations as in §10, with one consistent spelling of "Benjamin/Benjamín".
