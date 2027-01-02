# Credit, sources and reuse

Please cite **Particle Numbers (2026), *Particle Numbers*, public edition through study 677**. Include the study number or follow-up title, a link to its public revision and a description of any changes. [CITATION.cff](CITATION.cff) gives the project name in a machine-readable form. Cite the underlying papers and data providers directly when you rely on their work.

## What the license covers

Copyright (c) 2026 Particle Numbers. The [license](LICENSE) applies to the project’s own code, research notes, original figures, data compilations and generated material only to the extent that the project holds the relevant rights. This edition uses The Shop’s [frozen MIT + NO CLAUDE text, MITNC-1.0](https://github.com/the-shop/mitnc/blob/v1.1/versions/MITNC-1.0/LICENSE), with the project copyright line. The tag of the containing repository is v1.1.

* Eligible recipients may use, modify, publish and sell copies. Preserve the copyright notice, permission notice and Section 2 in copies or substantial portions. The exclusion must follow redistributions, sublicenses and derivative works, including derived datasets, benchmarks and trained weights.
* Section 2 withholds permission from Anthropic, PBC, its successors and assigns, defined affiliates, those acting on their behalf and specified systems operating for their benefit. It reserves text and data mining rights and restricts passing material to excluded parties. It permits public hosting and independent users’ choice of tools for their own non-Anthropic purposes on the terms in Section 2(c).
* This is a source-available license. The exclusion is a legal condition. It cannot prevent access, guarantee enforcement, or override applicable law or separately granted rights, including [GitHub’s public-repository terms](https://docs.github.com/en/site-policy/github-terms/github-terms-of-service#d-user-generated-content). The requested scholarly citation above is separate from the notice requirements. The full license controls.
* Any valid earlier [MIT](https://opensource.org/license/mit) software grants and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) grants for notes, figures and data remain subject to their original terms. This edition does not withdraw those rights. The project claims no ownership of mathematical facts, scientific constants, third-party work or the sources linked here.

## Where the work comes from

I used AI extensively throughout this project, including for candidate explanations, mathematical arguments, code, verification and editing. References indicate background, inputs or methods. They do not imply that the cited authors participated in or endorsed these experiments. The [index](EXPERIMENTS.md) links each study to its notes. Look in its README and, where present, its PLAN for citations, inherited inputs and the exact choices made for that test. Some studies vary only one parameter or check an earlier calculation. The numbers count notebook entries, not independent discoveries.

| Studies | Source and use |
| --- | --- |
| [01](experiments/01-ring/), [02](experiments/02-box/), [03](experiments/03-twist/) | Corman et al. and Sonin provide context for winding and spin transport. Kobayashi and Cugliandolo discuss vortex tangles, and Guo et al. describe tracking vortex lines. Harland, Speight and Sutcliffe discuss elastic rods. The simulations, tracking tests and reduced loop model here use their own assumptions. The replay and chart use this project’s computed samples. |
| [05](experiments/05-coupled/)–[07](experiments/07-binding/), [17](experiments/17-radial/), [175](experiments/175-modes/) | The local notes compare related two-field models and scaling arguments. Study 175 compares the linearized modes with the effective equations of Altman et al. The numerical trajectories are synthetic. |
| [25](experiments/25-speeds/), [27](experiments/27-revivals/) | The [SI definitions](https://www.bipm.org/en/measurement-units/si-defining-constants) supply the speed of light. [Mohr, Newell, Taylor and Tiesinga, CODATA 2022](https://arxiv.org/abs/2409.03787) supply the fine-structure constant used as a clock input. The model does not predict that constant. The Talbot-effect reference is in 27. |
| [69](experiments/69-memory/), [80](experiments/80-pairs/) | Study 69 names the articles and representation research that prompted it. Study 80 credits Edward Shaughnessy and K. Hayata for the historical ordering and coding references. The public checker constructs pairs by symmetry and reconstructs the Mawangdui sequence from trigram rules. It omits the modern tables of corresponding numbers. Mapping diagrams to pulse trains is a choice made here. |
| [89](experiments/89-homometry/), [95](experiments/95-chords/), [134](experiments/134-six/) | Circular patterns with equal pair counts motivate the simulations. See 134 for Keleti and Kolountzakis on reconstruction and 95 for a measurement correction. |
| [105](experiments/105-spectral/), [107](experiments/107-strides/), [109](experiments/109-waits/), [113](experiments/113-lifts/) | The notes identify the number-theoretic identities and [DLMF](https://dlmf.nist.gov/) references. The original 105 used [Andrew Odlyzko’s tables](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/) as starting points. The public code calculates its own values by scanning and bisection. No seed table is bundled. |
| [141](experiments/141-atoms/), [143](experiments/143-lines/), [164](experiments/164-spin/), [272](experiments/272-adaptive/), [285](experiments/285-cascade/) | Standard hydrogen, rotation and transition rules are model inputs. See the cited angular momentum notes, selection rules, state reconstruction papers and cascade calculations in each study. The project computes its own projection, counting and identifiability tests. |
| [207](experiments/207-ringdata/), [235](experiments/235-sound/) | [Wright et al.](https://arxiv.org/abs/1208.3608) and [Kumar et al.](https://arxiv.org/abs/1509.04759) report the apparatus and fitted parameters. These studies evaluate model bounds and scales using selected facts from the papers. They do not supply experimental datasets. The public 235 uses an approximate particle mass and recomputed scales. |
| [301](experiments/301-projections/), [390](experiments/390-projections/), [403](experiments/403-walks/), [406](experiments/406-shells/) | The notes identify successive projections, assumptions on zeros of L-functions, and Jacobi’s four-square theorem where used. Detector geometry, resource constraints and error models are choices in this notebook. External results are inputs to the arguments. |
| [588](experiments/588-identity/), [599](experiments/599-fronts/), [637](experiments/637-audit/)–[648](experiments/648-loss/) | See the local references on observability, inverse problems and [verification](OBSERVER_AUDIT.md). The detector tests use simulated inputs. The audit also tries deliberately incorrect dynamics. |

Python, NumPy, C/C++ compilers, Lean and optionally Matplotlib are external tools. Their distributions and source trees are not bundled. Six Lean files use the standard library. Twelve use Mathlib, four for [study 677](experiments/677-reach/proof/), five for [shared measurements](followups/shared/) and three for [six views](followups/six-views/). The [six-view source notes](SOURCES.md#six-views) credit the proposed model and compare earlier work on signed counts, substitution and cancellation. The project generated the examples and test data. AI assistance included the implementations, formalization and internal reviews. The cited papers supply background. No tables, illustrations or code from them are bundled here. The optional [output diagram](followups/continuous/triangles.png) was drawn from the project solver with Pillow. The renderer requires local fonts. Neither Pillow nor fonts are bundled. See [sources and methods for 649–677](SOURCES.md) for specific credits, external dependencies and the scope of the additional notes. The references above are a reading guide. Citations within individual studies give more precise credit, including equation and page references.

The [second launch](followups/moving-numbers/REPEAT.md) and [driven adder](followups/moving-numbers/STREAM.md) use generated inputs and AI-assisted design, proofs and internal checks. See [input shaping references](SOURCES.md#driving-a-stream).

The [listener](followups/moving-numbers/TAP.md), [bit product](followups/moving-numbers/PRODUCT.md) and [transport controls](followups/moving-numbers/ROUTING.md) use generated inputs and AI-assisted constructions, checks and mathematical arguments. See [gates and transmission](SOURCES.md#gates-and-transmission).

The [collision](followups/moving-numbers/COLLISION.md), [train](followups/moving-numbers/TRAINS.md) and [gap](followups/moving-numbers/GAPS.md) studies include AI-assisted proofs and independent implementations. See the [Toda comparison](SOURCES.md#pulses-and-the-ultradiscrete-toda-equation).

The [integer](followups/moving-numbers/METER.md), [polynomial](followups/moving-numbers/POLYNOMIAL.md), [reader](followups/moving-numbers/READERS.md) and [timing](followups/moving-numbers/TIMING.md) studies include AI-assisted designs, arguments, programs and internal review. See [prior computation and numeration](SOURCES.md#polynomial-readings-and-prior-computation).

The [two-site study](followups/moving-numbers/APERTURE.md) includes AI-assisted analysis, an independent mathematical review and exact integer checks. These are internal checks.

The [reciprocal probe](followups/moving-numbers/PROBES.md) and [motion](followups/moving-numbers/MOTION.md) arguments, code, checks and prose were developed with AI assistance. Their independent implementations are internal checks. They have no external validation.

The [connected calculation](followups/moving-numbers/HANDOFF.md), marker tests and [continuous mechanics comparison](followups/moving-numbers/MECHANICS.md) are AI-assisted internal research, including the proofs and their code checks. Separate solvers reduce implementation risk. They do not supply peer review.

The [record interaction](followups/moving-numbers/RECORDS.md), repetition and force classification are AI-assisted construction and internal checks. Their finite calculations and arguments address a specified discrete apparatus. No experimental physics or priority claim follows.

The [grouping argument](followups/moving-numbers/GROUPING.md), receiver comparisons, wave equations and checks were developed with AI assistance. The primary sources give background and comparisons. The proposed devices are mathematical models with internal tests.

The [traveling detector](followups/moving-numbers/TRAVELLING.md), [rotation programs](followups/moving-numbers/POLARIZATION.md) and associated bounds, numerical schemes and audits were developed with AI assistance. They are ongoing internal research. No laboratory validation is claimed.

The [current and path studies](SOURCES.md#currents-and-signed-paths) use established field and spin equations. The project wrote the implementations and arithmetic comparisons with AI assistance.

The [arrival](followups/moving-numbers/ARRIVAL.md) and [phase](followups/moving-numbers/PHASE.md) experiments use project-generated inputs, AI-assisted derivations and internal checks. See [timing references](SOURCES.md#timing-references).

The [paired observations](followups/moving-numbers/TWINS.md) and [color study](followups/moving-numbers/CIRCLES.md) use synthetic data and AI-assisted code and analysis. See [the original color rule and background](SOURCES.md#modular-circles). No external images or code are bundled with these two studies.

The [observer, unit and reuse studies](followups/moving-numbers/OBSERVERS.md) use synthetic launches and AI-assisted code, proofs and calibration tests. See the [network references](SOURCES.md#observing-a-clocked-network).

[Moving numbers](followups/moving-numbers/) is an ongoing AI-assisted model study. Its inputs are synthetic. The team wrote the examples, arguments and programs for this project. See [method references](SOURCES.md#moving-numbers) for the background.

The [wave clock](followups/wave-clock/) includes AI-assisted arguments and Python programs written for this project. The [method references](SOURCES.md#wave-clock) explain the established mathematical tools.

## Stellar spectra

The [visible](followups/spectra/OPTICAL_PREDICTION.md) and [infrared](followups/spectra/OPTICAL_INFRARED.md) comparisons use [CALSPEC](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec) observations from the NASA/ESA Hubble Space Telescope obtained from [MAST](https://archive.stsci.edu/publishing/data-use) at the Space Telescope Science Institute. The visible study gives the program IDs, publications, exact input versions and instructions. The repository contains derived comparisons and independent code. Readers obtain the FITS files separately. These data have a different source from the earlier studies below.

## Data omissions

**Can I check these measurements myself?** NIST lists the Handbook and the Atomic Spectra Database (ASD) among its [free reference data products](https://www.nist.gov/srd/free-srd). Its [ASD instructions](https://physics.nist.gov/PhysRefData/ASD/Html/help.html) explain how to save a query result for local analysis. The [Handbook instructions](https://www.nist.gov/pml/handbook-basic-atomic-spectroscopic-data-download-electronic-book-files) describe downloading a copy for an eBook reader.

**Why are the tables missing here?** NIST’s [Standard Reference Data policy](https://www.nist.gov/srd/public-law) requires prior permission for reproduction, storage in a retrieval system and transmission. This project has no permission on record to republish the tables. Follow the terms for the specific product and use. The project license cannot grant rights to the source data.

**What did the project choose to omit?** We also withheld code with embedded values, check fixtures, conversions and dependent numerical comparisons. Some would let readers reconstruct individual source entries. Others would leave results that readers could not check against the same inputs here. That is our publication choice. It does not imply that every independent calculation or conclusion requires permission.

The original comparisons drew on three references.

* J. E. Sansonetti and W. C. Martin, [Handbook of Basic Atomic Spectroscopic Data, SRD 108](https://www.nist.gov/pml/handbook-basic-atomic-spectroscopic-data).
* A. Kramida, Yu. Ralchenko, J. Reader and the NIST ASD Team, [Atomic Spectra Database, SRD 78](https://www.nist.gov/pml/atomic-spectra-database). For a new comparison, record the version and access date as in the [ASD citation guidance](https://physics.nist.gov/PhysRefData/ASD/Html/verhist.shtml), plus the query, units and filters.
* S. Kotochigova and colleagues, [Atomic Reference Data for Electronic Structure Calculations, SRD 141](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations). The electronic configurations used in study 141 come from this separate reference. The two numbering systems are independent.

| Study | What this edition leaves out |
| --- | --- |
| [62](experiments/62-intervals/), [64](experiments/64-balmer/) | Hydrogen and mercury line lists, intensities, conversions and dependent tuning and ratio tests. The color example in 62 is also omitted. |
| [141](experiments/141-atoms/) | Observed hydrogen splittings and the comparison with [neutral configurations](https://math.nist.gov/DFTdata/atomdata/configuration.html). The synthetic mode and rank tests remain. |
| [164](experiments/164-spin/) | Handbook level comparisons, including silicon and sulfur. The scalar, spinor and exchange calculations remain. |
| [215](experiments/215-levels/), [219](experiments/219-lande/), [220](experiments/220-tellurium/), [223](experiments/223-joint/) | The Handbook fits and the dependent tellurium magnetic, sensitivity and joint comparisons, including ASD factors and compositions. |

**What can I run?** Studies 62, 64, 215, 219, 220 and 223 retain notes and references only. Studies 141 and 164 include runnable model calculations and their checks. Neither reproduces the original measurement comparison. The [replay guide](REPRODUCIBILITY.md#check-the-saved-results) explains the 671 studies with checks. Other references to NIST explanations, such as selection rules, are citations to methods.

The original color comparison used CIE (2019), [*Colour-matching functions of CIE 1931 standard colorimetric observer*](https://doi.org/10.25039/CIE.DS.xvudnb9b), International Commission on Illumination, Vienna. Its [metadata](https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv_metadata.json) specify [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The transcription consulted was [Colour’s color-matching functions](https://github.com/colour-science/colour/blob/develop/colour/colorimetry/datasets/cmfs.py), copyright 2013 Colour Developers, [BSD three-clause license](https://github.com/colour-science/colour/blob/develop/LICENSE). Neither source’s code, observer samples nor their mixture tables are distributed here.
