# Sources and methods for studies 649–677

[Attribution and terms](ATTRIBUTION.md) · [Index](EXPERIMENTS.md) · [Follow-up guide](FOLLOWUPS.md)

Particle Numbers prepared the models, programs, derivations, tests and tables here with substantial assistance from ChatGPT and Codex. Some tests start from an exploratory proposal or a result already seen during planning. The plans are project records, without independent preregistration. A separate implementation or a second derivation here is still work by the same project.

The additional tables come from generated inputs, enumerations and simulations. No third-party measurement tables are needed for these studies. The notes below distinguish project dependencies and methods from later comparisons suggested by a literature review. A reference provides context for the step named, without implying that its authors tested these examples. Credit the original sources when reusing their work.

## Noise, evidence and memory

The [adaptation guide](ADAPTATION.md#background-and-reproduction) discusses [Glaze, Kable and Gold](https://pmc.ncbi.nlm.nih.gov/articles/PMC4584511/) on accumulating evidence in changing environments and [Tanaka et al.](https://arxiv.org/abs/1808.04962) on physical reservoirs. The project supplies its noise distributions, receiver dynamics and decision costs. [Monte and Said](https://www.microsoft.com/en-us/research/wp-content/uploads/2010/06/BoundedMemory.pdf) provide a useful comparison for posterior bounds from repeated strong signals.

### Study 649

[One rule](experiments/649-universal/) reuses the error laws of [647](experiments/647-decoder/) and the wave model and replay routines from [632](experiments/632-contrast/). The shared-score lookup is a project construction.

### Study 650

[Conflicting decisions](experiments/650-evidence/) replaces those laws with a designed pair and enumerates likelihoods. The hidden-state update follows the evidence model above.

### Study 651

[History](experiments/651-history/) combines the task in 650 with 632’s solver and a linear comparison. An external decoder recovers the stored differences.

### Study 652

[Rotation](experiments/652-rotation/) uses [646’s free period](experiments/646-phase/) and 632’s dynamics. Compare with the simpler cubic decision rule in the study.

### Study 653

[Switching](experiments/653-switching/) changes the hidden law during 650’s task. The parity rule is compared with a filter given the switching probability.

### Study 654

[The pointer](experiments/654-pointer/) adds a designed oscillator to the 632 model. The simulator and trajectory check reuse 632. The schedule and feedback are supplied.

### Study 655

[History bounds](experiments/655-window/) propagate probability masses for 654 under stated error budgets. Study 659 checks the premises for the receiver.

### Study 656

[Unlabeled inference](experiments/656-unlabeled/) inverts the task’s label mixture and tests generated noise laws. This is an inference benchmark.

### Study 657

[Feedback](experiments/657-feedback/) changes the order of reading and writing in 654 and uses 632’s dynamics. The notes retain a failed refinement test and the correction.

### Study 658

[Switch limits](experiments/658-ceiling/) use posterior odds and strongest signals, as in the evidence comparisons above. The cutoffs depend on what the reader sees and when it acts.

### Study 659

[Enclosures](experiments/659-enclosure/) use interval bounds on the receiver from 654 for the input budgets in 655. The integer checks support a written argument.

## Finite readers and changing rates

[Hellman and Cover](https://isl.stanford.edu/~cover/papers/paper020.pdf) studied randomization and memory in hypothesis testing. [Berg, Shayevitz and Ordentlich](https://arxiv.org/abs/2005.07445) analyze deterministic memory for fixed hypotheses. Compare also the runs machine in the [survey by Berg, Ordentlich and Shayevitz](https://arxiv.org/abs/2312.15225). Here the hidden state can switch and the reader predicts before updating. The [memory guide](FORGETTING.md) gives the exact information limits. [Wilson, Nassar and Gold](https://pmc.ncbi.nlm.nih.gov/articles/PMC2966286/) provide context for learning change rates.

### Study 660

[Counting evens](experiments/660-counter/) uses 650’s task with parity-only updates. The finite transition tables and comparisons with 655 and 658 are project calculations.

### Study 661

[Delayed read](experiments/661-delayed/) applies 655’s history accounting to 657’s delayed schedule, with 654 as control.

### Study 662

[Four states](experiments/662-cutoff/) extends 660 using deterministic state graphs and exact stationary weights. The cutoff concerns the specified long-run decision score.

### Study 663

[Randomized update](experiments/663-coin/) tests a project proposal for the 662 comparison. Fresh independent random bits are an input resource. See Hellman and Cover above.

### Study 664

[Volatility](experiments/664-volatility/) asks whether a fixed switching rate can be identified from parity records. It separates this inference problem from the decision task in 663.

### Study 665

[Fluctuations](experiments/665-fluctuations/) replaces 663’s coin with oscillator draws. See the [Caltech classical ensemble notes](https://www.its.caltech.edu/~mcc/Ph127/a/Lecture_7.pdf) and the [OpenMM thermostat comparison](https://docs.openmm.org/7.4.0/userguide/theory.html). Refreshing the whole mode is a project assumption.

### Study 666

[Randomized state bounds](experiments/666-flux/) extends 663 using transition flows. Compare the deterministic family in 673. A cutoff for any gain does not optimize its size.

### Study 667

[Changing retention](experiments/667-switchboard/) uses changing rates and compares supplied averaging rules with Bayesian and calibrated fixed alternatives. See Wilson et al. above. The main prediction failed.

### Study 668

[Controlled loss](experiments/668-attenuator/) implements a version of 667 with oscillators, using the saved [654 inputs](experiments/654-pointer/tests.csv) and [659 bounds](experiments/659-enclosure/tests.csv).

### Study 669

[Calibration](experiments/669-tuning/) tunes the comparison with the changing reader on separate training streams. The fixed rule is a serious alternative.

### Study 670

[Bursts](experiments/670-bursts/) compares persistent rates with independent redraws at the same mean. It changes the switching assumptions behind 663.

### Study 671

[Two timescales](experiments/671-timescales/) changes the drive and rates from 667–668. It again reads the 654 and 659 tables. The earlier negative result stands.

### Study 672

[Replication](experiments/672-replication/) freezes 671’s settings, uses 48 new seed groups and the same two source tables. The comparison with matched thresholds and the linear receiver matters for interpreting any apparent gain.

### Study 673

[Deterministic bounds](experiments/673-basin/) generalize the parity restriction of 662. Compare the randomized updates of 666 and the finite-memory literature above.

## Winding and prediction

### Study 674

[Multiplication](experiments/674-closure/) combines [58](experiments/58-multiplication/) with [201’s free equation](experiments/201-movies/). [Horstmeyer and Atay](https://arxiv.org/abs/1607.01237) discuss when a reduced description closes under a flow. [Robinett](https://arxiv.org/abs/quant-ph/0401031) reviews revivals. Compare Bohl’s classical trinomial count as presented by [Theobald and de Wolff](https://www.math.uni-frankfurt.de/~theobald/publications/trinomials.pdf). Check the frequency support of the product at each step.

### Study 675

[Coherent addition](experiments/675-masks/) uses a symmetry of a two-sine pair and a fractional revival. [Shkarin](https://arxiv.org/abs/1209.1225) discusses Pauli pairs. [Bourgain and Kozma](https://arxiv.org/abs/math/0612192) compare different present degrees of continuous unit-valued functions. The project starts with equal degrees and variable radii. The separate mask lower bound is an instance of one-way INDEX, as in [Roughgarden’s lecture](https://timroughgarden.org/w15/l/l2.pdf). The reference, slots and ability to choose a mask are supplied.

### Study 676

[Sector predictions](experiments/676-sectors/) use the half-circle coding studied by [Günter Rote](https://page.mi.fu-berlin.de/rote/Papers/abstract/Sequences%2Bwith%2Bsubword%2Bcomplexity%2B2n.html), including his correction on rotation direction. For the phase statistic see [study 97](experiments/97-bispectrum/) and [Bendory et al.](https://arxiv.org/abs/1705.00641). The clock, known carrier and family of waves limit the prediction.

### Study 677

[Range](experiments/677-reach/) uses polynomial root counting and parity of the free phases. The [short proof](experiments/677-reach/proof/NOTE.md#scope-and-related-results) credits Orloff, Taylor, Borcea and Brändén, and Hare and Jankauskas and explains the differences in scope. The project developed the explicit witnesses, comparisons and [formal statement](experiments/677-reach/proof/) in this model. The proof uses Lean and Mathlib, including covering spaces, homotopy lifting and polynomial factorization. The library and compiler are separate dependencies. The coefficient norm estimate applies only to 675’s combined two-sine launch.

## Follow-up methods

* [Common observations](followups/waves/) and [clock audit](followups/clock/) build on 201, 675 and 677. [Shkarin, Lemma 4.1](https://arxiv.org/abs/1209.1225) gives the magnitude and autocorrelation conditions. [Beinert and Plonka](https://arxiv.org/abs/1604.04493) describe the reciprocal-root choices and exceptional ambiguities. A close comparison for sign factors on separated spectral copies is [Novikov and Xu](https://arxiv.org/abs/2604.25662). Their extra conditions for excluding trivial symmetries must be checked separately. These precedents concern the launch ambiguity. The [Lean follow-up](followups/shared/) combines the sign factors with a different fixed grid and an argument by deformation. It reuses the four formal sources in 677. Its interval theorem leaves the explicit estimates in the written notes outside the formal proof.
* [Clocked loops](followups/loops/) use a signed contour comparator from an earlier Particle Numbers loop study. Nearby phase unwrapping follows [Itoh’s condition](https://pubmed.ncbi.nlm.nih.gov/20396058/). See [Xiao and Boyd](https://stanford.edu/~boyd/papers/pdf/fastavg.pdf) and [Xiao, Boyd and Lall](https://web.stanford.edu/~boyd/papers/avg_metropolis.html) for averaging. The ideal contact counts joint returns. Compare [Hungerbühler and Wasem, Lemma 1.1](https://arxiv.org/abs/1808.09690) on winding from simple zeros. The finite mixing and sampling budgets still need their own estimates.
* [Logic](followups/logic/) combines the eleven-mode example with that clocked contact. The [four-NAND XOR circuit](https://www.engr.newpaltz.edu/~bai/CSE45230/ch02.pdf#page=43) is standard. The project tests the wave interface and its controls. The [stationary receiver](followups/spatial/) reuses the loop inputs and replaces timed coincidence with spatial alignment. Its tables, exact checks and settlement tests concern a different device.

## Logic and timing

* [Three-arrow adder](followups/triangles/). The earlier [sampled gates](followups/logic/) and [spatial receiver](followups/spatial/) supplied the question and the local update rules. An exploratory project calculation supplied the two bias placements and target counts. The AI-assisted tests compare both placements and connect the gates. The [ripple-carry architecture](https://computationstructures.org/notes/tradeoffs/notes.html) and Boolean operations are standard. The acknowledgment protocol draws on [Ivan Sutherland’s transition signaling](https://arc.cecs.pdx.edu/wp-content/uploads/2023/04/Sutherland_Micropipelines_TuringAward_ACM_1989.pdf#page=4). The study uses one outstanding request and explicitly tests corrupted tags.
* [Continuous interaction](followups/continuous/). The project uses [half-angle identities](https://mathworld.wolfram.com/Half-AngleFormulas.html) to combine adjacent rotations and a designed output triangle to select a Boolean rule. Compare the earlier [multiplication study](experiments/674-closure/). The pointwise obstruction in the [mathematical note](followups/continuous/MATH.md#8-an-obstruction-for-purely-pointwise-continuous-gates) uses standard winding and the product property of fundamental groups. See [Allen Hatcher, Algebraic Topology, Chapter 1](https://pi.math.cornell.edu/~hatcher/AT/AT..pdf#page=43). These references identify established methods and background. The project generated the trial data and [diagram](followups/continuous/diagram.py) from its own equations.

## Six views

The [one-lane follow-up](followups/six-views/) asks the [replacement question](SHADOWS.md) about a different representation. The owner asked about one preparation and removing a reference lane. Earlier project models supplied the two branches, flat guides, six label pairs and a second lane used to subtract a baseline. A separate project example supplied the rule for copying the approached face. An AI proposal combined these ingredients. The one-lane tests retain both guides and put sign multiplication in the interaction.

The [derivation](followups/six-views/MATH.md) uses modular arithmetic, signed counting, distributivity and induction on finite expressions. These references give background and comparisons for the model.

* **Putting equal values into a larger calculation.** In [Burris and Sankappanavar, *A Course in Universal Algebra*, II §5, Definitions 5.1–5.2](https://people.math.sc.edu/mcnulty/alglatvar/burrissanka.pdf#page=54), an equivalence compatible with the operations is a congruence. Here two lists are equivalent when their signed totals agree. The proof checks compatibility with completed probes only.
* **Counting with signs.** [Wright and Dixon, *The Poincaré-Hopf Theorem*, §1](https://public.websites.umich.edu/alexmw/PoincareHopf.pdf#page=1) explain degree using local signs at regular preimages. For winding on a circle and on a product of circles, see [Hatcher, Theorem 1.7](https://pi.math.cornell.edu/~hatcher/AT/AT..pdf#page=38) and [Proposition 1.12](https://pi.math.cornell.edu/~hatcher/AT/AT..pdf#page=43). The detector here selects labelled pairs. The direct lap calculation supplies its count. The height test, faces, boundary convention and handling of repeated events are choices of the model.
* **The seventh reading.** The expression a+b−ab is an instance of [Di Nasso, *Infinite monochromatic patterns in the integers*, Definition 4.2](https://arxiv.org/pdf/2105.09541#page=13) with parameters (−1, 1). In particular, 1−(a+b−ab) = (1−a)(1−b). Here it tests which branches a detector kept.
* **Removing opposite signs.** [Richardson, §I](https://warwick.ac.uk/fac/cross_fac/zeeman_institute/staffv2/richardson/publications/ri1997.pdf#page=1) studies two velocities on an infinite line with initially separated species. [Capcarrère, Sipper and Tomassini, Lemma 4](https://www.moshesipper.com/pubs/density_ca.pdf#page=2) use a meeting argument for opposite blocks on a binary ring. Our separate eight-tick argument assumes all available opposite pairs cancel, even between cells and in simultaneous groups.

Particle Numbers generated the test marks. The AI-assisted work includes the model, formalization, comparisons and controls. The [decoder](followups/six-views/decoder.py) shares the grid walk with [sweep.py](followups/six-views/sweep.py). The [rational replay](followups/six-views/lane.py) uses a different implementation. [Lean and Mathlib](experiments/677-reach/proof/README.md#replay-from-source) are external dependencies. These checks and the literature comparison are internal. They establish no priority or independent validation.

The [project license and prior grants](ATTRIBUTION.md#what-the-license-covers) apply as stated there. External papers, software and research data remain with their respective rights holders.

## Observing a clocked network

[The observer study](followups/moving-numbers/OBSERVERS.md) uses a graph symmetry to identify information that a group of sites cannot reveal. Its grouped simulation counts neighbors in each class and checks the counts exactly. Both ideas have established precedents.

- Whalen, Brennan, Sauer and Schiff, [Observability and Controllability of Nonlinear Networks: The Role of Symmetry](https://arxiv.org/abs/1307.5478).
- Neuberger, Sieben and Swift, [Invariant Synchrony Subspaces of Sets of Matrices](https://arxiv.org/abs/1908.05797), on synchrony and equitable partitions.

The permutation, integer simulations, sensor choices, specified error tests and return controls here are project calculations. The articles provide background. Neither paper validates this particular device.

## Moving numbers

The [experimental calculation](followups/moving-numbers/) uses two-cell cyclic convolution, its two real Fourier readings and the classical expression of a product as a signed sum of cubes. The [derivation](followups/moving-numbers/MATH.md) expands the identities directly.

- Carlini, Catalisano and Geramita, [The Solution to Waring’s Problem for Monomials](https://arxiv.org/abs/1110.0745), give general results on decomposing monomials into powers of linear forms.
- Omidvar and Serra-Garcia, [Synthesis of mass-spring networks from high-level code descriptions](https://arxiv.org/abs/2511.17588), study mechanical computation compiled from a description of a task.
- Parsa and colleagues, [Universal Mechanical Polycomputation in Granular Matter](https://arxiv.org/abs/2305.17872), use different frequencies to read two logic operations from one simulated grain.

These comparisons put the design in context. The signed launch pattern, fixed clock, bounds and controls here are project calculations. The network is an abstract discrete system. We have no hardware results or priority claim.

## Driving a stream

The [repeat experiment](followups/moving-numbers/REPEAT.md) uses the earlier multiplier. The [driven adder](followups/moving-numbers/STREAM.md) uses its rounded edge rule in a different graph. Shaping a command to cancel further vibration is established. See Singer and Seering, [Preshaping Command Inputs to Reduce System Vibration](https://doi.org/10.1115/1.2894142), and the [two-impulse explanation](https://repository.gatech.edu/server/api/core/bitstreams/1cff79e5-4161-41e0-baa0-5eb895ad3a3b/content#page=62) in the Georgia Tech repository. Here the two pushes act on the second difference of each symbol stream. The graph, integer ranges, replay and counterexamples are project calculations. There is no priority or physical implementation claim.

## Gates and transmission

[Smith, 2004](https://arxiv.org/abs/physics/0407032) treats the equivalence of digital waveguide and finite difference descriptions. Our [path](followups/moving-numbers/ROUTING.md) recovers the elementary traveling wave equation on the gaps it visits. The [2026 nanomechanical logic preprint](https://arxiv.org/abs/2605.26319) highlights regeneration of signal levels and controlled coupling as engineering requirements. Our exact integer examples do not demonstrate those physical tolerances.

## Pulses and the ultradiscrete Toda equation

The clipped recurrence in [the train proof](followups/moving-numbers/TRAINS.md) transforms into the equation of [Matsukidaira and colleagues, equation 12](https://hakotama.jp/laboratory/works/public/97msttt.pdf#page=3) and [Nagai, equation 7](https://arxiv.org/pdf/0804.2324#page=2) at parameter one. This is an identification of an equation under specific conditions. It gives no priority claim for our representation or physical evidence for the model.

## Polynomial readings and prior computation

[Kung on systolic convolution, section 3](https://www.eecs.harvard.edu/~htk/publication/1984-kung.pdf#page=9) and [Squier and Steiglitz on particle arithmetic, figure 5](https://content.wolfram.com/sites/13/2018/02/08-5-1.pdf#page=7) describe existing ways of bringing data together to compute products. We compare mechanisms in [the polynomial study](followups/moving-numbers/POLYNOMIAL.md). The elementary classification of [readers](followups/moving-numbers/READERS.md) uses the substitution principle illustrated by [Leinster's notes](https://www.math.mcgill.ca/darmon/courses/24-25/algebra4/leinster.pdf#page=37). See [Gilbert on negative bases](https://www.math.uwaterloo.ca/~wgilbert/Research/GilbertNegBases.pdf) for established numeration results.

## Mechanical interpretation

[Marsden and West, Discrete mechanics and variational integrators](https://authors.library.caltech.edu/records/1h96d-ymc40) review discrete variational principles and momentum. The [motion balance](followups/moving-numbers/MOTION.md) here is a direct sum for a specified discrete update. The paper does not establish this model as a physical law.

## Wave transport and mechanical time

[Smith](https://arxiv.org/abs/physics/0407032) compares digital waveguides and finite differences on the ideal string. [Hairer, Lubich and Wanner](https://www.math.mcgill.ca/gantumur/docs/down/gniverlet.pdf) cover the Störmer–Verlet method. [UConn numerical analysis notes](https://www.phys.uconn.edu/~rozman/Courses/m3510_19f/downloads/runge-kutta.pdf) give the Runge–Kutta comparison method. The discrete calibration and the launch-specific bounds are internal experiments.

## Meeting positions, observation and convolution

[Bartoszek, Domsta and Pułka](https://link.springer.com/article/10.1007/s40840-017-0575-8) study the noisy midpoint operation on measures. [Analysis notes on convolution](https://fenix.tecnico.ulisboa.pt/downloadFile/2815368242416196/Notas_AR_2425_Ineq_convol_fenix.pdf#page=5) give the background for the grouping proof. [Kino](https://patents.google.com/patent/US3816753A/en) describes an acoustic convolver. [On-chip nonlinear photodetection](https://www.nature.com/articles/s41467-026-74291-7) provides a comparison for spatially resolved optical autocorrelation. Neither physical example verifies the present arithmetic models. Further references on wave impedance and the Heisenberg group appear in the individual notes.

## Traveling records and rotations

[Atanasov, Furlan and Hadjiivanov](https://arxiv.org/pdf/hep-th/0311170#page=2) describe classical factorization of opposite traveling group fields. [Ambainis and Freivalds](https://arxiv.org/abs/quant-ph/9802062) give a related finite automata perspective on rotations. [University of Michigan data science notes](https://socr.umich.edu/DSPA3/DSPA3_notes/DSPA3_03_LinearAlgebra_MatrixComputing_Regression.html) cover singular values of a shear. The wave probes and resource limits here are internal tests with their own assumptions.

## Currents and signed paths

[Rajeev and Ranken](https://arxiv.org/pdf/1603.08256#page=2) and [Curtright and Zachos](https://arxiv.org/abs/hep-th/9401006) give the field theory behind the [current test](followups/moving-numbers/CURRENTS.md). On unit steps the [discrete rule](followups/moving-numbers/SPINS.md) is [Krajnik and Prosen's two-spin propagator](https://arxiv.org/pdf/1909.03799#page=3) after a sign, parameter and ordering change. [Hambly and Lyons](https://annals.math.princeton.edu/2010/171-1/p02) give a broader account of path signatures. Our finite observation does not classify all paths.

## Three coefficients

Truncated polynomial multiplication is a standard tool in differentiation. Compare the [JAX Taylor-mode description](https://docs.jax.dev/en/latest/jax.experimental.jet.html) and its coefficient convention. The [reciprocal wave calculation](followups/moving-numbers/MOMENTS.md) uses power coefficients and a specifically designed reading. Its tests use Python and NumPy. They do not depend on JAX.

## Nonnegative readings

The [support argument](followups/moving-numbers/RING_COUNT_COMPONENTS.md) uses the [Perron theorem for a positive matrix](https://web.stanford.edu/class/msande310/lecture03.pdf). For a broader classification by idempotent cells see [Tobias Kildetoft and Volodymyr Mazorchuk, Special Modules over Positively Based Algebras, Corollary 23](https://ems.press/content/serial-article-files/26333#page=20). The separate particle observation problem asks what can be recovered from weight laws when the table is not known.

## Lattice collision controls

The [square](followups/moving-numbers/RING_LATTICE_STATE.md) and [cubic](followups/moving-numbers/RING_LATTICE_AXES.md) models use our own rules and computations. Saved summaries of [the square-grid proposal](https://x.com/matterasmachine/status/2137731627598106810) and [its extension](https://x.com/matterasmachine/status/2138356982343958847) by matterasmachine motivated the comparisons. We did not independently reproduce those videos. For the established square HPP rule see [Integer lattice gas automata, section 4.1](https://publications.gc.ca/collections/collection_2020/isde-ised/Co24/Co24-3-7-98-001-eng.pdf#page=29). For earlier work on classical wave models compare [Chen, Chen, Doolen and Lee, Simple Lattice Gas Models for Waves](https://wpmedia.wolfram.com/uploads/sites/13/2018/02/02-3-2.pdf). Neither paper is evidence for a proposed interpretation of light.

## Timing references

The [arrival reader](followups/moving-numbers/ARRIVAL.md) uses the signed taps of the [clocked network](followups/moving-numbers/MATH.md). Its graph proof propagates signs along edges. The [phase test](followups/moving-numbers/PHASE.md) subtracts squared distances to obtain linear readings, as in the [circle experiment](#modular-circles). The two ordinary coordinates are the sum and difference channels of the two-point discrete Fourier transform. We designed the reference and test cases within the project. No priority claim.

## Modular circles

The starting rule for the [color experiment](followups/moving-numbers/CIRCLES.md) came from [@Hermit_Thrush’s image](https://x.com/Hermit_Thrush/status/2138627970595946992) of x²+y² modulo 2027 and a question about 2026. For established finite-field counts see [The circle equation over finite fields](https://backend.orbit.dtu.dk/ws/portalfiles/portal/142081202/SubmissionQM_CircleEquationFields.pdf). Recovering linear measurements by subtracting squared distances is standard. The project added the affine updates, tested composite widths and compared the resulting information with two-cell convolution. No priority claim.

## Wave clock

[One wave at different times](followups/wave-clock/) uses the periodic free Schrödinger equation. The finite sum of translated waves at rational fractions of a revival is established. See Lyonell Boulton, George Farmakis and Beatrice Pelloni, [Beyond periodic revivals for linear dispersive PDEs](https://arxiv.org/pdf/2103.01663v2#page=7), Definition 2.2 and Lemmas 2.3–2.4. We use position in turns and frequency multiplier exp(−2πitk²).

For invariance of winding under a deformation avoiding zero, see Jonny Evans, [Winding numbers and the fundamental theorem of algebra](https://www.jde27.uk/tg/pi1-01.html). Adding continuous phase changes gives the product rule for winding. The eighths argument and four-wait construction are project calculations using these tools. Historical priority is open.
