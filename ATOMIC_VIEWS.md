# What can a ring tell us about atoms?

**One integer carries over exactly.** Take an atomic orbital with a definite magnetic quantum number m about an axis. Follow the phase around that axis. If the wave stays nonzero on the circle, the number of turns is m. Our wave ring measures the same kind of turn. A second orbital can give exactly the same integer and obey a different rule for emitting light.

## A difference you can see with two arrows

Draw an arrow at each point on a circle. Its length and angle represent a complex wave value. In one drawing point the arrow at angle 2φ as you walk to angle φ. In the other point it at −2φ. The first drawing winds twice forward, the other twice backward. Their squared lengths agree everywhere.

A [spherical harmonic](https://dlmf.nist.gov/14.30#E1), one of the angular patterns of an atomic orbital, has a factor exp(i m φ). This rotates the arrow by m turns on a lap. Keep the radius and latitude fixed and every other factor stays constant. This explains the shared integer. It assumes a single m about the chosen axis. It describes the phase of a wave, without assigning the electron a circular path.

The other factor can be **zero**. Consider a pattern proportional to height z above the equator. On the equator there is no arrow at all, so the winding is undefined. On a circle above it all arrows are the same, giving winding zero. The [one-circle test](experiments/141-atoms/) found 28 invisible modes among 64 on the equator. All 64 appeared on a circle 60° from the pole.

## Can a wave turn twice with zero mean angular momentum?

Yes. Take a d orbital. At the point (x,y,z) on a unit sphere, add three arrows of lengths x², y² and z². Point them at 0°, 120° and 240°. Their sum is the wave. The arrows cancel exactly at the eight points where all three lengths are equal.

Walk around the great circle x+y+z=0, oriented by the normal (1,1,1). The sum has length 1/2 all the way around. Its angle turns **twice backward**. On a circle with normal (3,1,1) the same wave makes no net turn. What changed? Each of the eight zeros carries a small phase loop with one turn. The first circle encloses three negative loops and one positive loop on its positive side. The second encloses two of each.

The average angular momentum vector of this state is zero. It combines several values of m. [Study 254](experiments/254-octupole/) also gives two states with identical probabilities for every m about the chosen axis. One winds twice around that axis and the other has zero winding. The probabilities alone miss how the components line up.

## How many directions can settle it?

Start with a pure d orbital and choose a great circle that avoids the zeros. Around that circle the phase makes two turns forward, two backward or none. How many directions let us decide whether it turns at all? A current reading weights the phase change by the intensity there. Each mean uses the same normalization across the sphere.

| Exact readings per direction | Minimum directions fixed in advance |
| --- | ---: |
| [Mean phase current around the circle](experiments/255-seven/) | 7 |
| [Mean angular momentum along the axis and mean of its cube](experiments/255-seven/#why-two-moments-save-three-directions) | 4 |
| [All five angular momentum probabilities](experiments/265-coplanar/) | 4 |

For the last two rows, measure along the normal and in three directions tilted away from it by about 63.4°, spaced 120° apart around it. The tilt makes one unwanted variation vanish. Taking differences cancels another. This leaves exactly the variation needed to decide whether the phase turns. Three perpendicular axes can leave [all fifteen probabilities](experiments/261-outcomes/#try-the-three-coordinate-axes) unchanged while a winding of +2 becomes 0.

Choosing three other axes cannot avoid this problem. [Study 264](experiments/264-offaxis/) constructs an ambiguity for any three independent directions that omit the target. [Study 265](experiments/265-coplanar/) covers the remaining directions in a plane.

With a fixed number of observations, the choice of directions matters too. [Study 268](experiments/268-precision/) gave each design half its observations on the target axis and divided the rest equally among the other axes. For estimating the two varying parts of the current, the four-axis design had less than 77% of the mean squared error of the seven-axis design at exact settings. That comparison uses specific estimates and independent copies of the same state. It leaves open which design makes fewer winding mistakes on a given state.

[Study 271](experiments/271-decisions/) counted those mistakes near a state with zeros on the circle. With 96 observations on a nearby zero-winding state, seven directions gave the right answer 82.7% of the time and four gave 61.3%. The extra fluctuations in the seven-direction estimate make a zero verdict more likely. On a nearby state with two turns, the chance of a correct signed answer fell to 10.8% with seven directions and 25.5% with four.

What if the observer wants to choose the circle **after** gathering the data? Then ten mean currents are [necessary and sufficient](experiments/260-loops/) for d orbitals. Those ten readings also settle the winding on any other path that loops back to its start and avoids zeros. [Study 256](experiments/256-circles/) generalizes the recovery to a single degree ℓ. Even complete winding information can leave the intensity uncertain.

The seven in the first row counts directions for a cubic function of the normal. [Seven consecutive slots and seven averages](WHY_SEVEN.md) occur in two ring problems. We have no evidence of a common mechanism linking these counts.

## Can we choose the next direction after looking?

Yes. With full, exact probabilities, [three directions](experiments/272-adaptive/) suffice to recover an entire pure d state up to a common phase. First measure along the normal and a second direction tilted by twice arctan(1/2), about 53.1°. This leaves a list of at most 70 possible states. Calculate which direction will give a different probability of m=2 for each one. Measure that probability on fresh copies. The same method works at any single angular degree with a suitable second tilt. This particular tilt can leave an infinite list at degree three.

Could we stop after two if we only wanted to know whether the phase turns? Suppose the probabilities along the normal are (1,4,6,4,4)/19 in descending order from m=2 to −2. [Whichever second direction we pick](experiments/273-twoaxes/), two d states can give those readings and agree at every outcome on that second axis. One turns twice backward and the other has zero net turns.

Starting at [an oblique angle](experiments/278-oblique/) or [a right angle](experiments/279-perpendicular/) can also fail. These examples cover every possible first direction. That makes three settings the minimum even for deciding the magnitude with certainty. [Randomizing the choices](experiments/283-risk/) still leaves a positive average error over uniformly distributed pure d states, however accurately we know those probabilities. We have no numerical estimate of the best possible error.

Why did the second tilt matter? Its role is to turn the first two observations into a **finite list**. The angle 2 arctan(√φ), where φ=(1+√5)/2, [works at every spin](experiments/277-angles/). Infinitely many other angles do too. That result guarantees a finite list at exact inputs. It leaves room for large changes in the list when a measurement is rounded.

## When can one direction suffice?

Suppose we know independently that the state has the three-arrow form above, up to a rotation. This is called a cyclic state. [Study 267](experiments/267-cyclic/) gives a one-axis test. If the probability of measuring m=0 is **below 1/8**, the phase turns twice. The more likely of +2 and −2 gives the sign. Above 1/8 there is no net turn. At exactly 1/8 the path meets a zero. Knowing only that the average angular momentum is zero allows two states with identical probabilities and different turn counts.

[Study 270](experiments/270-dipole/) gives the complete test if all three components of the mean are known to vanish. For example, (6,0,2,6,3)/17 can give two positive turns, zero turns or a zero on the path. The arrow tips trace an ellipse twice. The probabilities fix its shape but allow it to turn about its center. In this example the origin can lie inside, outside or on its edge.

[Xiao and colleagues](https://www.nature.com/articles/s41467-022-32362-5#Fig1) use the same five angular functions to display a spin-2 condensate. Their sphere represents internal spin directions at a point. The phase change around a circle on that sphere cannot by itself tell us the circulation around a vortex in the gas.

## Where the shell numbers come from

In [ideal spin-free hydrogen](https://ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/439fc15f7ed10dd76c69dc3f7fea600e_MIT8_06S18ch2.pdf#page=1), the principal number n groups spatial states with the same energy. Each shell permits angular degrees ℓ from 0 through n−1. For each ℓ the possible values of m run from −ℓ through +ℓ. Take shell three.

| Subshell | Degree ℓ | Possible turns m | Spatial states |
|---|---:|---|---:|
| 3s | 0 | 0 | 1 |
| 3p | 1 | −1, 0, +1 | 3 |
| 3d | 2 | −2, −1, 0, +1, +2 | 5 |

The table gives nine states but only five different integers. The same count at shell n gives 1+3+…+(2n−1)=n² spatial states. The capacity **2n² electrons** also uses two spin choices and the [Pauli exclusion principle](https://physics.nist.gov/Pubs/AtSpec/node03.html). A scalar ring by itself supplies neither the grouping by n nor those two physical rules.

The [geometric test](experiments/141-atoms/) concerns ideal spatial states. Shell capacity alone cannot predict measured splittings or filling order.

## Does the wave have electron spin?

Try giving the ring a charge of half a unit per unit length. On a ring of length 2π start with exp(i m x) and give it velocity i/2 times that field. Turn the ring through 2π. Each arrow is exactly where it began. The integer m determines this spatial rotation. Changing the charge cannot make the field change sign after one turn.

A [spin ½ state](https://bohr.physics.berkeley.edu/classes/221/1617/notes/spinrot.pdf#page=2) has two components with a different rotation law. Each changes sign at 2π and returns at 4π. Squared lengths alone hide the sign change. A comparison with a coherent reference left unchanged can reveal it. The same trace polynomial used to study rotations appears in our [wave propagation proof](experiments/151-axis/), with a different angular argument. The propagation formula repeats after one full turn.

What happens if we explicitly give each p orbital two spin labels? The answer still depends on how we exchange two electrons.

| Rule for exchanging two particles in a p subshell | States | Predicted terms |
|---|---:|---|
| Antisymmetric | 15 | ¹S, ³P, ¹D |
| Symmetric | 21 | ³S, ¹P, ³D |
| Count both orders separately | 36 | All six |

In the [spin test](experiments/164-spin/), two electrons and two holes in a p shell give the same term counts under antisymmetric exchange. To predict which term comes lowest takes additional input such as [Hund’s rules](https://goldbook.iupac.org/terms/view/H02871).

## What tellurium reveals about a near cancellation

A small spacing between levels can amplify the relative change in their difference. The response depends on how the two energies vary. [Dzuba and Flambaum](https://arxiv.org/pdf/physics/0510072#page=2) discuss this in tellurium. A static spectrum cannot determine that response by itself.

The comparisons with measured atomic levels and magnetic factors are [withheld](ATTRIBUTION.md#data-omissions). The numbered notes for [215](experiments/215-levels/), [219](experiments/219-lande/), [220](experiments/220-tellurium/) and [223](experiments/223-joint/) describe the questions and sources.

## Recover the missing information

Place a sphere around the nucleus at a radius where no radial factor in the chosen shell vanishes. Imagine reading the full complex wave along great circles, with a common reference for the arrow angles. This idealized measurement contains much more than a turn count.

In shell three, one great circle gives five independent complex coefficients. Two distinct circles give eight. To see what remains hidden, use the circles in the planes x=0 and y=0. The angular pattern xy vanishes on both. Add any multiple of xy and the two readings stay the same. A third distinct great circle sees that pattern.

The [general calculation](experiments/141-atoms/PLAN.md#prediction-for-any-number-of-views) leaves (n−k)² undetermined coefficients after k distinct circles, up to k=n. A field invisible on a circle must contain that plane's equation as a factor in each of its two angular polynomials. Each new plane uses up one degree. After n circles nothing can remain hidden in exact data.

### Where to put the circles

Imagine two possible fields. Compare their largest difference anywhere on the sphere with the largest difference we can see on the measured circles. In shell eight, the [placement test](experiments/149-views/) gives these bounds for eight meridians through the poles.

| Meridian planes | How much larger can the hidden difference be? |
|---|---|
| Evenly spaced | At most √15, less than four times |
| Slopes 0, .01, …, .07 | More than 2.5 trillion times in one explicit example |

In the second case, the example field is a sum of eight terms. Only one survives on each measured plane. At the point (0,1,0) all eight add with the same sign. The two designs give the same number of independent coefficients. Their sensitivity to error differs enormously.

Measuring squared lengths alone still loses the direction. For a single nonzero mode, try combining two neighboring arrows before measuring. Turn the second arrow by a quarter turn and add it to the first. For unit arrows separated by phase δ, the squared length becomes 2−2 sin δ. At 2n evenly spaced samples, this tells the sign of m. It requires a coherent combination of the arrows in a known order, an extra assumption about the measurement.

### What if each circle has its own phase reference?

Suppose each observer can measure all the arrows in one circle, but their instruments use different zero angles. A shared arrow with nonzero length tells two observers how to line up their readings. A zero tells them nothing. With meridians the only shared arrows are at the poles. The fields x+i y and x−i y both vanish there. Their readings can agree after a separate rotation on each meridian, however many meridians we add.

[Study 247](experiments/247-phaseviews/) shows that **2n−1 well-placed circles** suffice for every state of shell n. No three circles should meet at one point. Fewer circles can leave two states indistinguishable. This assumes known positions and a common scale for the arrow lengths.

In shell three the guarantee takes five circles. Each meets the other four in four pairs of opposite points. A trace that is not identically zero can vanish at only four points, so it shares a visible arrow with at least two other circles. Two separate groups of three cannot fit among five circles. That is why their angles can be aligned. If three or more circles can meet at a zero, even [six different views](experiments/247-phaseviews/#two-ways-to-lose-the-angles) can fail.

### Can we measure the arrows without a phase reference?

[Study 252](experiments/252-interference/) uses intensities. Combine each pair of neighboring arrows twice, once as they are and once after turning the second arrow by a quarter turn. The two extra intensities reveal their relative angle when both arrows have length.

For one circle in shell three, seven equally spaced samples suffice with this procedure. Even if two zeros isolate an arrow from its neighbors, the known limit of two cycles in each direction can force its angle. Allowing interference with neighbors up to two steps away reduces the guarantee to five samples. These counts concern the trace on a single circle. Several circles can share information.

## Predicting a second series from the first

There is a way to test the idea of a second view with real stellar observations. Three visible dips in the light from each of two stars predict [two infrared dips](followups/spectra/OPTICAL_INFRARED.md). A deliberately different rule can [match the visible series exactly](followups/spectra/OPTICAL_CLOSURE.md) and fail in the infrared. Another rule can keep its extra structure completely hidden. These are new comparisons with [Hubble observations](followups/spectra/OPTICAL_PREDICTION.md), separate from the earlier omitted atomic tables.

## A test with light

Consider electric dipole emission to the ground state 1s. Compare initial states 2s and 2p with m=0. On suitable circles both give zero turns. Knowing n and m still leaves two different answers. Use z for height on the unit sphere and light polarized along the axis.

| Initial state | Initial angular factor | Angular integral up to a nonzero factor | Electric dipole result |
|---|---|---|---|
| 2s | 1 | Integral of z from −1 to 1 | Zero |
| 2p with m=0 | z | Integral of z² from −1 to 1 | Nonzero |

The final 1s angular factor is constant. The light supplies one factor of z. One integrand cancels between the two hemispheres and the other adds. This is an [electric dipole test](https://physics.nist.gov/Pubs/AtSpec/node17.html). It does not determine a rate or rule out other ways to emit light.

Could a better rule based only on the initial and final n and m fix this? In [1,404 angular comparisons](experiments/143-lines/), even the best possible decision using just those labels makes at least **123 errors**. The extra degree ℓ matters. Changing a probe on the ring so that it rotates twice per lap also changes which modes it connects. The one-step change in m comes from the chosen probe.

The [earlier hydrogen frequency comparison](experiments/64-balmer/) asks another question. Frequencies of transitions to level two scale as 1/4−1/n² in the [ideal energy model](https://physics.nist.gov/Pubs/AtSpec/node13.html). Taking n=6 and n=3 gives an 8:5 ratio directly. The atomic energy formula supplied that ratio.

### What can a pair of photons tell us?

Imagine the ideal two-step emission 3d → 2p → 1s. The two lines label the first and second photons. Measure either photon on its own, even with every direction and polarization available. [Two initial states](experiments/285-cascade/) can agree in every such measurement while only one winds around the circle x=z.

Now keep the photons paired. Look along the normal to that circle. Sort the second photon by its two circular polarizations. Sort the first by two perpendicular linear polarizations. For each linear label, the difference between the circular counts measures the phase current at one point on the circle. Repeat with the linear analyzers rotated 45°. These four differences settle the magnitude and sign of the winding whenever the circle avoids zeros.

This calculation assumes the possible intermediate paths add as complex amplitudes. If a record of the path destroys their interference, even every joint reading can agree in the example. We model just the angular part of a spinless dipole cascade. [The hydrogen spectrum](https://www.aanda.org/articles/aa/pdf/2008/12/aa7921-07.pdf#page=5) also includes interference from other processes.

Even a partial loss of interference can upset that two-setting test. Suppose a fraction ε of the events keep full interference, and the rest lose it in a known basis. For every ε below one, [study 288](experiments/288-coherence/) gives a pair of different turn counts with identical probabilities conditional on both directions. A larger set of observations across several direction pairs recovers the wave at any positive ε, even if ε is unknown. As ε shrinks, distinct answers can give readings arbitrarily close together.

## A test with the particle numbers themselves

Take a regular polygon with 27 sites. Put identical point scatterers at these vertices.

| Ring | Occupied sites | Permanent turns in the separate grid wave |
|---|---|---:|
| X | 0, 7, 8, 16, 17, 19 | −2 |
| Y | 0, 1, 9, 16, 17, 19 | −1 |

Each has 15 unordered pairs. At separations one through thirteen measured along the shorter arc, both give the counts

    2  1  1  0  0  0  1  3  2  2  2  1  0.

Equal separations give equal chord lengths. When we average the ideal scattering intensity over directions, each pair contributes a function of that chord length. Thus the entire powder pattern agrees, however many scattering magnitudes we try. Measuring a fixed orientation instead distinguishes these two arrangements in the [scattering calculation](experiments/142-hidden/).

These same marks also defeat a [particular memory](experiments/145-labels/). At the exact retention satisfying 1−r−r²+r⁸=0 in (0,1), every list of readings over the 27 sites agrees after sorting. Pairing a two-step reading with an eleven-step reading from the same site separates them. This supplies a direct test of what the sorting erased.

The last column comes from launching our wave on a grid using the same marks. It is a separate prediction about that update. We have no evidence that atoms arrange themselves on these polygons or evolve by our wave rule. The useful connection is that the geometry tells us which measurements can lose a difference, and how to look for it again.

## What if we wait for a second image?

Suppose we can measure density around a [ring of cold atoms](https://arxiv.org/abs/1102.2895). Idealize the atoms as occupying a single wave on a uniform thin ring with negligible interactions. The free Schrödinger equation gives mode m a time-dependent phase −m²τ in the [units of the two-image test](experiments/201-movies/). This evolution differs from the damped wave used above.

On modes −3,−1,1,3 compare amplitudes (6,3,2,1) with (2,1,6,3), each divided by √50. Their initial windings are −3 and +1. Yet the density profiles agree everywhere at every multiple of π/8. At π/7 the two profiles differ by about .555 at 45° on a scale with mean one. The two squared frequencies are 1 and 9. A clock that samples the wave every π/8 misses the part of the signal proportional to sin(8τ).

The [general test](experiments/201-movies/) gives the exact timing condition to recover every pure state with at least three occupied modes in a known finite band. On modes −3 through 3 the times 0 and π/7 suffice. Two occupied modes can remain ambiguous at every time. This extends the question of [what can be seen over time](https://arxiv.org/pdf/quant-ph/0511173#page=5) to an ideal pair of images. An [experiment using a central reference disk](https://arxiv.org/abs/1406.4073) instead measures interference during expansion.

## Why the camera and the equation matter

The two images above assume exact densities and a known range of angular frequencies. What happens if either assumption fails?

| Measurement | What it can tell us under the stated conditions |
| --- | --- |
| [Two exact profiles](experiments/201-movies/) at 0 and π/7 | With a single free wave on modes −3 through 3 and at least three occupied modes, recover the wave up to a common phase. |
| [Three imperfect profiles](experiments/204-current/) near 0, π/16 and 3π/16 | With only the four example modes allowed, a test of 13 angular bins per image can certify the initial winding near either example. |
| [Every exact profile on a π/16 clock](experiments/208-leak/) | An arbitrarily faint set of extra frequencies can hide any multiple of eight turns. A bound on their total amplitude and angular derivative can protect the three-image test even with a weak repulsive interaction. |

The middle test uses the variation of density in time to estimate current. The current weights each phase change by the density there. The winding counts all phase changes equally. For the first example the mean current is −2.2 in the units of 204 while the winding is −3. Rounding that current gives the wrong answer.

The equation also matters. The free Schrödinger equation specifies the initial velocity once we supply the angular wave. The [damped wave comparison](experiments/206-clockwave/) needs a separate choice of velocity. Starting both example shapes at rest gives final windings −1 and +1. Giving each its free-wave velocity gives +1 for both.

## Could we change the phase before looking?

Give a fresh copy of the wave an extra phase sin θ and another copy the opposite phase. Neither change adds a turn. A wave with m uniform turns now gives a difference of −16m cos θ between its two initial density accelerations. The [current calculation](experiments/231-kick/) works for nonuniform pure waves too. An unknown common scalar force cancels, even with a local density interaction. A difference in the two forces can imitate an extra turn.

Actual cameras record images at finite times. On the free ring the [phase patterns of 231](experiments/231-kick/#exactly-what-a-clock-misses) expose eight hidden turns at π/16. Sixteen added turns can still hide from every phase pattern applied on this clock. With ticks at π/P the recoverable integer is the winding modulo P.

With prior bounds on initial density and kinetic energy, [three images at one delay](experiments/234-reference/) can recover the whole winding. One preparation stays unchanged. The other two use opposite phase changes on one short arc, making that part of the ring a reference for the rest. For the example with −3 turns, one sufficient design uses 5,544 angular bins per image. It requires a phase change of 120° within 1/144 of a bin. This mathematical guarantee comes at a high cost in resolution and added energy.

[Kumar and colleagues](https://arxiv.org/pdf/1509.04759#page=8) used a moving sound wave to detect circulation in a sodium ring. Their predicted angular rate gives a shift of 43.875° per turn after 35.1 ms. If only the axis of the ripple is visible, two turns forward and two backward then look just 4.5° apart. In our [comparison with their experiment](experiments/235-sound/), an earlier view at 17 ms resolves that ambiguity in the uniform ring model. Their optical system for shaping the potential would also blur the extremely narrow phase changes in the three-image design.

## What changes in a real ring?

For the [driven wave](experiments/202-flux/), increasing the applied flux by one unit from zero can change which winding has the least energy while the original field keeps zero turns. For a different equation modeling [an ideal one-dimensional atomic ring](experiments/205-obstacle/), a moving obstacle can also leave the initial winding unchanged. In one example, [coordinating its height and speed](experiments/210-protocol/) raises the barrier height covered by the proof by a factor of 4.73. This compares two energy bounds.

[Wright and colleagues](https://arxiv.org/pdf/1208.3608#page=2) used a much wider ring. Its radial half-width was about 10.5 μm and the radius of greatest density was about 19.2 μm. They [observed vortices in the annulus](https://arxiv.org/pdf/1208.3608#page=4), allowing inner and outer paths to carry different windings. A single one-dimensional path cannot capture that distinction.

Our [comparison with that experiment](experiments/207-ringdata/) tried 50 combinations of barrier height, frequency and scale assumptions. None met the sufficient condition for preserving winding. The 50 calculations test the scope of a model. They do not predict when the measured slips happen.
