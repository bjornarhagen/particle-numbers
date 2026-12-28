# Counting signed encounters on one lane

[Worked example](README.md) · [Formal definitions](Encounters.lean) · [Background](../../SOURCES.md#six-views)

## One preparation

A port is a finite list of signed unit marks. Repetitions count, even at identical centers. Let N and M be the two list lengths and a and b their signed totals. Add one guide on each port with sign +1 and center 0. Each item has a tilt flag i, equal to 1 for data and 0 for the guide.

Take a left item with center c and sign s. Its two branches have side e = −1 or +1. On the right use center d, sign r, tilt j and side f. Let x and y be material labels and t the elapsed time.

```text
                     Left                      Right
Orientation          σ = −e s                   ρ = −f r
Position at t        c + σ x/8 + σ t            d + ρ y/8
Height               2 i x + e                  2 j y + f
```

Positions wrap modulo 16. The right point stays fixed. A positive pass reads ρ and a negative pass reads −ρ, including at the start by the incoming direction. Record a hit only if the sum of the heights is strictly above 5. Nothing reacts to a hit during the lap. Record each occurrence with its time and sign. For reuse, put the sign in the cell given by the floor of the right position modulo 16.

The chosen labels are −2, 1, 2 and 3 on **every** branch. There are 8(N+1) points on the left and 8(M+1) on the right. Before filtering, that gives 64(N+1)(M+1) pairs. The complete record associates each hit with both labels. It can be grouped by pair, with no chronological ordering required. The formal statements `fixed_record`, `fixed_six` and `playback` connect selection from this bank with a calculation at the desired coordinates.

A different implementation, [lane.py](lane.py), retains the straight motion and the entire branch description for labels strictly between −4 and 4. It calculates individual records on demand using rational coordinates. A single point positioned after the query would change the preparation. On the lower left guide the starting positions for x = 1 and x = 2 are 1/8 and 1/4.

## Why the six views work

Let p and q be the left and right positions at time zero. A meeting solves p + σt = q modulo 16. Because σ is ±1 there is exactly one time in the half-open interval [0, 16).

```text
z = σ(q − p)
t = z − 16 floor(z / 16)
```

This is the [one_lap theorem](Encounters.lean). The face lookup gives σρ = e f s r. With u = i x + j y, the four combinations give the following contributions before the height test.

| Sides | Combined height | Sign divided by sr |
| --- | ---: | ---: |
| Lower, lower | 2u − 2 | +1 |
| Lower, upper | 2u | −1 |
| Upper, lower | 2u | −1 |
| Upper, upper | 2u + 2 | +1 |

Write g(h) = 1 if h > 5 and 0 otherwise. The two middle rows have the same height. Their signs matter for the answer and disappear when counting the work.

```text
H(u) = g(2u−2) − 2g(2u) + g(2u+2)    signed coefficient
K(u) = g(2u−2) + 2g(2u) + g(2u+2)    number of hits
```

| Range | H | K |
| --- | ---: | ---: |
| u ≤ 1.5 | 0 | 0 |
| 1.5 < u ≤ 2.5 | 1 | 1 |
| 2.5 < u ≤ 3.5 | −1 | 3 |
| u > 3.5 | 0 | 4 |

At a threshold the strict test fixes which endpoint belongs to which range. The two guides together contribute nothing. Data against a guide gives u = x or y. Data against data gives u = x+y. Summing over occurrences and distributing the product gives `all_views` and `volume`.

```text
answer = H(x)a + H(y)b + H(x+y)ab
hits   = K(x)N + K(y)M + K(x+y)NM
```

The forward model uses only local meetings and faces. These formulas predict the results.

| Labels | H(x), H(y), H(x+y) | Answer | Hits |
| --- | --- | --- | --- |
| (2, −2) | 1, 0, 0 | a | N |
| (−2, 2) | 0, 1, 0 | b | M |
| (2, 2) | 1, 1, 0 | a+b | N+M+4NM |
| (2, 3) | 1, −1, 0 | a−b | N+3M+4NM |
| (3, 2) | −1, 1, 0 | b−a | 3N+M+4NM |
| (1, 1) | 0, 0, 1 | ab | NM |

The affine formulas in Lean allow real coordinates. Only the four specified labels per branch are in the finite bank. At integer probes, perturbations of less than 1/4 in each coordinate move their sum by less than 1/2. No coefficient changes. Equality at the bound can fail. For two positive singletons, (3/4, 3/4) gives zero instead of the product at (1,1). See `robust` and `sharp`. This tolerance concerns material coordinates alone.

### What survives reuse?

Substitute any list with the same signed total on either side. The answer formula is unchanged. Apply that step up any finite binary expression with fixed probes and the final number agrees. The statements `substitute`, `run_correct` and `tree_substitute` use the actual output lists, new guides and a new preparation at each node. An empty list and a cancelling pair both give zero against a positive singleton in the product view. They emit zero and two marks respectively.

Equal totals therefore support replacement in these expressions. This is the [congruence property](../../SOURCES.md#six-views). Neither equal memory costs nor identical output lists follow. Consuming the same answer twice requires access to two copies or an equivalent replay.

**A separate disposal rule.** Once a view is complete, removing an opposite pair preserves the number. An AI follow-up considered a separate ring where positives travel forward and negatives backward at unit speed. Remove opposite pairs whenever they meet, including between cells and in simultaneous groups. Eight ticks after the last arrival, two survivors of opposite sign would have crossed because their relative speed is two on a ring of length 16. This written argument assumes full detection, enough capacity and a sink. It gives no bound on a burst during recording.

For a [storage check](example.py), start the separate output ring empty. Inject each emitted mark at its exact meeting position before rounding to a cell. At each arrival time, first cancel earlier marks that meet then, count the survivors together with the new arrivals, then cancel at each occupied position. Put 64 positive marks at center 4 on each side and ask for their difference at (2,3). The data pairs contribute two positive hits each at 1/8 and two negative hits each at 123/8. Each burst has **8,192 arrivals**. The guides add four other groups of 64. Including 8,192 marks already waiting just before the last burst gives 16,384 marks present before cancellation. That is the peak occupancy under this rule. The largest group arriving together is half that size. The [related work](../../SOURCES.md#six-views) describes different collision rules.

Do not delete marks that still have work to do. For example, in a simple one-pass product counter, a positive traveler starts at a positive target at 0. A negative traveler starts at 2. They meet at time 1. Deleting them then erases the negative pass due at time 2, leaving +1 instead of zero. This example uses a separate pair of travelers. The Lean substitution proof concerns completed values.

## When measurements fail

**Sampling.** For integer centers and integer labels the starts and arrival times are multiples of 1/8. Test all 128 instants from 0 to 127/8 and count every match. For real centers, exact coincidences can fall between those instants. A detector of all crossings within a time step asks a different question from a coincidence sample at its start.

**Switching.** With a positive singleton on each port at zero, the a hit is at 15½ and the b hit at ½. Taking a in the first half and b in the second misses both. Choosing a list after the lap needs the labelled records or a way to replay the motion. For numbers alone, one running sum per label pair also suffices. [example.py](example.py) checks this case.

**Multiplicity.** Two identical positive inputs on the left and one on the right can give two positive product hits in the same cell at time zero. Replacing a list by a set loses one. Including time 16 as well counts the start twice.

**Pooling.** Sum across all 16 label pairs and the coefficients give total −ab and length 16N+16M+31NM. These two numbers cannot recover b for all inputs. See [pooled_not_sufficient](Pooling.lean) for the empty-left counterexample.

**A finer record.** At integer centers, retain the emitted sign w, the fractional time T and the fractional position P, both in eighths before writing to a cell. Reducing the meeting equation gives

```text
T = (w y − x) mod 8
P = ρ y mod 8
min(P, (−P) mod 8) = |y|
```

[FineReadout](FineReadout.lean) enumerates the label pairs for each sign. The two differences and the product each have an unambiguous signature. The sum shares one with (−2,−2), which emits nothing. The direct inputs alias each other. The decoder instead computes (S+D)/2 and (S−D)/2 from the sum S and first difference D. The theorem `arbitrary_order` recovers the six numbers from hits in any order, provided all copies are counted. The decoder groups identical measurements with their counts, scans for four signatures and uses addition, subtraction and division by two. It assumes a shared grid and time origin. Recovery of the original record would be a stronger claim.

### Can we change only the height test?

Keep all branches and let F be a fixed pass or block decision for each combined height. Replace g with F in H. Test the six views on the four pairs of empty or single positive inputs. They isolate the two guide terms and the data term. The reachable u values are −2, 0, **1**, 2, 3, 4 and 5. In particular, a data mark and a guide at (1,1) require F(0) − 2F(2) + F(4) = 0. The [mask test](stress.py) checks all 1,024 choices on the ten reachable heights. Only the mask admitting 6, 8, 10 and 12 works. Changing which branches participate gives the detector more options.

## A seventh question

Here are two changes to the apparatus. Both use a height window of **more than 5 and at most 7**. Keep the original direction rule, the complete lap and the assumption that no hit consumes a point. These are written deductions and Python tests outside the Lean proof.

1. Keep only the upper moving branches and both stationary branches. At a given stationary point, if the upper combined height is h then the lower is h−2. Above 7 the two original hits cancel there. At or below 5 neither passes. The window keeps exactly the remaining contribution. Final signed totals at each stationary point survive, even though the times differ. With inputs +1 and −1 at zero in the sum view, the original and reduced totals before time 1 are 3 and 1. Both finish at zero.
2. Instead keep upper data branches on both ports and **both branches of both guides**. The linear terms survive by the same cancellation argument on each side. The only remaining data pair has height 2(x+y)+2 and positive coefficient when it passes. It misses the negative product coefficient for 2.5 < x+y ≤ 3.5. None of the six rows uses that interval.

At x = y = 13/8 the original rule gives [a+b−ab](../../SOURCES.md#six-views). The second change gives a+b. For a = b = 1 these are **1 and 2**. This seventh query needs the stored branch functions or additional prepared points. It cannot be selected from the four-label bank. Of 256 branch subsets tested with the window on the four bit pairs, three match all six settings and two also match this extra one. The seventh check was exploratory. The search covers only those subsets.

## Replay

Use Python 3.12 with assertions enabled. Run from the project root. No third-party Python packages are needed.

```sh
python3 -B followups/six-views/example.py
python3 -B followups/six-views/sweep.py
python3 -B followups/six-views/decoder.py
python3 -B followups/six-views/stress.py
python3 -B followups/six-views/branches.py
```

- [sweep.py](sweep.py) walks the ring in eighths. It uses every sign list of length 0 through 4 on both ports. Centers are either all zero or (7k+2) and (7k+5) modulo 16 for zero-based data indices k, with both guides at zero. Look for 30,752 channel checks and 11,532 checks of the six views. The table below gives failures among those 11,532 for deliberate changes. These are counts on this test set.
- [decoder.py](decoder.py) reuses the walks. It recovers 1,922 sets of six numbers from 789,880 hits. It also checks the time-only ambiguity and the off-grid failure in the [example](README.md).
- [stress.py](stress.py) compares [lane.py](lane.py) with a separate integer stepper on 1,152 queries, including threshold ties and trials without guides. It checks 13,481 original hits. Keep the exact bytes of lane.py because its SHA-256 digest seeds the sample. The reversal and multiple-lap controls change the motion assumptions.
- [branches.py](branches.py) checks the seventh probe and the 256 subsets. An early assertion confused a total of −1 with a single record. The corrected check keeps all three hits, including the cancelling pair.

| Change | Wrong results |
| --- | ---: |
| Drop the guides | 7,492 |
| Always read the same face | 9,012 |
| Require height above 6 | 8,726 |
| Keep integer instants only | 10,040 |
| Count both endpoints | 4,176 |
| Keep the first hit per time and cell | 5,674 |

### Replay the proof

Use Lean 4.28.0 and Mathlib v4.28.0 at `8f9d9cff6bd728b17a24e163c9402775d9e6a365` with the [matching package revisions](../../experiments/677-reach/proof/README.md#replay-from-source). This proof imports Mathlib.Data.Real.Archimedean and Mathlib.Tactic.Linarith, Ring and NormNum. It has no dependency on other Particle Numbers proofs.

With the compiler on PATH and compiled imports on LEAN_PATH, run offline from the project root.

```sh
python3 -B followups/six-views/verify.py --negative-control
```

Alternatively, starting in the project root with an already prepared matching Mathlib checkout, use its Lake environment.

```sh
proof="$PWD/followups/six-views/verify.py"
cd /path/to/mathlib4
lake env python3 -B "$proof" --negative-control
```

[verify.py](verify.py) joins the three source files in memory in dependency order, retaining the Mathlib imports and removing local module imports. It asks Lean for the 68 axiom reports in the sources plus nine simplification lemmas. Only `propext`, `Classical.choice` and `Quot.sound` are allowed. It relies on Lean and its imported libraries. No compiled project objects are needed.

```text
Checked 77 declarations including 9 simplification lemmas.
Negative control passed. Lean rejected zero in place of one.
```

The control tries to use the proof of 1 at the product setting as a proof of 0. Its rejection checks the replay procedure. The positive theorem supplies the mathematical result.
