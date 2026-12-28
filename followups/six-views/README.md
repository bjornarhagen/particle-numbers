# Can I choose the calculation after the motion stops?

[Project](../../README.md) · [Follow-ups](../../FOLLOWUPS.md) · [Equations and limits](MATH.md) · [Credits](../../SOURCES.md#six-views)

I wanted to see whether I could prepare two numbers once and decide later whether to add or multiply them. In this model I can, if I keep enough of the recording. **The observer chooses which parts of two patterns to compare.** One pattern makes a lap while the other stays still.

Imagine a mark worth +1 passing a stationary mark worth −1. Give both marks center zero. At the product setting just one meeting passes the height test, at time 15¾. The detector writes −1. Check only at times 0, 1, …, 15 and you see nothing. Even this tiny calculation needs a rule for what counts as a meeting.

## Try one recording

From the project root, run with Python 3.10 or later. The examples use only the standard library.

```sh
python3 -B followups/six-views/example.py
```

The left input is `[+, −, +]`, worth 1. The right is `[−, −]`, worth −2. Each input also gets one fixed guide. A guide is a reference mark that helps the detector read the other input on its own. It adds nothing to the input number.

Every mark and guide has two branches, each with four labelled points. Think of the labels as addresses along a strip. The [program](example.py) prepares all of them, runs one lap and keeps a list of hits for each of the 16 label pairs. **Only then** does it ask for these six lists. Add the signs in a list to read the answer.

| Left label | Right label | Read | Answer | Hits before adding signs |
| ---: | ---: | --- | ---: | ---: |
| 2 | −2 | Left input a | 1 | 3 |
| −2 | 2 | Right input b | −2 | 2 |
| 2 | 2 | a + b | −1 | 29 |
| 2 | 3 | a − b | 3 | 33 |
| 3 | 2 | b − a | −3 | 35 |
| 1 | 1 | ab | −2 | 6 |

Why does −1 need 29 hits here? Five come from the data meeting the guides. Each of the six pairs of data marks contributes four more hits, two of each sign. All 24 cancel. A signed answer tells you little about how much the detector had to record.

For these inputs the program checks 768 point pairs and stores **266 hits** across all 16 label pairs. You could keep a running total for each pair if all you wanted were the final numbers. You would lose the individual hits used for playback and reuse. Choosing just one point per branch after hearing the question would change the starting positions.

## Where the arithmetic enters

- The left points move at unit speed in either direction around a ring of length 16. They pass through each other. The stationary points show opposite signs on their two faces.
- Each point has a height determined by the branch and label. A meeting counts when the two heights add to **more than 5**. The direction of approach selects the face to copy. This lookup already implements multiplication of two signs.
- A whole lap brings every left point past every right point once. The height rule selects combinations of input and guide marks. The [four branch pairs](MATH.md#why-the-six-views-work) explain the cancellations.
- The output marks of a completed view can be used as inputs to another operation. That takes a fresh preparation with guides and another lap. A later operation can preserve the number while its timing and storage needs change.

This is a designed counting model. It assumes transparent motion, exact comparisons and enough capacity for every simultaneous hit. It gives no physical implementation or speed estimate. The six label pairs were supplied in advance. Learning which settings deserve arithmetic names is a separate question.

## What can we throw away?

| Keep | What follows |
| --- | --- |
| All hits with both labels | Choose any of the six readings after the lap. Real starting centers are allowed. |
| Just the total number of hits and their signed sum across all 16 pairs | An empty left input against either `[+]` or `[−]` gives 16 hits summing to zero. The right input is ambiguous. |
| Sign and fractional parts of time and position, in exact eighths | With **integer centers** a [decoder](decoder.py) recovers the six numbers in any arrival order. It does extra arithmetic. It needs the position before rounding to a cell. |
| Sign and fractional time alone | With centers at zero, `[−]` against `[+, +]` gives the same histogram as the reversed inputs. The differences have opposite signs. |

The third row can fail outside its assumptions. Start with two positive singletons at zero and shift just the left data center by 1/8. The labelled sum stays 2. The decoder now reports 0. This is a test of that particular decoder. It leaves open what another instrument could infer.

A second surprise came from [trying fewer branches](MATH.md#a-seventh-question). It can match all six answers yet disagree at a seventh setting. That test needs the whole strip description or another label prepared in advance. Matching a list of examples alone cannot tell us which mechanism we built.

## What was checked?

**Formal proof.** [Encounters](Encounters.lean) proves the lap count, signed formula, number of hits, six readings, playback and numerical reuse. [Pooling](Pooling.lean) proves the ambiguity in the second row. [FineReadout](FineReadout.lean) proves the third row under the grid assumptions. Lean checks the model definitions. It does not check Python, detector hardware, alternative branch designs or automatic completion.

**Computational checks.** The [grid walk](sweep.py) tested 31 possible sign lists on each side in two layouts. All 11,532 requested readings agreed with the arithmetic table. Restricting detection to integer instants gave **10,040 wrong answers**. A separate [rational simulation](lane.py) tests additional labels, including points near the threshold. These are internal project checks. [Replay the tests and proof](MATH.md#replay).

**Who did what?** I asked whether one preparation could support several operations and whether a second lane was necessary. An AI suggestion combined an earlier two-lane model with a rule for reading a stationary mark from either side. AI follow-ups developed the formalization, comparisons, controls and prose. The [source notes](../../SOURCES.md#six-views) explain the ingredients. The literature comparison and audits were internal. There has been no external peer review.
