# What if the detector also records invisible encounters?

Experimental interface test · [Weight alone](ONE_VIEW.md) · [Lower bound](ONE_VIEW_BOUNDS.md) · [Verifier](event_pulses.py) · [Control](single_pulse.py)

**Two chambers suffice if the observer receives one pulse on every contact, even when the positive reading stays unchanged.** One chamber still fails for guaranteed recovery under arbitrary delays with fixed unordered contacts.

In one chamber put 2X+C and in the other put 2(AX)+C. The starting weight in each is 2W+2. Left multiplication by A exchanges I with A and B with C. In both chambers enable only BB and IC, either orientation. The permanent C seed allows every I to disappear. BB creates I+A+C and leaves weight unchanged. IC removes one I and lowers weight by one.

Let s,r count unchanged events in the first and second chambers and l,m count unit decreases respectively. The final counts are

    (s,l,r,m) = (b, 2i+b, c, 2a+c).

Stop once 3(s+r)+l+m=2W. Every event increases the left side, which cannot exceed this target. The four counts then give the input directly. The pulse is extra information. No pretense of a weight-only measurement is needed.

Observation starts after complete delivery of the prepared samples. Pulses, when allowed, report only the local consuming stage. There is no separate population count or record of the preparation products. [Counting those contacts](PREPARATION_PULSES.md) changes the conclusion.

## Why one chamber still fails

Choose two positive inputs with identical i,a,b+c and splits differing by a multiple of three. Any fixed positive polynomial preparation using pooling, ordinary products, copies and stocks produces two packets of equal support with equal i,a,b+c. Their B counts still differ by a multiple of three since the original inputs agree coordinatewise modulo three. Identical outputs already lose the distinction. Otherwise the B and C counts on both sides are positive.

* If BC is available, choose opposite orientations. Each side consumes one unit of its own excess, retaining the other type. Repeat until the packets agree.
* With both BB and CC, use BB on the B-rich side and CC on the other. Each such step closes three units of B gap. All these paired steps have equal weights and pulse counts.
* With at most one self contact among B,C and no BC, take BB as the available one by symmetry. On the B-poor side exhaust BB, mimicking each event on the other side. Both retain C. Complete the poorer run using orientations of AB and AC that keep their B or C partner. Every remaining step can be copied by the other run, which may delay any extra BB. With neither self contact the same spectator choices suffice.

A complete record on one input can therefore be a prefix of a record on the other. Pulses give no bound on the wait for the next event. The control checks explicit histories for every one of the 1,024 unordered selections. The conclusion assumes a single prepared chamber with no later interventions.
