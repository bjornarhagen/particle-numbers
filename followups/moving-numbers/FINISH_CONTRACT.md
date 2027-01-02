# Can the particles themselves announce that the reading is finished?

Experimental boundary · [Four experiments](ONE_VIEW.md) · [When observation starts](PREPARATION_PULSES.md) · [Verifier](finish_contract.py) · [Control](finish_prefix.py)

**A known upper bound on size is insufficient. Even two possible positive inputs, I and 2I, can defeat a detector built from fixed stocks and ordinary local reactions.** How the detector learns what to expect matters as much as how many particles it can handle.

## What has to be detected?

Keep the [four samples](ONE_VIEW.md) of a packet X=(i,a,b,c). The positive arithmetic reading is W=i+a+2b+2c. The only changes in weight during the experiment are unit decreases. Their four final counts are

    L(X) = (2i+b, 2a+c, i+2b+3c, a+3b+2c).

Their sum is 3W. An external observer can measure W at launch and add up the subsequent changes. Here we ask for a particle that positively signals completion. The signal must never appear while any real decrease remains undelivered. It must eventually appear in every fair run after complete delivery. The four sources progress independently, with arbitrarily long finite delays. A missing decrease can leave the receiver waiting forever.

We separate a positive signal from an estimate that may be withdrawn, a timeout, or a rule that says the answer is ready when a species is absent. We allow local reactions that consume and produce finite multisets. Each chamber and particle type can be distinguished. An available reaction cannot be vetoed by adding extra particles. Fairness allows arbitrary finite postponement followed by continued service.

## The two-input obstruction

For I the record is (2,0,1,0). For 2I it is (4,0,2,0). Let the larger run deliver exactly the smaller record first. Any decision procedure initialized identically on the two cases must face the same evidence. On the small run it must eventually flag. On the large run the remaining decreases could simply be delayed beyond that instant.

Even supplying extra particles that grow with the input cannot fix this for a positive local detector. Suppose the larger case starts with all the particles present in the smaller, possibly with more. Replay the smaller run one reaction at a time. Each step is legal. The difference in populations stays fixed. When a flag particle appears in the smaller run it is also present in the larger. This is the [monotonicity property of Petri nets](https://pure.tue.nl/ws/files/3191961/693452.pdf#page=39). The same argument works with a fixed positive pattern of several flag particles.

The four preparations themselves are ordered this way. Positive sums and ordinary products with fixed stocks preserve componentwise order. The proof therefore also covers a monitor coupled to the samples, provided the samples still owe the prescribed decreases and all its controls have this monotonicity. An externally supplied number W or a register that is **replaced** when W changes need not satisfy this condition.

## Checks and exception

The verifier finds 9,744 strict inclusions among packets with counts through three. The audit replays local events in 320 pairs of prepared chambers. Distinct packets of the **same** weight never have comparable final records. They have equal sums and the [linear inverse](ONE_VIEW.md) separates them. A known exact weight can therefore support a countdown.

The same argument applies to the deliberate zero packet against I. A reset signal alone cannot distinguish zero from a delayed start. A detector should specify what certifies an intentional empty input.
