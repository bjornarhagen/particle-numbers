# Can the last particle announce itself?

Experimental · [Prior arrival question](ARRIVAL.md) · [Matching reaction](MATCHED_PAIRS.md) · [Verifier](completion_order.py) · [Control](prefix_sequences.py)

**A receiver can recognize a complete packet as soon as its last particle arrives exactly when no permitted packet can be made by removing particles from another.** It must also have a physical way to distinguish a valid zero from no transmission.

## The contract

There is one batch after a known reset. A sender chooses one of finitely many nonempty packets. A receiver gets species labels one at a time in arbitrary order. Each intended particle arrives at most once. A delay can be arbitrarily long, including forever. There are no invented or relabeled particles. The receiver must wait on every incomplete prefix and acknowledge a complete packet irreversibly. The aim is to detect completion, not to declare that a missing particle can never appear.

Write x ≤ y when each species count in x is at most the corresponding count in y. If x ≤ y and x differs from y, the sender of y can deliver exactly x first. Anything the receiver does on x can happen before the rest of y arrives. Even a private clock, memory and internal reactions cannot provide a completely safe finite acknowledgment on that common history. If an empty packet were valid it would also be indistinguishable from silence.

Conversely, count arrivals and acknowledge the first time the current vector belongs to the permitted set. It cannot be a proper prefix of a larger valid packet if distinct members are incomparable. A zero can be a nonempty balanced packet. A missing transmission keeps the receiver waiting.

This is the antichain condition in [Tom Verhoeff's overview of delay-insensitive codes](https://pure.tue.nl/ws/files/2011078/8837761.pdf#page=4), applied to particle counts. For example, (2,0), (1,1), (0,2) work together, while adding (1,0) breaks the test. The code enumerates all 511 nonempty subsets of the two-species grid with counts zero through two. Exactly 18 work. An independent event-order enumeration agrees.

## Why a bound matters

With a fixed finite list of species no infinite set of distinct count packets can pass. Every infinite sequence of nonnegative integers has an infinite nondecreasing subsequence. Either some value repeats infinitely often or one can choose successively larger values. Apply this one coordinate at a time, taking a subsequence each time. The final sequence contains comparable pairs. This is the elementary sequence proof of Dickson's lemma.

Counting all species and recognizing membership may itself require a large apparatus. Ordered transport, resets, deadlines and separate closure events change this contract. The [original four-species writer](LENGTH_OVERLAP.md) gives an explicit test case.
