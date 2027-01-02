# What if either half arrives late?

Experimental · [Original two-copy design](TWO_COPIES.md) · [Verifier](late_matter.py) · [Control](missing_members.py)

**One more heavy particle than the capacity suffices as reserve to require both deliveries.** Use the two labelled outlets of the earlier reader. In particular this test does not assume that a blank looks like a delay. Blanks have their own I, and must be genuine.

For a one-slot input I the earlier collector accepts the I of X before the A of XA has arrived. Its four readings then match an empty packet. To close that gap, remove free collection of the original I particles. Instead accept only IA, AI, BB, CC across the two ports, keeping the port order in the light case.

* The two heavy contacts deposit I and their residues as before.
* IA and AI each produce A at one of two working locations according to which port contained the A. At that location allow A to meet a heavy reserve particle. The resulting heavy stays at work. It must meet a second heavy from the reserve. That contact sends I to the collector, A to its proper final location and one heavy back to reserve. Either orientation works in both reserve contacts.

Thus each valid pair funds exactly one credit after both members arrive. With M+1 heavy particles, at most M first reserve interactions can occur. At least one reserve particle is always available. No unpaired or partly processed item can be hidden by the collector reaching M credits. If all requested particles arrive, every maximal run finishes, with weights (a,i,3b,3c) in four passive rooms. The total adds 2(M+1) starting weight. Work before carries is N+2(i+a) contacts. This accounts for every step even when later deliveries are arbitrarily delayed.

## Why one extra matters

With M reserve particles an all-light full tray may perform every first reserve step before any second step, leaving no partners. More generally suppose each IA or AI must first react to A and then produce its own two separate outputs I and A via a private sequence of contacts with stock. The first branching can only be a heavy-heavy contact. Converting the A to a heavy first takes at least one step, so three steps per pair are necessary.

The quantity i+a+3(b+c) decreases by exactly one per table contact. On the full light tray initial pairs and required outputs each contribute 2M. The stock must fund at least 3M, and once introduced a last heavy cannot disappear. Its remaining contribution is at least three, giving a minimum of M+1 stock particles in this class. Pooling the computation, changing the required outputs or keeping an external record can change the answer.

The aggregate check includes 18,564 visits at capacity six, with 77 stalled cases there when the last reserve particle is removed. A second program checks 16,575 partial deliveries and the literal table. These tests cover delays and omissions. Duplicate inputs, false blanks, corruption and incorrect copies remain outside the promise.
