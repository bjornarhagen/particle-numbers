# What changes when the particles have to meet?

Experimental mechanics · [Four local species](WHOLE_WORD.md) · [Enumerate schedules](pair_coverage.py) · [Pulse checks](pulse_views.py) · [Repeated launch](REUSED_PHASE.md)

**The local collision rule and the schedule answer different questions. The rule tells us how to value the species. Which particles meet tells us which regions can share that value.** A complete sweep works. A missed alignment and a repeated one can eliminate every arithmetic reading, including signed alternatives.

## Put packets on a ring

Use n sites. Hold a field of packets X in place and move a second field Y past it. At relative displacement d, particles at i encounter those from i+d. Every cross-pair emits according to a fixed local table with identity I. Collect outputs at i in a fresh buffer. Inputs remain available until the gate ends. Let m(d) count how many of n exposures used displacement d.

    F(X,Y) at i = Σ_d m(d) X(i) Y(i+d).

No division occurs. For m(d)=1 everywhere, the sum of the output packets is precisely the ordered product of the sums. This works for any bilinear table. Storing one copy of each input and accumulating emissions over n steps still requires all pair contacts, plus transport, synchronization, buffering and replacement of the inputs. This is an ideal discrete motion model.

## All real scalar readings on integer packets

Ask for a nonzero map W preserving packet addition and this gate's product. It is determined by its values on single particles. Let dᵢ=W(I at i). A pair of identities gives

    dᵢ dⱼ = m(j−i) dᵢ.

At least one dᵢ is nonzero. Otherwise multiplying any particle on the left by a right identity at a visited displacement forces that particle's reading to vanish. Fix such an i. Then dⱼ=m(j−i) for every j. Every k with m(k)>0 must give the same translated row, so m is invariant under translation by all such k. Its support must be a subgroup H of the ring of positions under addition. It is uniform there and zero elsewhere, with value g=n/|H|.

Off the chosen translate i+H every species has value zero by the same-site identity test, since m(0)=g>0. Inside it, the tests with a left identity make each species weight constant across the translate. Divide those weights by g. The same-site product now shows they form a local unital arithmetic reading w. Conversely each such w and translate gives

    W(X) = g times the sum of w(X(j)) on that translate.

Thus even permitting negative weights cannot fix a nonuniform schedule. Full coverage gives exactly the local readings. On a uniform subgroup with g translates each local reading has g spatial versions. If positivity on every species at every site is required, only full coverage works.

## Controls

At eight sites there are 6,435 displacement multisets with eight exposures. Exactly four admit any reading when the local table has a reading. The spatial multiplicities are one, two, four and eight. The remaining 6,431 all fail. This is a count of multisets, not a likelihood under a speed distribution. A second calculation checks all pulse equations for all three arithmetic views of the four-species table through eight sites.
