# One reference for several numbers

Experimental · [One packet](SINGLE_OBSERVER.md) · [Finish signal](TWO_COPIES.md) · [Verifier](common_reference.py) · [Control](common_schedule.py)

**The inputs can agree on a common distinction without anyone naming B or C.** All packets are recovered up to one simultaneous exchange. Keeping this relationship matters when the numbers are added or multiplied.

## Set up a balanced population

For each packet X=(i,a,b,c), prepare separate X and **AX**=(a,i,c,b) rooms. Left multiplication exchanges both pairs. Across all packets together there are H copies of B and H copies of C where H is the total original heavy count. No one needs to measure H. Use one isolated selector A and two empty positions for a travelling reference. Keep two empty output bins per packet.

1. Select any heavy Y in any AX room by AY. The opposite heavy appears in position zero. If H=0, no selection is needed.
2. In either position allow the reference to meet a remaining heavy of the **same** type from any source. Both BB and CC give I, A and the opposite heavy. That heavy becomes the new reference at the other position.
3. At position zero send the released I to the collector. At position one send it to inert waste. If the source was X, send A to that packet's bin numbered by the departing position. If it was AX, send A to waste. All deposits happen together.
4. Also let the collector take every original I, one per empty slot and the prescribed capacity padding. Carries can overlap any source work. No other contacts occur.

The initial selection needs an ordered contact. All later heavy encounters can be unordered. Eligibility checks equality. At either position the destinations for BB and CC are identical. In particular there are no separate named B and C outlets. Correct loading, separation of sources and complete selectivity are assumptions.

## Why it finishes

For H>0, call the first reference type plus. Selection consumed a minus particle, so the remaining sources hold H plus and H−1 minus. They must be used alternately starting with plus. Whichever source is chosen, the next required type is available until all 2H−1 encounters have occurred. The last encounter is at zero. Exactly H new I particles enter the collector, including the last release. The other H−1 are inert.

If N is the total population of the input packets, there are N−H original identities across the two preparations. Thus M slots produce exactly M collector units including the blanks. The [carry invariant](TWO_COPIES.md) proves the first top particle certifies completion. Each contributing unit either exists or will be created, and the final credit from heavy encounters cannot be emitted while one remains. With H=0 all units exist at launch. No empty-input test is required.

The two original source weights and two bin weights per packet are now

    (a, i, number of plus, number of minus).

Which label is plus is immaterial as long as it is the same for all packets. In particular there is no need to remember which AX donated the reference. The particles themselves never compute an external inverse. The source price is twice the sum of input weights plus one A, blank identities and carry padding. There are 2H sequential heavy contacts including selection, and M+popcount(padding value)−1 carries. Unused products remain as explicit waste. The setup still programs an agreement test and an alternating route.

## Controls

The verifier checks 768 initial selections and 643,056 state visits with two packets, including bin histories. The independent replay uses literal source tables, delays collection and interleaves carries on up to eight packets. All 800 seeded runs and 16 additional light or empty cases agree up to a common swap. Swapping all labels at once preserves the entire weight history. Distinguishing a simultaneous exchange would require an external asymmetry.
