# What if there is no control over orientation?

Experimental classification · [Contact rule](CONTACT_REDUCTION.md) · [Two directions](TWO_DIRECTIONS.md) · [Verifier](no_orientation.py) · [Control](mask_checks.py)

**There is a tradeoff between remembering the entire split and shrinking the two hidden populations.** Allow any subset of the ten unordered pairs, with both orientations possible whenever the two types differ. This gives 1,024 fixed selections. They all terminate by the same decreasing quantity H.

Hold i,a and b+c fixed and consider positive populations with different b,c. The following classification concerns what can be retained in the terminal state for every schedule.

| Allowed contacts among A,B,C | Selections | Consequence |
| --- | ---: | --- |
| At least one of AB, AC, BC | 896 | Neighboring interior splits can merge |
| None of those, neither BB nor CC | 32 | Both hidden counts survive |
| None of those, exactly one of BB and CC | 64 | An integer distinguishing the splits survives |
| None of those, both BB and CC | 32 | B,C at rest depend on one residue modulo three |

For a mixed pair, one order gives one more B and one fewer C than the other. Choose opposite orientations for neighboring splits to coalesce in one step when each has enough partners. The remaining history can be identical. This is a worst-case statement. It does not say every schedule forgets.

Without those three pairs, identity contacts and AA cannot change b or c. BB alone preserves b+2c and CC alone preserves 2b+c. Either quantity together with the initial total distinguishes every split. With both self contacts the difference b−c changes by three in either direction. If b+c was positive, the final pair of counts is (1,1), (1,0) or (0,1) according to residue 0, 1 or 2. Two starting splits three apart can coalesce in one step by applying CC on the C-rich side and BB on the B-rich side. The trit concerns the B,C counts. Other terminal counts may also depend on order.

To bound b+c at rest on arbitrarily large starts, both BB and CC are necessary. With no BB, choose orientations of mixed contacts that retain B. Then b never decreases. The same argument applies to C. Hence no fixed orientation-blind selection can both compress those populations to bounded size and preserve all distinctions in the terminal state.

The audit tests every unmixed selection on 256 small populations and the verifier checks 6,496 one-step mergers. The earlier two-chamber construction gets around the tradeoff by retaining large populations and using more than one sample.
