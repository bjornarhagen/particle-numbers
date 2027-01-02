# How much of the layout survives in a timing distribution?

Experimental finite result · [Tree timing theorem](ORDER_TIME.md) · [Verifier](time_signature.py) · [Control](series_control.py)

**Through 32 slots, the distribution distinguishes every binary layout except exchanges of sibling subtrees.** Just three coefficients from the start of each distribution, together with its starting exponent, distinguish all 26,796 classes at size 32. This exact statement has a severe precision cost.

Two arrangements that differ by exchanging children at any set of forks have identical laws. Conversely we can enumerate the classes without timing information. Start with two leaf types and repeatedly take unordered pairs including repeats. This gives 3, 6, 21, 231 and 26,796 classes at sizes 2, 4, 8, 16 and 32.

## Check without fitting curves

If child distribution functions start at orders a and b, write fⱼ and gⱼ for the coefficients after factoring out those powers. The parent law U satisfies U′+U=FG and U(0)=0. Its order is m=a+b+1 and its coefficients are

    uⱼ = (Σₖ₌₀…ⱼ fₖ gⱼ₋ₖ − uⱼ₋₁)/(m+j),     u₋₁=0.

The leading coefficient is positive. The starting exponent counts all gates plus the number of heavy leaves. Everything is rational. Comparing the exponent and successive coefficients gives the following numbers of distinct results.

| Slots | Classes | First coefficient | First two | First three |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 21 | 21 | 21 | 21 |
| 16 | 231 | 215 | 230 | 231 |
| 32 | 26,796 | 15,153 | 26,289 | 26,796 |

The independent check expands complete exponential-polynomial distributions for all 231 classes at sixteen slots, matching the order boundary and four coefficients. The full means also distinguish these 231 classes exactly. Among arrangements with the same heavy count, the closest pair of means is separated by about 0.0000458 time units.

## Why this is a poor decoder

In the sixteen-slot case with eight heavy leaves the first nonzero term already has order 23. Very short finishes are rare. Even estimating a mean to a small fraction of the final gate's unit standard deviation can demand extensive repetition. Every layout gives positive probability density on the same positive time interval. One trial cannot certify a layout. The information concerns the order in the measuring apparatus. It does not imply that the particle packet itself had a preferred spatial order or that a label-blind clock can tell B from C.

The finite check establishes no theorem at larger sizes and no claim of priority.
