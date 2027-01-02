# Two timing tests for the same delayed signal

Experimental cross-check · [Moment construction](RING_LATE_MOMENTS.md) · [Finite decision](RING_TABLE_EQUIVALENCE.md) · [Separated stacks](RING_INTERVAL_WORDS.md) · [Verifier](ring_timing_check.py) · [Control](ring_timing_check_control.py)

The [moment example](RING_LATE_MOMENTS.md) predicts an exact first launch size. We tested the general finite procedure against this independently designed family. In each case its donor check passed and its product check found a difference. We can exhibit the distinction with the separated control stacks used in the general argument too.

Begin with two Y₊ names together, then j singleton a controls at spacing two, then a distant unit. Set retention to 2/3 and the last gap to 2j+1. The prefix formulas give the following differences in right-heading mass at j = r−1.

| r | Particles | Right-heading mass difference |
|---:|---:|---:|
| 2 | 4 | −1/108 |
| 3 | 5 | 1/7776 |
| 4 | 6 | −1/540000 |
| 5 | 7 | 1/61509375 |

The starting difference is εh. Until its total mass becomes nonzero, multiplication by a resets its product term to zero. Each remaining B operator multiplies entry i by p vᵢ. Thus all shorter words made of these singletons have zero final contrast. At the first nonzero length j the right-heading mass difference equals the normalized middle-stack signal divided by 2^(j+1) j!. The code checks these fractions directly from the sequence operators. The earlier study separately enumerates the middle-stack histories.

A second check applies every named partner and all three branches to signed vectors with vanishing low moments. It verifies 960 cases across five table sizes and two positive retention probabilities. At zero retention the row calculation collapses to mass alone, as it must since all labels then have identical motion and each contact removes one unit of weight.

These comparisons test the formulas on specific families. They cannot establish the general theorem by enumeration. The small numbers in the last column are coefficients in a timing calculation. They are not probabilities of seeing the whole event in a measured time bin.
