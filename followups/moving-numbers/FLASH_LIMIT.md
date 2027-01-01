# Can every binding time replace the entrance counter?

Experimental timing limit · [Pairing](MATCHED_PAIRS.md) · [Receiver](COUNTED_COMPARE.md) · [Verifier](flash_limit.py) · [Control](flash_integrals.py)

**The best possible observer still makes about 36.47% errors on one specific pair of twelve-letter cases.** This is a binary test under equal prior probabilities. It is neither the measured error of a device nor a bound on readers that can see free particles or arrivals.

Take T signal particles per input. Use the usual sign reversal and close the vessel before timing begins. Put m=T−1. Each A,B pair binds at rate ρ and emits one visible flash. Give the observer the exact rate, start time, every flash time and even confirmation that the last flash was the last.

| Input | Initial A | Initial B | Flashes |
| --- | ---: | ---: | ---: |
| A match with one B missing | m+1 | m | m |
| Intact words one index apart | m+2 | m | m |

The two required answers are incomplete and different. Random holding times carry information despite the identical final flash counts.

## More generally

Compare initial excess d against d+1 at the same minority count m, for integers d≥0 and m≥1. With j pairs left to make, measure the next wait Xⱼ in units of 1/ρ. The independent exponential rates are j(j+d) in the first case. This is the well-mixed [pair propensity assumption](https://pmc.ncbi.nlm.nih.gov/articles/PMC2693469/) with no competing processes. Dividing the second joint density by the first gives

    U = exp(−Σ j Xⱼ)
    likelihood ratio = (m+d+1) U / (d+1).

The prefactor telescopes. Choose the larger surplus if U > x = (d+1)/(m+d+1). This minimizes average error point by point.

Under the first hypothesis the terms j Xⱼ have rates j+d. Their sum has the law of the time of the m-th death among m+d independent unit exponential lifetimes. The earliest of r such lifetimes has rate r, and the survivors restart by memorylessness. Exponentiating the negative lifetimes gives independent uniform draws, reversing their order. Thus U is the (d+1)-st smallest draw. Its probability of being at most x is the chance of at least d+1 successes in m+d independent trials of probability x.

Under the second hypothesis add one draw and require one more success. The two probabilities differ precisely when the original trials have exactly d+1 successes and the extra trial fails. At the crossing x this is the total variation distance. Hence

    TV = choose(m+d,d+1) x^(d+1) (1−x)^m
    best average error = (1−TV)/2.

When m=0 both records are empty. As m grows at fixed k=d+1 the distance tends to k^k exp(−k)/k! by the exponential limit. For the table d=1 and the limiting error is 1/2−exp(−2). At twelve letters m=155,485,134, giving 0.364664718. The control integrates the two polynomial densities exactly for 300 small cases.

## Which constants matter?

Changing the common rate merely changes the unit of time. The number e enters because the assumed waiting times are exponential and the large count limit produces the same exponential. The 2 is fixed by the two hypotheses. With a binding rate proportional to j alone, all waits agree in distribution and the error returns to 50%. In contrast a reliable entrance count separates the rows perfectly. These observations locate the limit in a particular interaction and observation rule.
