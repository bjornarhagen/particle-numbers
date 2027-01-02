# Reading one light on shorter tracks

Experimental · [Timed launch](RING_TRIGGER.md) · [Statistical test](RING_AFFINITY.md) · [Verifier](ring_serial.py) · [Control](ring_serial_check.py)

With **one unknown light** and two identical heavies on 128 sites, equal unit hop and reaction rates, a deadline of 256 and 62 independent launches suffice for both errors below 1%. Start the heavy particles opposite each other and put the unknown light at the same site as one heavy. The observation in each launch is the single bit indicating weight below four.

This is a readout of one unknown bit. Aggregating a whole input adds a real cost. The comparison with the [small three-particle test](RING_STOP.md) changes the stock, track, launch geometry and observation schedule. We cannot attribute the improvement to any one of those changes alone.

## A bound without enumerating the whole state space

For an I input the heavy directions stay equal until they interact. The chance x of the like heavy pair reacting by T in isolation is an **upper bound** on a positive readout. The I contact leaves its heavy unchanged in law. The ordinary weight cannot cross the threshold without a heavy reaction.

For A, form a sum of three independent auxiliary times.

1. A selected heavy reacts with the light. Use the same starting site, or the trailing heavy at distance n/4. Rates toward and away from contact are 3/2 and 1/2.
2. Two oppositely moving heavies react, starting n−1 forward steps from their meeting. Relative advance occurs at rate two. This starting gap gives the slowest law because any shorter distance removes an initial sequence of exponential waits.
3. Two newborn lights starting together react. Their gap steps at rate one each way. A reaction with the remaining heavy can only make the first visible loss earlier.

Write P for the chance this sum finishes by T. Until any heavy-heavy reaction, the first light-heavy event is no later than the selected one on the free paths. The possibility of an earlier heavy reaction costs at most x by a union bound. Conditional on a first light reaction, the order reverses a heavy half the time. After reversal use fresh randomness for the last two bounds. Thus the positive chance under A is at least y=max(0,P−x)/2. This argument does not assume independence between premature contact and the time to the first approach.

## Conservative computation

Uniformize each auxiliary gap at rate 2+κ. At each proposal either move or check for contact. All three stages use that same proposal clock. The program works backward simultaneously for like survival and for completion of the three nested stages. It rounds each partial probability **down** on a grid of 10⁻¹⁴. Nonnegative linear updates preserve lower bounds. A lower bound on like survival gives an upper bound on x.

To mix over Poisson counts of integer mean μ, start at μ with relative weight one. Recur toward both tails by ratios at most one. After j steps away from the mean, the weight error is at most j grid units. Use lower weights for the numerator, upper weights and a geometric upper tail for the denominator. The program keeps only lower bounds for P and y. An independent forward recurrence checks the stage order and compares the rounded results with exact fractions.

Use the likelihood test for the two Bernoulli endpoint laws (x,1−x) and (y,1−y) when y>x. It is a threshold on the number of positive results. Both errors can only improve if the actual I chance is lower or the A chance higher. The affinity bound gives the reported sufficient counts.

| Sites | Contact rate | Light starts at | Deadline | Sufficient copies |
| ---: | ---: | --- | ---: | ---: |
| 64 | 1 | one heavy | 64 | 221 |
| 128 | 1 | one quarter lap | 384 | 72 |
| 128 | 1 | one heavy | 256 | 62 |
| 128 | 4 | one heavy | 256 | 25 |
| 128 | 16 | one heavy | 128 | 19 |

These were selected from n=8,16,32,64,128, κ=1,4,16 and T/n=1,2,3,4,6. At eight and sixteen sites the bounds do not certify any gap on this grid. A failed bound is inconclusive. The control also uses κ=2 for the discrete recurrence. No optimum is claimed.
