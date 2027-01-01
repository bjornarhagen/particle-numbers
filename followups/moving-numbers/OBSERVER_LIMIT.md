# Why more ordinary processing cannot improve a single random look

Experimental · [Sampling difficulty](READOUT_COST.md) · [Endpoint calculation](observer_limit.py) · [Exact distribution checks](label_channel.py) · [Alternative detector](MATCHED_PAIRS.md)

**Under the specified random-label sensor, any program of sums and products on the six-weight table can be simulated from one raw A/B look per reported particle.** This includes reusing the same packet multiple times. More arithmetic gates alone cannot reduce the statistical price of reading its order.

Fix I and C counts and T>0 total A and B. Write θ=count(A)/T. The initial packet lies between the all-B and all-A splits with interpolation parameter θ. Either endpoint is a legitimate packet, even if it cannot be reached by the word writer. In [triangular coordinates](THREE_READINGS.md), w,u,v stay fixed and h changes affinely with θ.

Take any expression using this packet, known constants, pooling and multiplication. Its first three coordinates are independent of θ and the last remains affine. Indeed h(xy)=u(x)h(y)+h(x)v(y), even when both expressions contain the same original packet. Thus the actual output is

    (1−θ) times the program output on the all-B split
      + θ times the program output on the all-A split.

The two endpoint outputs have equal total counts and equal combined A,B counts. The only moving direction is A−B. For a uniformly sampled label from the full output, or from its A,B subset when nonempty, the label distribution is therefore the same interpolation between two known distributions.

To simulate the processed observation, take one random A/B sample from the original with replacement. On B draw from the first endpoint distribution, on A from the second. This reproduces the exact law and needs no knowledge of θ. It is an information bound. Simulating the known endpoints could itself cost computation. Fresh conditional samples can be simulated in the same way when the next expression is chosen using earlier labels.

Consequently [the raw sampling lower bound](READOUT_COST.md) still applies. The result assumes separate draws with replacement and no information in timing, probe failures, particle positions or count measurements. A device that binds pairs, performs a census, or branches on a hidden count is more powerful than the modeled sensor. The exact controls check repeated use of the unknown in both operands and 576 endpoint distribution comparisons.
