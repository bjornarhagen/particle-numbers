# Two incomplete sweeps can repair one another on average

Experimental dynamics · [Failure under reuse](REUSED_PHASE.md) · [Schedule pairs](contact_cure.py) · [Direct pulses](pulse_control.py) · [Larger trees](RING_COST.md)

**We can sometimes reuse the same random launch position without bias.** At four sites, use shifts 0 and 2 twice each for one gate, then shifts 0 and 1 twice each for the next. Add the same uniform launch position to every shift. Each run can still be far from its mean.

Take three fixed fields and two gates, with either grouping. Given the three input sites for one monomial, each gate has a required relative offset, say i,j. With a shared uniform shift R and unshifted multiplicities m,k the expected number of contributions is

    (1/n) Σ_R m(i−R) k(j−R).

It must equal one for every i,j. Single-site pulses can isolate each combination, and linear expansion makes the condition sufficient. Equivalently each cyclic shift of one profile has dot product n with the other. This is a statement about the mean of the total in a fixed tree. It works for packet products by bilinearity.

Identical schedules require Σ m(i)²=n and hence uniformity. For the proposed four-site pair every overlap has exactly one position with both multiplicities two. Each pulse triple therefore yields four with probability 1/4 and zero otherwise. Its mean is one but its variance is three. A deterministic full sweep would give one on every run.

| Sites | Displacement profiles | Ordered pairs passing | Passing with neither profile uniform |
| ---: | ---: | ---: | ---: |
| 2 | 3 | 5 | 0 |
| 3 | 10 | 19 | 0 |
| 4 | 35 | 101 | 32 |
| 5 | 126 | 251 | 0 |

Each profile is a multiset of n shifts. The individual sweep still has n exposures. The proposed repair trades independent launches for two programmed schedules and phase locking. We count contacts separately from the travel and waiting time of an implementation. [More gates](RING_COST.md) require more than checking pairs.
