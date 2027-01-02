# One random exposure and one exact average

Experimental · [Mean trajectory](MEAN_WEIGHT.md) · [Balanced preparation](WELL_MIXED_VIEW.md) · [Verifier](one_exposure.py) · [Control](exposure_forward.py)

**One observation rule can separate all finite packets up to a global B/C exchange.** This is an exact-real identifiability result. It gives no finite precision or efficiency guarantee.

Prepare X+B+C in each trial. Run all contacts in a single vessel. Stop at an independent exponential time of fixed rate q>0 and weigh once. Average the weights across fresh trials. The mathematical observable is the **expectation** Aₓ(q) of that one measurement. The stopping time need not be recorded.

## Why a universal setting exists

For any state x, let r(x,y) be the rate of transitions to y. Conditioning on which event happens first gives

    Aₓ(q) = [q W(x) + Σᵧ r(x,y) Aᵧ(q)] / [q + Σᵧ r(x,y)].

Every transition decreases i+a+3H. Thus this finite recursion is a rational function of q, with no positive pole. Expanding in powers of 1/q gives W, GW, G²W and so on as successive coefficients. To see this, rearrange as A=W+GA/q and substitute repeatedly. The [derivative calculation](MEAN_WEIGHT.md) proves that two different classes have different coefficients within the first five. Hence their functions differ, even for different starting weights. No separate initial weight measurement is needed for this separation argument.

Each pair can coincide at only finitely many positive rates, the roots of a nonzero polynomial. There are countably many finite packets, so almost every fixed positive rate separates all classes simultaneously. This holds for each fixed set of known positive reaction rates with λ≠μ.

For **rational** rates in the chosen time units, every exceptional clock rate is algebraic. For example q=π in those units works because [π is transcendental](https://mathworld.wolfram.com/Pi.html). Any other positive transcendental value works equally well. This is a choice of instrument setting. Nothing in the table selects π. Rounding such a rate to a rational number removes this general proof. A finite catalogue can instead be checked at an ordinary rational rate.

## What one number does and does not buy

The mean need not be additive or multiplicative. It is a readout of the dynamics. Ordinary initial W remains the arithmetic reading. Separate observations still lose relative signs between independently prepared inputs. Joint sums can restore them as in the [relative arithmetic experiment](RELATIVE_ARITHMETIC.md).

At λ=2, μ=1 all seven tested rational settings distinguish the 218 classes through original weight ten. At q=1, I and A after adding the balanced pair give 843/224 and 1665/448. A second implementation propagates probabilities forward until the observation clock fires, checking both moments in 74 cases. Equal rates still erase the split.

An expectation is not one physical sample. Distinct averages cannot remain uniformly separated. For example the number of packets of even original weight W with i=0 and b≥c alone grows quadratically in W, while the entire output interval has length at most W+4. Increasing input size therefore forces arbitrarily close means. The idea trades measurement channels for precision and repeated preparation.
