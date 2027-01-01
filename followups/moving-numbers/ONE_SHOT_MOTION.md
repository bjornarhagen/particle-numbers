# A correct average can hide fifteen empty outputs in sixteen

Experimental physics and arithmetic bridge · [Shared starts](RING_COST.md) · [Writer](WEIGHT_COST.md) · [Pulse simulation](one_shot_motion.py) · [Literal site check](pulse_words.py)

**A five-letter calculation can give the correct mean for every packet coordinate while losing all evidence of the word in fifteen of sixteen runs.** Scheduled encounters decide whether the stored record ever reaches the detector.

Use g gates and n=2ᵍ sites. Put exactly one letter packet at one site per leaf, with positions fixed independently of the letters. Apply the [bit-selected schedules](RING_COST.md) with one common uniform launch R. There is just one compatible set of gate offsets for these pulses. Exactly one launch gives multiplicity n and every other launch gives zero. If P is the true word packet, the output total is therefore nP with probability 1/n and zero otherwise. This follows from bilinearity, so it applies to the hidden counts as well as to w.

For g=4 the program checks all 32 words at a fixed five-site placement on a sixteen-site ring. The 32 successful packets are distinct. The 480 empty results are identical. The independent check moves fields through all 64 placements of three letters on a four-site ring. This model observes the final packet only.

With a known schedule and a nonzero promised word, an observer can flag absence and divide the successful counts by n. With independent retries the miss probability is (1−1/n)ᵗ after t runs. At sixteen sites, 72 attempts are necessary and sufficient for at least 99% chance of seeing a nonzero output. The expected waiting time is sixteen attempts. Repeating a failed run at a fixed launch never helps. If empty input is legitimate, absence alone cannot certify that it arrived.

A full sweep costs the same number of exposures in this model and never misses a pulse. A controller that knows all positions could also target the winning launch. The comparison concerns blind starts, not an optimal transport device. A reliable mean and reliable individual delivery must be checked separately.
