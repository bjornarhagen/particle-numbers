# 104 · Which local measurements notice seven slots?

[100](../100-obstructions/) found two patterns on 27 slots that a cubic memory first distinguished at step seven. [101](../101-contact/) used one count from that seven-slot window to predict an early wave response. Change both the measurement and the speed at which it receives information. Ask what the two patterns can hide from **any** local rule.

Each rule sees consecutive binary values. It returns a real number, using the same rule at every start. Sum these numbers around the ring and take X minus Y. Divide by n for a difference of means. This discards a known origin, permits a known orientation and uses no history outside the specified window. A rule can contain many stages of calculation.

## A proposed exact test with eight words

The marks in the first example are

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}.

The seven-slot words have matching counts except for eight. In those eight, only offsets 0, 4 and 6 can have marks. Each choice with an odd number of these offsets marked has one extra occurrence in X. Each even choice has one extra in Y. We checked these exceptions by enumeration before the study. Shorter words match, since omitting either end cancels all differences.

For a rule F, write Fₐᵦ𝒸 for its output on a word that switches on the three marked positions according to the bits a,b,c in order. Then the entire response difference is

    D = F₁₁₁ − F₁₁₀ − F₁₀₁ − F₀₁₁ + F₁₀₀ + F₀₁₀ + F₀₀₁ − F₀₀₀.

This is a third mixed finite difference. It tests whether the effect of changing one bit depends jointly on the other two. For context see [Marichal and Mathonet on measuring interactions](https://arxiv.org/abs/0912.1547). We need the value at the specified words only. A contribution depending on at most two of the three switches cancels. Even a strongly nonlinear rule can give zero.

## Families to challenge

Use the 27 general examples of [100](../100-obstructions/PLAN.md) with p,q,ℓ independently in {3,5,7}, plus (9,9,3), (11,5,3), (13,3,5), (15,7,3) and (17,3,3). Set n=pqℓ. Also use sparse pairs with p=q=3 and ℓ in {3,5,7,11}, formed from the same three marks 0,6,12 and all sites at 1 or 7 modulo 9. The five larger-p examples and ℓ=11 sparse example are new tests. Cases sharing the same local structure are controls, not independent samples.

For each general pair, the first exception should span 2p+1 slots. The two end switches mark offsets 0 and 2p. The middle switch marks the whole group E={2,4,…,2p−2} together. The offsets C={1,3,…,p−2} are always marked in all eight words. Every other offset stays empty. The sparse family uses E={4} and empty C. In both families predict exactly the same signed formula D.

**Argument.** Both patterns contain the progression A={0,2p,…,2p(q−1)}. Put m=pq. Fill B periodically modulo m from q blocks of p slots. For X the even blocks 0,2,…,q−3 have all offsets except zero marked. Block q−2 has odd offsets only. The last block is empty. For Y shift B forward by p. In the sparse case the two B masks are just columns 1 and 7, shifted by 2p.

Inside a window of length 2p+1, at most two sites of A fit. When both fit they are the ends. Split the response into the response to B alone, the sum of separate changes from each included site of A and any residual requiring both ends. The first parts cancel in the ring difference. Translation gives the B-only equality, and A visits every multiple of p modulo m once since q is odd. Thus for each single change and fixed offset within the window, shifting B permutes the backgrounds.

For the residual, the possible starts visit all multiples of p modulo m **except** (q−2)p. If we included that missing start, the residuals would cancel by the same permutation. At the omitted start X has background C and Y has C together with E. Subtracting the missing residual gives the end interaction on C with E minus that on C alone. This is D. The argument works for odd p,q,ℓ at least three. Applied to indicators of individual words, it gives the entire histogram difference. It also proves equality at every shorter length.

Add one direction control found in a prior search over reflection-symmetric masks. On 36 slots take

    X = {0,2,4,6,9,20,22,33}
    Y = {0,2,4,7,13,16,18,20}.

These have the same density 2/9 as the first sparse pair. Their seven-slot exceptions have the above form with p=3, E={2,4} and empty C. They reflect onto themselves under j ↦ 6−j and j ↦ 20−j respectively. Any signed winding reversed by spatial reflection must therefore be zero for each, provided the dynamics, sampling and initial slot shapes preserve the reflections and the winding is defined. A scalar detector can still separate them.

## Measurements and possible failures

* In `words.csv`, check the pair counts at every lag, all shorter word counts, and all exceptions at length 2p+1. Check every binary assignment to the eight exceptional words. The other words can be assigned freely. The fraction of assignments giving a tie should be 70/256, since the number of ones among the four positive and four negative words must agree. This distribution weights assignments equally. It is not a law of physical measurements.
* Use a three-input threshold on offsets 0, max E and 2p. Requiring at least one, two or three marks should give +1, −2 or +1 respectively. Returning one on odd parity should give +4. For any rule valued in [0,1], the absolute sum gap is bounded by 4. If the rule increases weakly with each bit, the interval narrows to [−2,1]. To see this, pair each single-mark switch setting with a different two-mark setting containing it in the expression for D. Their joint contribution lies between −3 and 0, and by rescaling the outputs between F₀₀₀ and F₁₁₁, the bounds follow. The thresholds attain both monotone limits.
* In `filters.csv`, apply nonnegative weights wⱼ across the whole window. Put a=w₀, b=Σ_{j∈E} wⱼ, c=w₂ₚ and s=Σ_{j∈C} wⱼ. Let v be the weighted sum in each actual window. Test raw powers 1 through 4. Expect zero, zero, 6abc and 24abc[s+(a+b+c)/2]. Also sum the fourth power of 2v−(2s+a+b+c), predicting zero because complementary probe settings negate this argument. This centering is specific to the probes. Test equal weights, the two directions of half retention, p steps of averaging the left and right neighbors from the unmodified initial row, and three equal weights on 0, max E and 2p. Test dropping each essential position from the three-weight rule. All sums use integer weights. For normalized weights, divide the cubic sum by the cube of the weight total. It is at most 2/9 since a+b+c ≤ 1, attained by the three equal weights.
* In `ca.csv`, try all 256 [elementary cellular automata](https://files.wolframcdn.com/pub/www.wolframscience.com/nks/nks-ch3-sec2.pdf#page=2). Start with each mask and synchronously replace every bit by the rule on its left neighbor, itself and its right neighbor. Measure population after every update through 2p+1, including the initial population. Before p updates a site depends on too few positions, so every total must match. At update p predict the population difference from the eight exceptional words alone. The local evaluation shrinks each word by one position at each end per update. Compare to evolving both full periodic rings. The fraction of rules which notice the difference, and later detection by initially blind rules, are exploratory.
* **Rule 90.** Replacing each bit by the exclusive OR of its two neighbors should give +4 in the sparse examples at update 3. The output then uses parity of offsets 0,2,4,6, as each is visited by an odd number of paths. In the general family after p updates, the path counts at offset 2j are binomial coefficients (p choose j). The E offsets contribute 2ᵖ−2 paths altogether, an even number. Predict a tie at p in every general case and a tie at 3 on the direction control. Thus a rule seeing the whole new window can still miss the distinction.

At any failed exact identity, retain the discrepancy and recheck the construction. Compare the two propagation speeds at equal spatial reach. Counting occupied positions at launch as memory step one, one-sided motion needs 2p more updates to see the window. Two-sided nearest-neighbor motion needs p. Nothing in these tests forces a later distinction to persist.
