# Two identical bath experiments can hide incompatible laws

Experimental · [Count ratio](MIXING_READER.md) · [Exact search](finding_weights.py) · [Direct comparison](bath_twins.py)

**Even watching every species at every step with the full bath on either side can fail to establish that ordinary multiplication works.** Here are two tables. Both use the same identity I.

| Table | AA | AB | BA | BB | Strictly positive arithmetic |
| --- | --- | --- | --- | --- | --- |
| T | I | B | B | I+A | (1,1,√2) |
| S | B | I | I | A+B | Impossible |

For S, calling the weights a,b gives a²=b and ab=1. Positive weights then force both to be one. The last product would require 1=2.

On either side the bath U=I+A+B has exactly the same action in both tables. It sends I to U, A to U and B to I+A+2B. All repeated experiments that only apply these transformations agree, including adaptive sequences starting from known inputs and using addition. Their limiting count ratio selects the same row. S fails the multiplication test even with perfect instrumentation.

In the [binary mixing census](DROP_ASSOCIATIVITY.md) there are 486 distinct records of the two full-bath matrices. Ten records each contain both successful and unsuccessful laws. They include eleven of the eighteen successes.

## What closes the gap

An extra left bath V=I+A+2B suffices here. Subtracting the two measured columns for a given x gives Bx. Then Ux−Bx−x gives Ax. The differences are laboratory analysis of full species counts. Neither a weighted scalar nor just the limiting ratio supplies these columns.

For d species a known unit and d−1 independent left preparations modulo that unit recover an unrestricted bilinear table by linearity. With fewer, pick a nonzero linear form ℓ annihilating the unit and every preparation. A change εℓ(x)ℓ(y)I vanishes in every tested row and column and changes the desired unit-normalized reading on some untested pair. With strictly positive nonunit structure coefficients choose ε small enough to retain positivity. Such starting tables exist, for example equal positive shares of one total particle in every nonunit product. This lower bound is for real tables with arbitrary output precision. The binary pair above is a separate discrete counterexample.

This distinguishes finding a candidate from certifying it. A stable signal, even the unique positive one, is only the first test.
