# When do three walkers first meet?

Experimental · [Equal motion](RING_HEADINGS.md) · [Verifier](ring_first_meeting.py) · [Control](ring_first_meeting_check.py)

Take two or three walkers, all facing the same way, hopping independently at rate one on an n-site ring. Stop at the **first coincidence**, even if a reaction would take longer. The chance of no coincidence by t has a one-dimensional formula, even for three walkers.

## Two sine sums

For a gap j between 0 and n, let Hₒ(j,t) and Hₑ(j,t) sum the following expression over odd and even k respectively, with 1 ≤ k < n.

    (2/n) cot(kπ/(2n)) sin(kπ j/n) exp(−4t sin²(kπ/(2n)))

* For two walkers with gap j the answer is Hₒ(j,t).
* For three walkers with cyclic gaps a,b,c summing to n the answer is Hₑ(a,t) + Hₑ(b,t) + Hₑ(c,t).

Each individual gap has a rate-one jump in each direction. The sine functions vanish at both endpoints and have the indicated eigenvalues for the second difference. On interior sites the initial data are 1 for the odd sum and 1−2j/n for the even sum. The discrete sine coefficients follow by summing sin(kπj/n) and j sin(kπj/n) as geometric sums and their derivatives. Both functions have zero boundary values at all times, including t = 0.

The three gaps are dependent. Linearity lets us apply their joint backward equation to a **sum** of three functions of one gap. Initially that sum is 3−2(a+b+c)/n = 1. At the first coincidence one gap is zero and the others complement each other. Even sine modes give opposite values there. This solves the initial and boundary conditions uniquely on a finite grid.

## As the ring grows

For j/n → x and t/n² → u > 0 replace each summand by

    4 sin(kπx) exp(−π²k²u)/(kπ)

and sum over all positive k of the same parity. Indeed 4 sin²(kπ/(2n)) ≥ 4k²/n² and cot θ ≤ 1/θ, giving a summable bound for times bounded away from zero on this scale. For three equal gaps and u = 1/15 the pair and triple probabilities approach about 0.571066 and 0.118969. The repeated factors of π here come from the sine boundary conditions.

The control compares these finite sums at fixed hop counts with integer path counts, using the embedded step eigenvalues 1−4 sin²(kπ/(2n))/m for m walkers. The displayed decimals are illustrative.

For context, Doumerc and Moriarty study the corresponding [Brownian exit problem on a circle](https://arxiv.org/abs/0707.2009). The calculation above derives the finite directed-walk case directly. A reaction of finite rate and the headings **after** it require a separate argument.
