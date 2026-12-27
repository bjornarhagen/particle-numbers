# 134 · Six marks have one way to hide from every triple

**On 27 slots, eighteen exact cubic readings suffice to identify any six-mark pattern up to rotation. Seventeen can fail.** Use the same retention at every step, for example 1/7. For six marks on any ring, all triple counts determine the pattern with just one family of exceptions.

Put these marks on twelve slots.

| Ring | Positions |
|---|---|
| X | 0, 1, 3, 4, 5, 8 |
| Y | 0, 3, 4, 5, 7, 8 |

The rings differ by moving one mark to the opposite side. Count all starts where a given triple of offsets is marked. **Every** such count agrees, including repeated offsets that give pair counts. Consequently the average cube of any common linear filter agrees. A simple four-mark test breaks the tie. The offsets 0, 1, 2, 4 occur once on Y, starting at 3, and never on X.

At length 12d, multiply all these positions and offsets by d. The triple tie persists. The first difference in complete word counts comes at width 4d+1. Up to rotation and exchange this is the only ambiguous pair for exactly six marks, one pair at each multiple of twelve. The argument combines a [written reduction](PLAN.md#reduction-to-a-small-cyclic-group) with two finite checks. We make no claim of priority. [Keleti and Kolountzakis](https://arxiv.org/abs/math/0603415) study which cyclic groups permit reconstruction of every subset, allowing the number of marks to vary.

## Why one retention works

At each starting point read the current bit, plus r times the previous bit, plus r² times the one before that, continuing through a window of t bits. Cube that sum and add the cubes over all starts to obtain Pₜ. Each starting point uses the same window length. Save one number for each t, starting at t=1.

Combining three successive readings cancels the terms that miss either endpoint. At r=1/7 the [result after scaling](PLAN.md#a-single-exact-retention) is an integer. Its last base-seven digit gives the number of marked endpoint pairs. Subtract their contribution and divide by two. Each remaining digit gives the count of triples with a particular interior mark. With six marked starts no count exceeds six.

Here seven is a convenient **digit base**. In the [original seven-step example](../102-windows/), seven was the **length of the first word** that exposed a difference. The two roles are independent.

At K=floor(2n/3) readings the few triples that fit no window can be recovered by [summing over the third position](../129-recovery/PLAN.md#what-hₖ-already-determines). At n=27 the [hardest pair](../126-gaps/) agrees on every word through width 17. Thus eighteen is sharp. This identifies the input pattern. Further information would be needed to predict its wave dynamics.

**Precision matters.** The direct decoder can scale the eighteenth raw reading by 7⁵¹ and round to an integer. An absolute error strictly below 1/(2·7⁵¹), about 3.97 × 10⁻⁴⁴, suffices for that rounding. This conservative bound applies to recovering the exact integer with this procedure. It gives no lower bound on the precision needed to distinguish candidate rings.

## Why every other six-mark pair is exposed

Here is the logic of the [proof](PLAN.md), including the two checks it depends on.

1. **Force five shared marks.** Root each ring at each of its six marks. Write one binary row for the pattern seen from each root. The dot products between columns give the triple counts. Equality of these dot products forces two moment identities for the overlap sizes between rooted patterns. Of 21 candidate row types, [only two survive](overlaps.csv) if no overlap reaches five. Both lead to a contradiction. Thus some rotation matches five marks.
2. **Bound the remaining separation.** Now the two rings differ by one move. For any lag untouched by the move, equality of triple counts forces the set of starts at that lag to be invariant under that move. Group slots by repeatedly applying the move. The [two cases](PLAN.md#move-one-mark), depending on whether any such group is full, use [Kneser's counting bound](https://arxiv.org/abs/1303.3539) and the six-mark restriction. They reduce the ring to at most sixteen positions after removing a common spacing.
3. **Finish on small rings.** The independent enumerations at n=6 through 16 checked all 1,348 six-mark rotation classes and 862 pairs with equal lag counts. Only X and Y above tied on all triples. Restoring the common spacing gives exactly the family stated above.

The first and last steps use finite integer calculations. The cases for unrestricted ring size rely on the written argument. The code does not formally verify that argument.

## Attempts to break the result

[Across n=6 through 30](sizes.csv) we checked 99,055 six-mark rotation classes. Of 55,568 distinct pairs with matching lag counts, 55,541 first differed on words and on triples at the same width. For 25 pairs a word distinguished them earlier. Two tied on all triples, at lengths twelve and twenty-four.

| Slots | Pairs matching every lag | Word earlier, then triple | Permanent triple ties | Latest finite triple distinction |
|---:|---:|---:|---:|---:|
| 12 | 69 | 0 | 1 | 7 |
| 15 | 248 | 1 | 0 | 10 |
| 21 | 1,617 | 1 | 0 | 14 |
| 24 | 3,852 | 1 | 1 | 15 |
| 27 | 6,096 | 2 | 0 | 18 |
| 30 | 11,384 | 2 | 0 | 19 |

The [controls](controls.csv) confirmed the permanent tie and the four-mark distinction at spacings 1, 2, 3, 10 and 137. At the largest spacing that fourth-order test first fits in 549 slots. Increasing the mark count breaks the classification. Seven-mark masks 635 and 889 on fourteen slots tie on every triple even though twelve does not divide fourteen.

## Further deductions after the plan

The scripts check the base-seven argument. The next two results are separate written deductions for exact histories, reviewed independently. The first uses a full lap. The second takes only K readings.

### Every positive rational retention other than one works in a full lap

Take r=a/b in lowest terms, a≠b. For two histories that agree, write Δ for X minus Y, C for pair counts and T for triple counts as in the [plan](PLAN.md). For w=1 through n−1 the endpoint cancellation gives

    ΔC(w)(a^w+b^w) + 2 Σ_{0<j<w} ΔT(j,w) a^(w−j)b^j = 0.

The sum term is divisible by 2ab. Since a^w+b^w is coprime to ab, ΔC is divisible by ab, and by 2ab when the parities differ. This exceeds six except for {a,b}={1,h} with h=2,3,5. The minimum possible nonzero difference m is then 4,3,5 respectively. The smaller pair count is at most 6−m, bounding the opposing triple contributions by 2(6−m) times the sum of hʲ for 1≤j<w. Since 2(6−m)≤m(h−1), this is strictly below m(1+h^w). Thus all C agree.

For positive gaps u+v+s=n form the polynomial

    F(x,y,z) = Σ ΔT(u,u+v) x^u y^v z^s.

Cycling the gaps preserves each count. The endpoint equations give F(b,a,z)=0. Homogeneity gives the factor ax−by, and cycling gives ay−bz and az−bx. The three distinct primitive linear factors divide F jointly over the integers. In lexicographic order x>z>y the leading coefficient of their product is ab². In order x>y>z it is −a²b. One has magnitude at least four.

But each T is an intersection of two subsets of the same six marked starts, of known sizes C(u) and C(u+v). Its possible range has width at most three. Thus every coefficient of F has magnitude at most three, impossible for a nonzero integer multiple of that product. All triples agree. At r=1 the assumption fails and equal weights tie reflected copies.

### Retention 1/3 already works through K

With only K readings, the same pair argument recovers the lags seen so far, and reversal gives the others. Suppose a triple differs at endpoints 0,w with w<K. Choose the first interior offset j with a difference. Dividing the endpoint equation by 3ʲ shows that this difference is a multiple of three. The intersection bound forces a count of three on X and zero on Y after exchanging names. At each of the three vertices apply the same bound. All three pair counts must be three.

There are eighteen incidences of Y marks in all translates of this triangle and nine marked pairs. No translate has all three positions marked, so exactly nine translates have two marks and all others have none. With bit addition modulo two,

    Y(i) + Y(i+j) + Y(i+w) = 0    for all i.

Adding this relation at shifts 0,j,w doubles its offsets because repeated terms cancel. Every doubled relation still gives pair counts three. Indeed every occupied vertex must have exactly one occupied companion, so each two of the three lag counts sum to six.

Let D be the subgroup generated by j,w, of order N. Every coset has even weight by summing the relation inside it. A coset with two marks would have one pair at each of j,w,w−j, forcing all three offsets to equal the same distance up to sign. Then N=3, which would require w=2n/3, outside the observed range. Thus all six marks lie in one coset, and so do X's by their common lags. If N is even and exceeds six, the doubled relation forces the same conclusion inside a single parity class. This contradicts a positive count at the odd generator among j,w in D. At N=6 the whole coset would be marked.

For odd N, work modulo two on the pair counts. Multiplying the relation by shifted Y and summing yields

    C(t)+C(t+j)+C(t+w)=0.

Reversal gives the same equation with −j,−w. Shift that one by j+w and subtract to get C(t+j+w)=C(t) modulo two. Thus along j the parities repeat 0,1,1 from C(0)=6 and C(j)=3. The directions j and j+w generate D. Consequently 3 divides N and the odd counts are exactly the 2N/3 lags outside the subgroup of multiples of three.

The number of ordered pairs between different residue classes modulo three is at most 24, attained by splitting the six marks evenly. Thus N≤36. The possibilities above three are 9, 15, 21, 27, 33. At least one of j,w generates D, since neither is divisible by three and there is at most one other prime divisor. For N≥15 its multiples by ±1, ±2, ±4 and ±8 give eight distinct lags with count three. Together with the other odd counts this needs at least 2N/3+16>24 pairs. At N=9 the six units have count three. The remaining twelve nonzero-lag incidences force C(3)=C(6)=6 in D. Each ring then fills two of three cosets of the order-three subgroup, making them translates. This contradiction proves all visible triple counts agree. The marginal argument fills the rest.

## Reproduction

Run `python run.py 134` and check the evidence with `python -B experiments/134-six/check.py --details`. The [driver](six.py) uses ordered offsets, endpoint words and integer digit extraction. The [checker](check.py) uses cyclic gap triples, whole words and a rolling integer window. Both use exact arithmetic.

In [sizes.csv](sizes.csv), `same` and `earlier` count finite distinctions among lag-matched pairs. `X` and `Y` give one pair with the latest finite cubic distinction. Bit j indicates slot j, starting at the low bit. `decoded` counts direct history checks, covering all rings through sixteen and an extremal pair at every larger enumerated size. In [controls.csv](controls.csv) the largest dilation uses the triple counts directly. Blank widths indicate no finite distinction or no qualifying pair.
