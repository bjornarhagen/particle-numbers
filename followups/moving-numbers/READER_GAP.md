# A stable population ratio can give the wrong product

Experimental · [Repeated bath](MIXING_READER.md) · [Exact family](reader_gap.py) · [Other tables](gap_controls.py)

**Making the packet rules almost associative need not make the long-run count ratio almost multiplicative.** In the family below every raw associativity error tends to zero, while the limiting reader misses a basis product by about a quarter. How strongly the species mix matters.

## Test one table

Let L be left multiplication by a fixed bath in a unital nonnegative bilinear table, in column notation. Require L strictly positive. The table need not be associative. Let w be the positive left Perron eigenvector, wL=λw and w(I)=1. The [count ratio](MIXING_READER.md) still converges to w. Fix a right partner y and let R denote right multiplication by y. For species j define

    fⱼ = w(R eⱼ)/wⱼ,            Pⱼᵢ = wᵢ Lᵢⱼ /(λ wⱼ),
    rⱼ = w((RL−LR)eⱼ)/(λ wⱼ).

Here wᵢ=w(eᵢ). The matrix P has row sums one and r=Pf−f. The number fⱼ is the measured factor contributed by y when applied to species j. It should be independent of j. Its value at the unit is w(y).

Let osc be maximum minus minimum and let δ be the smallest overlap of any two rows of P, the minimum over j,k of Σᵢ min(Pⱼᵢ,Pₖᵢ). Then

    δ osc(f) ≤ osc(r).

Indeed the common part of any two rows cancels when comparing their averages. Each remaining part has mass at most 1−δ. Thus osc(Pf)≤(1−δ)osc(f), and f=Pf−r gives the claim. This is an application of [Dobrushin contraction as described by Gaubert and Qu](https://www.cmap.polytechnique.fr/~gaubert/PAPERS/GaubertQuIEOTD14QuFinal.pdf#page=2).

Consequently the absolute error of a product with eⱼ is at most wⱼ osc(r)/δ. Checking all right partners on the basis suffices. For exact arithmetic it is necessary and sufficient that the row w annihilate each (RL−LR). Full associativity implies this condition but asks more. This test uses only one bath and the output of a scalar reader.

## An equality family

Start with basis I,A,B. Set AA=A, BB=B, AB=BA=0, with identity I. To each of those four products add ε times the full bath U=I+A+B. Let L be left multiplication by U. Use 0<u≤1/4 and set

    t=(1+u)/2,     λ=2+u,     ε=u t/(2λ).

The columns of L are U, 2A+2εU and 2B+2εU. Thus w=(1,t,t) is its positive left eigenvector. The overlap of the A and B rows of P is 1−2/λ. Each of these rows is a mixture of the I row with mass 1−2/λ and its own point mass with weight 2/λ. Hence δ=1−2/λ.

Take y=A. Then f=(t,t+1/2,t−1/2) and Pf−f=−δ(f−t). The spread inequality is attained. The measured error at AB is |ελ−t²|=t/2, tending to 1/4. In contrast all raw triple defects tend to zero by continuity from the original associative table. The independent program checks the exact triples at four rational settings and 600 spread bounds numerically.

The example concerns the reader selected by mixing. It does not preclude another approximate reading. The weight vector (1,1,0) of the unperturbed rule, for instance, has only 2ε basis error after perturbation. A long stable signal and an arithmetic identity are distinct experimental checks.
