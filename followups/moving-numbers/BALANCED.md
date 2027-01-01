# When two moving zeros meet

Experimental · [Wave equations](TRAVELLING.md) · [Exact checks](balanced.py) · [Separate evolution](balanced_grid.py)

**Silence and cancellation can both represent zero, yet leave different readings on the entire output interval.** In the reciprocal string model, send a positive lobe followed by its negative on both inputs. Each signed area is zero. The first predicted product vanishes. The actual output has a small contribution proportional to the cube of the coupling. We prove its sign at sufficiently weak coupling. An identically absent input leaves the detector exactly still.

This distinguishes the exact wave readings. The difference may be too small to change a rounded integer. It arises in a specific nonlinear wave model with supplied forces.

## A calculation with two sensors

Use a single encounter in the [coupled equations](TRAVELLING.md) and read at T=1. Write s=t−x and y=t+x. Use f(s) for the incident strain, g(y) for the other displacement. Both are smooth enough for the characteristic equations, supported in [0,1]. Let w be the detector displacement, q the source strain and v the actual second displacement. The measurements are w(0,1) in space-time coordinates and the integral of p=−wₜ over 0≤x≤1. The former equals minus the integral of the detector strain since w(1,1)=0.

Define F,G by integrating f,g respectively from zero. Integrate F,G again to obtain J,H and integrate H once more to obtain K. Write A=F(1), M=G(1), B=∫g²G, C=∫g³. Unless indicated, integrals run from 0 to 1.

    w(0,1) = ε A M / 4 + ε³ W + O(ε⁵)
    ∫ p dx = −ε A M / 4 + ε³ P + O(ε⁵)
    128 W = A³ K(1)/3 − A M³/3 − 4 B ∫F − C ∫J
    P = −W − ∫ F(s)³ H(2−s) ds / 192.

For φ(s)=16s²(1−s)² take f=g=(1−2s)φ(s). Then A=M=C=0, ∫F=4/105 and B=512/328185. The cross term in W survives. Exact rational integration gives

    W = −64/34459425,       P = 512/280598175.

For 0<ε≤1/2048 the first reading is strictly negative and the second strictly positive. More generally, the signs and magnitudes depend on which input carries the lobes. In particular reversing both lobes leaves these cubic contributions unchanged.

## Derivation

The wave operator is 4∂s∂y. Detector and correction fields vanish on the incoming edges of the rectangle. Write w=εw₁+ε³w₃+…, v=g+ε²v₂+…, q=f+ε²q₂+…. Applying the wave equation and integrating from those two edges gives

    w₁ = FG/4,       v₂ = F² H/32,
    q₂ = −fG²/32 − FGg/8 − J(Gg)′/16.

For the last identity, the source displacement correction is (FG²/2−JGg)/16. Differentiate with ∂y−∂s and subtract w₁g. At the next order 4∂s∂y w₃=fv₂+gq₂. Integrate over the unit square. The terms use ∫fF²=A³/3, ∫gG²=M³/3 and ∫g(Gg)′=C/2. This gives W. On the final diagonal y=2−s, p equals the spatial derivative of w minus twice its y derivative. Only fv₂ contributes to the latter derivative at cubic order, giving ∂y w₃=F³ H/384 there. This proves the second formula.

## Why the sign cannot be a truncation artifact

Bound each power series by the sum of the supremum norms of its coefficients weighted by r to their degree, through any finite degree, for times through 1. For these balanced pulses |f|, |g|≤0.3 and |g′|≤2 by differentiating z(1−z²)² with z=1−2s. Use r=1/2. Suppose the previous degrees of q,v,vₜ have sums bounded by 0.4, 0.4, 2.5. The wave source εvq gives w,wₜ sums at most 0.04 and 0.08 by integration over the past cone and its sides. The strain characteristics have source −ε(wv)ₜ split between the two directions. Thus the new q sum is at most

    0.3 + r(0.08 × 0.4 + 0.04 × 2.5) < 0.4.

The source εwq gives v and vₜ sums at most 0.3+r×0.04×0.4/2 and 2+r×0.04×0.4. These close the induction starting from the free waves. Every source has a factor ε. Absolute convergence permits substitution in the characteristic integral equations, whose bounded solutions are unique by the integral difference estimate. Changing ε to its negative reverses only w among these fields. The remainders therefore start at degree five, bounded by 0.04(2ε)⁵ for displacement and 0.08(2ε)⁵ for integrated negative velocity. At 1/2048 the bounds are below 17% and 34% of the respective cubic terms, decreasing in relative size as ε decreases.

## A different numerical test

The grid program evolves displacements after removing the known free solutions. It estimates the cubic coefficient by comparing each measurement divided by ε at 1/8 and 1/16. This larger-coupling test has both higher-order and finite-grid errors. At 256 cells per unit both coefficients agree with the formulas to within 0.12% for the four choices of φ or the balanced pulse on each side. One comparison got slightly worse when refining the grid. No numerical convergence guarantee is inferred. The small-coupling sign proof above uses no mesh.
