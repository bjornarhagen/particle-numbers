# A fresh test for a frozen observer

Experimental · [Identical records](FINDING_WEIGHTS.md) · [Fit using squares](SQUARE_TEST.md) · [Random packets](fresh_test.py) · [Exhaustive controls](mask_controls.py)

**Seventeen fresh pairs of binary packets expose a fixed, sufficiently large multiplication error with probability above 99%.** The guarantee is for a single observer fixed before testing. It assumes a bound on measurement error and the ability to mix species independently. Passing is never an exact proof.

Let Dᵢⱼ=w(ij)−w(i)w(j) for a proposed additive reading, and suppose some entry has absolute value at least Δ>0. Choose each count of x,y independently and uniformly from 0 through K−1, K≥2. One test measures w(xy)−w(x)w(y). By bilinearity this is xᵀDy.

Fix a bad entry i,j. Conditional on all other y counts, changing yⱼ by one changes (Dy)ᵢ by at least Δ in magnitude. At most one choice puts this inside the open interval (−Δ/2,Δ/2). Conditional on success, repeat the argument with xᵢ and threshold Δ/4. Thus

    Pr(|xᵀDy| ≥ Δ/4) ≥ (1−1/K)².

If absolute error on the **whole residual** is strictly below Δ/8, reject at measured magnitude at least Δ/8. Exact readers always pass within that noise contract. For binary packets the false acceptance bound is (3/4)ˢ for s independent trials. This first drops below 0.01 at seventeen.

The bound is sharp per trial. Read the second of the [two indistinguishable tables](FINDING_WEIGHTS.md) with the first table's weights. Its residual on A,B is (√2−1) times the two-by-two matrix with diagonal 1 and off-diagonal −1. The test becomes a constant times (x[A]−x[B])(y[A]−y[B]). It detects exactly when both differences are nonzero. The independent program also exhausts 624 nonzero two-by-two integer matrices at two alphabet sizes.

This saves distinct test settings. With m nonunit species a binary test still uses m²/4 expected cross-pair contacts before readout. A change to one ordered pair can affect the test only when that pair is touched. An apparatus that changes the law after seeing the packets, a reader chosen after inspecting failures, or repeated use of one mask falls outside the calculation.
