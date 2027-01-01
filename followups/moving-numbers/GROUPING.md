# Which reading survives a change of grouping?

Experimental mathematical result · [Passing waves](OVERLAP.md) · [Exact box tests](grouping.py) · [Separate checks](grouping_check.py) · [Detector blur](BLUR.md) · [Finite tests](RANGE.md)

**In this model the total is forced by an ordinary rule of arithmetic.** Require that combining three inputs gives the same reading whichever pair meets first. If we keep physical coordinates and allow all integrable profiles, every continuous reading satisfying that requirement depends only on the total. If we also ask for ordinary addition and multiplication, the only nonzero real-valued reading is the total itself.

The reading need not be a weighted sum, a point measurement or even a number in the first claim. The law for combining profiles is an assumption. The proof does not show that the world uses this law. It also does not assume a machine that can relaunch a recorded wave.

A separate [two-input test](SWAP.md) uses exchange symmetry when the waves have unequal weights.

## A concrete experiment

Use rightward and leftward waves with equal speeds. The record places contributions at the midpoint of the original positions. Take three uniform intervals of width 3/4, centered at 0, 2 and 4, with respective areas 2, 3 and 1.

| Order | Center of final pattern | Total area | Area to the left of 2 |
|---|---:|---:|---:|
| First A with B | 5/2 | 6 | 0 |
| First B with C | 3/2 | 6 | 6 |

The two records have disjoint support. The total cannot tell which calculation ran. A local measurement can. This uses a mathematical operation on profiles, with each stage integrating the entire encounter. The launch coordinates are the profile labels at a common time origin. Repeating the physical experiment would require preparing the resulting profile in the specified coordinates.

## Precise statement

Work in L¹ of the real line with real signed profiles. Distance is the integral of the absolute difference. Let Dₛf(x)=f(x/s)/s for s>0, so the integral stays fixed. Write * for ordinary convolution. Fix a,b>0 and define

    C(f,g) = Dₐf * Dᵦg.

For [waves with speeds v and w](OVERLAP.md), a=w/(v+w), b=v/(v+w). Multiplying every output coordinate by r while preserving area replaces these by a=rw/(v+w), b=rv/(v+w).

Suppose P is continuous from L¹ to a metric space and satisfies for all f,g,h

    P(C(C(f,g),h)) = P(C(f,C(g,h))).

**If (a,b) differs from (1,1), this is equivalent to P(f)=p(∫f) for some continuous p.** When a=b=1, C is ordinary convolution and the two actual profiles agree, so this grouping requirement places no restriction on P.

## Proof

A change of variables gives Dₛ(f*g)=Dₛf * Dₛg. The two inputs to P are therefore

    D_(a²) f * D_(ab) g * D_b h
    D_a f    * D_(ab) g * D_(b²) h.

Suppose a differs from 1. Take h to be a unit-area box shrinking to the origin. Convolution with either scaled box tends to the identity in L¹. Since D_a and D_(ab) are onto, continuity gives for arbitrary F,G

    P(D_a F * G) = P(F * G).

If a>1, substitute D_(1/a)F for F. Either way we can contract the first factor by a fixed ratio smaller than one as often as we want. For s tending to zero,

    Dₛ F * G → (∫F) G   in L¹.

Indeed the norm of the error is at most ∫ |F(y)| ‖G(·−sy)−G‖₁ dy. Translations are continuous in L¹, seen first on finite step functions and then by approximation. The integrand is bounded by 2|F(y)| ‖G‖₁. Dominated convergence proves the limit, including the box case above. See also [Real Analysis notes, §2.6](https://fenix.tecnico.ulisboa.pt/downloadFile/2815368242416196/Notas_AR_2425_Ineq_convol_fenix.pdf#page=5) on convolution and translations.

Thus P(F*G)=P((∫F)G). Exchange F and G in this last relation, using commutativity of ordinary convolution. For any fixed unit-area G,

    P(F) = P(F*G) = P((∫F)G).

This defines p(t)=P(tG). If only b differs from 1, shrink f instead and use the same argument with the last factor. The converse follows because either grouping has total (∫f)(∫g)(∫h).

For a continuous real reading preserving addition, p(t)=ct by additivity on the rationals and continuity. Ordinary multiplication requires c²=c. The nonzero case gives c=1. This last step uses signed profiles. The grouping proof alone also works for nonnegative integrable profiles.

## Why the scale matters

With equal speeds, doubling the spatial coordinate after **every** encounter gives a=b=1. Now every fixed Fourier reading ∫exp(−iξx)f(x) dx preserves addition and multiplication, by separating the exponential of a sum. These readings can be complex. For unequal speeds no single common positive rescaling can give a=b=1. The test program finds interval witnesses on all 63 nonexceptional settings of an eight-by-eight grid. The argument covers the whole positive range.

There is no dispute between the two conclusions. The rule used to prepare an output as the next input has changed. Merely relabeling the horizontal axis on a final picture cannot change an earlier interaction.

## Boundaries

The proof uses independent choices of all three profiles, arbitrarily fine pulses, dilation and continuity. A fixed energy budget or a finite aperture can exclude the tests used in the proof. A map reading the time history or a label attached to the calculation need not be a function of the final profile. And the conclusion permits extra readings when grouping is allowed to matter. This is a conditional selection of the ordinary reading within one model. No claim of priority is intended.
