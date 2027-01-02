# One vessel and only ordinary weight

Experimental model · [Consuming contacts](CONTACT_REDUCTION.md) · [Ordinary weight](ONE_VIEW.md) · [Verifier](unforced_weight.py) · [Control](equal_rate_lumping.py)

**All sixteen ordered cells can remain active. The timing of the first visible change in a single ordinary quantity distinguishes the unordered heavy counts when matching and mixed pairs have different rates.** Equal rates give a direct negative control.

Start repeated trials from a fixed X=(i,a,b,c) and observe only W(t). No reference, gates, spatial bins or counter are used during the trial. Put

    L=i+a,   H=b+c,   W=L+2H,   h=b−c,   z=h².

Each available unordered pair has its own exponential clock. A pair with at least one light member has rate one. Two heavy particles have rate λ if alike, μ if unlike, both positive and known. Once a pair meets, choose either order with equal probability and use the table, spending the participants. Restart clocks after each contact. These are supplied kinetics. Ordinary multiplication does not imply them. Units of time and repeated identical preparation matter.

## What is visible?

A meeting involving a light particle loses one weight unit and one light particle. A heavy pair leaves weight unchanged, creates two light particles and removes one heavy. Let d be the initial rate of visible events and R the hidden rate.

    d = L(L−1)/2 + LH = L(W−1)/2
    R = λ H(H−1)/2 − (λ−μ)bc.

Write S(t) for the probability of no weight drop through t. Its right derivatives at zero are

    S′(0)=−d,      S″(0)=d²−(W−1)R.

Indeed after any hidden event d increases by W−1. Conditioning on the first infinitesimal interval gives the derivative of the surviving mass, then the derivative of its loss rate. Equivalently the generator on states with no visible loss sends f to Σ(hidden rates × change in f) − d f. Apply it twice to the constant one. All calculations are finite since i+a+3H decreases by one at every contact.

For W>1 the measured W and slope give L, hence H. Curvature gives R. If λ≠μ this gives bc and z=H²−4bc, so the unordered heavy counts follow. For example at λ=2, μ=1 the three inputs BB, BC, CC understood as **pairs of particles before any contact** all have W=4 and zero slope. Their curvatures are −6, −3 and −6 respectively.

## A control on the full trajectory

At λ=μ the two transition rates on (L,H) depend only on (L,H). Every next visible event goes to (L−1,H), and every hidden one to (L+2,H−1). Thus even the entire weight trajectory has the same law for all packets sharing those two counts. No timing precision can restore the split. For any rates the first-drop law alone is insensitive to the I/A split because the only earlier contacts are heavy.

The verifier uses the literal table for 1,866 recoveries across three rate choices. The independent control groups 2,401 microscopic states into 169 coarse states and checks their transitions at equal rates. Exact derivatives describe an ideal distribution. They are not measurements from a single trial.
