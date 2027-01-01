# Even a small unknown speed change defeats every single direct reading

Experimental · [Three-position stock](ONE_STOCK.md) · [Tail calculation](speed_limit.py) · [Shift check](speed_shifts.py) · [A stable alternative](SPEED_READER.md)

**When the first motion can vary slightly with height, there is no continuous function F whose one fixed mean always returns the second input.** This holds even without the growth restriction in the [Fourier criterion](SHEAR_READERS.md). The tail proof below uses arbitrarily large translations. A [finite obstruction](FINITE_SPEED_TEST.md) also works and drops continuity. There is a way around the obstruction using the other readings.

## The same arithmetic in every test

Use X at 1, −1/2 and 0 with probabilities 1/4, 1/2 and 1/4. Independently take Y equally likely to be +1 or −1. Let

    u = X+a(1+δY),      v = Y+bu.

For every real a,b and every fixed δ the means are a and ab. Ask a single F, with no access to a, b or δ, to satisfy mean F(u,v)=b for all a, every b on an open interval, and every |δ|<ε for any fixed ε>0. Only the average is observed. The full distribution and additional means are outside this restriction.

## Separate the two heights

For fixed b define H₊(s) to be the mean over X of F(s+X,1+b(s+X)). Define H₋ similarly using −1. The identity requires

    H₊(a(1+δ))+H₋(a(1−δ))=2b.

For every a≠0 the two arguments can vary independently in a neighborhood of (a,a), since a is half their sum and δ their difference divided by their sum. Each function is locally constant away from zero. Continuity joins the halves. Call their values C₊(b) and C₋(b). They add to 2b.

## A recurrence forces both constants to stop varying

For either sign σ put gₙ(b)=F(n/2,σ+bn/2). Evaluating H at s=(n+1)/2 gives

    gₙ₊₃ + gₙ₊₁ + 2gₙ = 4 Cσ(b).

Subtract Cσ. The remaining recurrence has characteristic polynomial (z+1)(z²−z+2). The two nonreal roots have modulus √2. Thus as n tends to **negative** infinity along either parity, gₙ approaches a function Lσ of b with error at most M 2^(n/2) on every compact subinterval. The two parity limits are Cσ plus and minus the coefficient of (−1)ⁿ. The coefficients depend continuously on the three initial values and Cσ, so a uniform finite M exists without any bound at spatial infinity.

For n≠0 exactly the same point is measured in the two layers,

    gₙ⁺(b) = gₙ⁻(b+4/n).

Taking the negative tail for each parity identifies L₊ and L₋. Call their common limit on that parity L. The same equation now bounds |L(b)−L(b+4/n)| by 2M 2^(n/2). Between any two interior points we can take O(|n|) such steps, leaving a final gap smaller than 4/|n|. The total error tends to zero and continuity closes the gap. Therefore each parity limit is constant in b. Their average is Cσ. The two Cσ cannot then add to 2b on an interval.

The checks exercise the recurrence and the common-point equation. The proof is the limit argument. It rules out a fixed continuous direct mean even for an arbitrarily narrow open range of speed uncertainty. A known single speed, a bounded range of positions, extra marks or a nonlinear combination of several means ask different questions.
