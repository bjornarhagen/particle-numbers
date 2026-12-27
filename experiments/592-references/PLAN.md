# 592 · How much does a quantum reference help?

Alongside [588](../588-identity/)
ask a related question in conventional
quantum mechanics. Use independent
preparations of the qubit

    q(θ) = (|0⟩ + exp(iθ)|1⟩)/√2.

Prepare m references q(α) and n
signals q(α+θ). One label θ=0 or
δ applies to all signals, with equal
priors. Use δ=π/2 or π, N=m+n.
No external phase reference. Use
effects commuting with total excitation
number, equivalently average the
common α uniformly. Allow arbitrary
joint processing within each sector.
Every trial counts.

## Predictions

* Independent unknown phase offsets
  for the two groups erase the label.
  So does dropping either entire group.
  A shared offset allows success above
  chance whenever both groups are
  present, but finite N never gives
  certainty.
* Sector k has weight pₖ=binom(N,k)/2ᴺ.
  Seek the optimum error e from

      zₖ = [xᵏ](1+x)ᵐ(1+exp(iδ)x)ⁿ / binom(N,k),
      e = Σ pₖ(1−√(1−|zₖ|²))/2.

  Write A=Σ pₖ|zₖ|² and B=Σ pₖ|zₖ|⁴.
  Predict A/4≤e≤(A+B)/4 and

      A = Σⱼ binom(m,j)binom(n,j)cos(δ/2)^(2j)
          / binom(N,m).

  Compare keeping one group fixed
  with growing both groups.
* Predict that the most even split
  minimizes e at fixed N for both
  offsets. Try to prove this at π
  using explicit balanced coefficients.
  For π/2 compare all splits N≤64,
  test whether A at the next split
  exceeds A+B at balance for each
  N=65,…,255, and seek an analytic
  bound beyond this range. Report
  failures and any unresolved range.
* A coherent unitary measurement can
  be reversed. Dephasing its pointer
  before reversal should disturb some
  states, though equal and orthogonal
  sectors can survive. Compare losing
  a qubit before the interaction and
  compare with the classical symmetry.

## Tables and verification

Use integer bounds for square roots.
In tests.csv save 648 rows in order
of N=1 through 16 then 24,32,48,64,
then m=0 through N, then j=1,2 for
δ=jπ/2. Store

    N,m,j,num,den,lower,upper

with reduced A=num/den and bounds
on e in units of 10^−36, width at
most two units. Check all splits up
to N=64 including unsaved N. Check
the tail comparison separately with
exact arithmetic. Use two independent
coefficient calculations.

For N=1 through 6 then m and j as
above, simulate computational basis
states with NumPy. Couple a neutral
pointer to the positive projector
of the sector density difference
ρδ−ρ₀. Guess zero on ties. Dephase
the pointer and undo the interaction.
Test return to the original pure
state **within each sector**, averaged
with pₖ and over labels. Also test
coherent reversal, number conservation
and repeated pointer statistics.

Save 54 rows of controls.csv with

    N,m,j,error,separate,coherent,dephased,dropRef,dropSignal

Use nearest units of 10^−12 with
an agreement tolerance of two units.
Separate is error with independent
offsets. Coherent and dephased are
return probabilities. The last two
are optimal errors after tracing
out one specified qubit before the
experiment, or −1 if absent. Verify
via check.py and check.py --details.
