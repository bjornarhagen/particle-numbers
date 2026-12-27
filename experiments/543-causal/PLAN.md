# 543 · Choose a start before either distant reading arrives

Keep [539's launch, unknown start, continuous
sensor error and local counter](../539-adjacent/PLAN.md).
In particular n≥10⁷, R=5/2, k=n/R, T=πR/2,
F=exp(−T/2) and xᵢ=−2 log(bᵢ/F). The
available starting peaks have offsets 0,1
from an unknown peak H with measured x₀ in
[−.12,.019998] before the first larger x.
The reader still gets only an unchanged
pair bᵢ,bₘ₊ᵢ.

## Prediction

A camera can commit to i **before seeing
either endpoint**, discarding the unused
start at that moment. It can guarantee n,
the saved index H+i and wait m for every
allowed wave and sensor error. Keep the
wait list, change its switching points and
adjust one angular cut. This predicts a
causal construction in the same model. It
does not predict that every successful
choice of 539 itself is foreseeable.

### Wait and reader

Use

    mⱼ=663300·3ʲ,   u₀=2000,   uⱼ=4110·3^(j−1)−10 for j≥1.

Choose the largest j≥0 with uⱼ≤√[π/(x₁−x₀)],
or zero if none. Set m=mⱼ. The reader uses
[539's rule](../539-adjacent/PLAN.md#read-one-pair)
with these u and m. Change the angular cap B
for h≥1 from .92 to .925, leaving all other
cuts and the even-index tie rule unchanged.

### One pilot and a commitment

At L=99m/100 measure b_L. Form

    q=πL/(x_L−x₀).

Decide irrevocably as follows.

* If j≥1 and q−.04<3(uⱼ+2)², apply the
  reader's count and phase cuts at label
  j with x₀ and frequency q. Predict one
  candidate with index H. Choose i=H mod 2
  so the selected index is even. Call this
  branch 1.
* Otherwise use s=3q. Look for integers
  N≥10⁷ and even I satisfying both

      |s−N/R|<.361,
      |s x₀+Nπ/2−Iπ| + 1.2772585 |s−N/R| < .996.

  Choose i=1 if any such candidate exists,
  i=0 otherwise. Call this branch 2.

Register the choice, discard the other
start and pilot, then save only peak m+i.
The reader has no access to the branch,
pilot, i, j, local count or H.

### Proof targets and failure criteria

Seek 161√k<m<486√k and completion by
time 4.5 using [534's peak bound](../534-timing/).
Predict that for rᵢ=πm/(xₘ₊ᵢ−xᵢ),

    |q−r₀|<.0167,     |q−r₁|<.0334.

The first comparison should benefit from
the common start. Use the different bounds
to assess the risk of a wrong larger label
at i=0 and exclude it at i=1 whenever
the wider test passes. Seek a proof that
even opposite choices of endpoint noise
cannot invalidate the committed start.
One admissible failure of recovery refutes
the claim. A failed margin or unresolved
comparison must be reported separately.

## Cases

Take n=10⁷,10⁷+1,Ru₁²,Ru₂²,102334155.
For each use [539's cases and H](../539-adjacent/PLAN.md#test-reports)
in the same order. Use its height formula
with signs σ,−σ,ρ at offsets 0,1,L. For
each σ=−1,1 and then ρ=−1,1 choose i.
Only then generate the selected endpoint
with sign δ=−1,1 in two separate futures.
Predict both futures work from the same
choice. At n=Ru₁²,Ru₂² predict reversing
σ changes the wait for every profile
and offset. Record 800 rows of tests.csv
with fields

    n,case,a,sign,pilot,end,H,j,m,L,branch,i,b,far,labels,decoded,count,index

Here sign,pilot,end are σ,ρ,δ respectively.
Give b,far as the actual sent heights and
labels as the number of passing hypotheses
in the reader. The last three columns give
the reader's label, count and index.

Repeat [539's 20 ambiguous controls](../539-adjacent/PLAN.md#ambiguous-controls)
with the exact center damping also at L.
Predict the two counts still give identical
reports if forced to take i=0, even with
the new wait rule. Predict i=1−a on the
lower and i=a on the higher count. Record
20 rows of controls.csv with fields

    g,a,n,H,j,m,L,branch,i,b,far,labels,decoded,count,index

### Independent checks

Use 539's decimal and binary arithmetic
separately. All decisions use unrounded
readings. Display b,far rounded down in
units of 10⁻³⁰. Independently verify every
row, peak feasibility, analytic margins,
control identities and selection decisions.
The checker may examine both possible
endpoints after reconstructing the choice.
Replay all rows by default and provide
extra output on --details.
