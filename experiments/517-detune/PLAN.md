# 517 · Does a slightly earlier marker raise the noise limit?

Keep [514's camera](../514-tolerance/),
two peak heights and continuous brightness
errors ≤e/n². Keep its radius R=5/2, k=n/R,
C=3π/80 and quarter time T₀=πR/2. Change
only the known marker. For an integer M put

    ε=π/M,    β=π/2−ε,    T=Rβ,    F=exp(−T/2).

Predict **M=8192** improves the limiting
error coefficient. Seek the exact new limit
F R² C. Also try M=4096,2048,1024,512 with
the sharper bounds from [512](../512-window/).
Test M=4 as a negative control. Predict that
this earlier marker can fail even at e=.1.

## Two directions for the recovery proof

For the near-quarter choices predict recovery
through e=F R²(C−7700/k) for k≥4×10⁶.
Use 514's peak and phase bounds with the
nearest integer to kT/π in [512's selection
proof](../512-window/PLAN.md). Keep only
candidates N above the given count floor
with |d|<.4, where d=r−N/R. Reduce
p=πf−Nβ into [−π/2,π/2) and require |p|<.983.

Use both t=T and t=S−T with S=πR. In
the first case put a=p and use the even
ripple slope q of 510 unchanged. In the
second put a=−p and use q(S−s) in place of
q(s). In either case require

    |a+λd|<.2(t+λ).

Adjacent counts differ by exactly twice this
radius on one branch. At the true count
a estimates A=∫₀ᵗ q within .000002 and d
estimates D=q(t) within .15. Hence seek

    |A+λD| ≤ B(t) < .2t+.05λ−.000002.

Try both bounds. First use 514's short proof
on y(s)=.25±q(t+s), giving

    λ=1.18,
    B(t)=(S−t−λ)/4+.5488/4+.29·.069.

Then use the proposed certificate from 512
if independently verified there,

    λ=1.2772585,
    B(t)=(S−t−2.68+1.5394029+.1366614)/4+.110005.

Verify the applicable range and both directions.
Retain the short proof separately. If the
second bound changes, report the revision.

## Match the limit from above

Compare n and n+2 with n+1 divisible by M.
Seek ripple shifts −ε,+ε at T with slopes
+.25,−.25 there. Then (n+1)β is an integer
multiple of π. Subtracting π/2 or adding
π/2 gives the two phases exactly. This
restores both X=π/2,−π/2 and the same .3
net frequency difference as in 514.

In angular distance θ let x=cos θ, u=cos β.
Try the physical slope

    q(θR)=.25−(x−u)²(a+bx+cx²),    c=−10ε.

Take ψ(θ)=R ∫₀^θ q(Rv) dv and impose

    ∫₀^π q(Rv) dv=0,    ∫₀^β q(Rv) dv=−ε/R.

These are linear equations in a,b. Use
the opposite ripple at n+2. Check all four
derivative limits on exp(iψ) in physical
distance with rational enclosures, including
the exact maximum .25 at the marker. If
necessary vary c or add terms to the polynomial.
Verify exact mean and phase by construction.

If successful, apply 514's common report
construction at e=F R²(C+7700/k), including
the count-dependent normalization of errors.
Give explicit examples of improving the
quarter-lap guarantee at n≥10⁷ and of
eventual improvement over its limiting
coefficient. Check separately whether this
latter improvement already follows at 10⁷.
Make no prediction about exact equality or
other markers being optimal.

For M=4 try [513's sine](../513-mimic/PLAN.md)
and the adjacent-count construction at β=π/4.
Verify all derivatives and its sufficient
coefficient against .1.

## Checks before calculation

Use two independent rational or integer
enclosures in standard Python. Check all
the constants, the interval bounds and both
tables on replay, with extra output under
`--details`. Keep any misses and unresolved
cases. Use the five near-quarter M values
in descending order in both tables.

In tests.csv use fields

    M,short,long,floor7,floor9,limit_lo,limit_hi

Give the minimum signed margin over the two
directions for each of the two proposed
certificates. Give the recovery coefficients
at n=10⁷ and n=10⁹ and the limiting coefficient
rounded down and up. All units after M are
10⁻¹², rounded down except limit_hi.
Interpret levels as guarantees only if the
required checks pass.

In controls.csv use fields

    M,n,a,b,c,h,l,cost

Use the first n≥10⁷ with n+1 divisible by M,
a,b,c rounded down in units of 10⁻¹² and
the two common reports rounded down in
units of 10⁻³⁵. Give the upper cost bound
F R²(C+7700/k) rounded up in units of 10⁻¹².
Decide with unrounded reports. Check M=4
separately in the programs and guide.
