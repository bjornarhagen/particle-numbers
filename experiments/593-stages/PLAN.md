# 593 · Does the last receiver reverse the signal or just arrive late?

In [587](../587-cascade/) matching
signs gave higher activity in C and D,
lower in E. Compare longer observation,
extra reciprocal links and a weak-field
limit. Ask how far a single local
measurement can still read the sign.

## Dynamics

Keep 587 up to E at k=.75. Add fresh
F,G at 1 and at rest. Continue the
same chain with masks of strength .75
and radius 6 centered at −66 and −80.
Keep all fields active on [−160,160)
through 136. Use both signs in these
five cases. Use n,a,signal,reference
as in 587 and b=1/n.

| Case | Settings | Extra links |
| ---: | --- | --- |
| 0 | 20,0,66,71 | Off |
| 1 | 20,0,66,71 | On |
| 2 | 28,0,66,71 | On |
| 3 | 20,3,71,66 | On |
| 4 | b→0,0,66,71 | On |

Case 0 must reproduce the 587
calibration activities and contrasts
at t=76. In case 4 take W=v/b and
Z_j=(j−1)/b² for j=C,…,G. The
limiting equations for these labels
have the Laplacian plus forces

    u        U_u u
    W        (g U_u−1) W
    Z_j      −2 Z_j + 2 Σ k_ij Z_i − δ_jC h |W|².

Here k_ij denotes the full static
mask on a receiver pair. Initial W
has unit amplitude. The Z fields
start at zero. This is the leading
response, without receiver feedback
to W. The nonlinear cases retain
all backreaction.

## Paired profiles

Keep 587's normalized I_j=U_j/b²,
or −2Z_j in the limit, its sampling
mesh 1/8 and Simpson integration.
At T=36,48,60,76,96,116,136 report
cumulative activity A_j and contrast
J_j, and the same quantities over
the last 12 units. Report the free
receiver energy divided by b⁴, using
the quadratic limit in case 4.

Split sampled activity on [0,T) into
temporal bands by the real Fourier
transform per spatial site. Use
rectangular weights 1/8 in space and
time. Put angular frequencies through
√2 in the low band and larger frequencies
in the high band. The free linear
receiver has ω²=2+k². Below √2 there
is no real traveling wavenumber in
a free gap. Check Parseval sums.
Finite windows permit spectral leakage.
Band activity is a different quantity
from mechanical energy.

Predict that adding F,G changes E
activity less than 5% by 76 and
that the E ordering at 76 survives
in case 4. Seek its reversal back
to higher matching activity by 136.
Compare the signs and sizes of both
band contributions across cases.
Expect J_G above 10⁻⁴ by 136 in
cases 1–4. Seek any gain between
adjacent stages.

## A local reading

For each receiver use case 1 to
choose one observation at its mask
center. Maximize |I⁺−I⁻| on the
1/8 mesh strictly between 0 and 136,
earliest maximizer. Choose the nearer
of those two calibration values with
ties to matching. Freeze the time
and threshold for all other cases.
Compare unperturbed answers with
the worst signed normalized margin
under shifts of −1/8,0,+1/8 and
multiplicative gains .98,1.02 on
the deficit. Include each stage
even in case 0 with its blank F,G.

An absolute error ε on raw intensity
is tolerable if this margin times
b² exceeds ε. Also assess a reader
that could calibrate separately at
every time with known case. Record
first and last ticks and count of
samples with b²|I⁺−I⁻|>2·10⁻⁶.
Test absolute errors 10⁻⁶ and 10⁻⁵
as hypothetical sensor specifications.
No claim about real devices. For
case 4 only compare normalized scores,
with no physical signal budget.
Predict at least one failure when
timing, gain and input are challenged
and anticipate loss of robustness
at the later stages.

## Tables

Use stages j=0,…,4 for C,…,G.
Rows in tests.csv ordered by

    case rho j T

append the following in 350 rows

    A J recent contrast low high energy

where recent and contrast use the
12-unit window. Rows in controls.csv
ordered by case,j append in 25 rows

    t8 plus minus ansPlus ansMinus
    marginPlus marginMinus first last count count10

Use integer ticks in eighths. Give
the two local readings at the fixed
tick, nominal answers as ±1 and
minimum margins over timing and gain.
Use first=last=−1 for no 10⁻⁶
opportunity. count10 uses 10⁻⁵.
Use zero counts in the limit.
Round real values to nearest 10⁻¹⁰.
Classify at full precision.

Use the two 587 solver families at
two resolutions. Compare differences
below 10⁻⁵ times max(1,absolute value)
and verify decisions and ticks. Check
relative energy drift below 10⁻⁵,
edge deviations at |x|≥155 below
10⁻⁷ and Parseval to 10⁻⁸ relative
to max(1,absolute value). Retain
misses, including threshold sensitivity.
