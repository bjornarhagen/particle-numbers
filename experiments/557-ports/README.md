# 557 · Four output powers can give a score above two

**The classical wave reached 2.376 at
the chosen time. That score uses a joint
measurement of one field.** The same
signals gave 1.994 with two separate
binary readers using a shared random
threshold. No information passed between
those readers, and no trials were lost.

[553](../553-coherent/) gave two
complementary spatial fringes within a
single launch. We now take the evolved
fields at each time and resolve both the
arm and spatial coordinates. Our test was
motivated by the distinction between
[measurements on different coordinates
of one classical field](https://www.nature.com/articles/s41377-021-00521-w)
and measurements of separate systems.
[Optical vortex beams](https://doi.org/10.1088/1367-2630/17/11/113046)
give an experimental precedent for a
Bell-like score in the former setting.

## What changes when we hide the joint data?

We froze both filters and used the
time 122/16=7.625 already identified in
553. No filter was fitted to a mode shape.
Every number in this table uses the same
one-filter power fractions within its
column.

| Readout | Radius 12 | Radius 24 |
| --- | ---: | ---: |
| Coherent joint filter | **2.3511571** | **2.3756595** |
| Rotate both fields by half a ring | .4772701 | .4527676 |
| Add even and odd powers after filtering each separately | 1.4142136 | 1.4142136 |
| Separate signs with independent thresholds | .0000215 | .0001507 |
| Separate signs with a shared threshold | 1.9977150 | 1.9939540 |

At radius 24 the arm filter signed means
are .0103211 and 0. The two spatial
settings each give .0072981. These four
means are identical across the five rows.
They cannot determine the joint score.
In particular the half-turn leaves them
all fixed while changing the score by
about 1.923.

## What the joint filter reads

Each run yields **four simultaneous
powers**. One pair of output labels
records an arm combination at phase 0
or 3π/2. The other labels a spatial
combination of opposite points. The
[fixed settings](PLAN.md#two-filters)
mix the sites through angles π/8 or 3π/8.
They act on the signal itself after the
two-field evolution. The v field is
absent from this readout.

Let S shift half a ring and J give opposite
signs to the two halves. Write X and Y
for the two arm settings as in [547](../547-settings/).
We use B₀=(S+J)/√2 and B₁=(S−J)/√2 on the
spatial coordinate. They have eigenvalues
±1 because SJ=−JS. The fixed rotations
resolve their two output channels.

With labels a,b=±1 and output powers P_ab,
define E as the sum of ab P_ab divided by
the total power T. For each setting pair
this is the signed power contrast between
equal and opposite labels. The combination
of the four settings has the [CHSH](https://doi.org/10.1103/PhysRevLett.23.880)
form

    E₀₀+E₀₁+E₁₀−E₁₁ = √2 (⟨X S⟩ + ⟨Y J⟩).

Here brackets denote a normalized classical
quadratic form on (u_A,u_B). The fields
satisfy u_B=S u_A. Thus exchanging both
arm and position reproduces the signal,
so ⟨X S⟩=1. Direct expansion gives

    H = ⟨Y J⟩ = 2 Im Σ conj(u_A) J u_B / T.

Both ⟨X J⟩ and ⟨Y S⟩ vanish. The first
uses cancellation between opposite sites.
The second uses the real autocorrelation
of a half-turn. The resulting score
√2(1+H) exceeds two for H>√2−1. The
boundary pairs use both assignments of
J with equal power.

Shifting both arms by S reverses H because
SJS=−J. The even and odd parts pick up
opposite relative signs. Adding their
powers separately removes the cross term,
equivalent to averaging the original and
shifted powers. This accounts for the
first three rows.

## Why this is not a Bell violation

The two settings are independent. Reversing
the filter order does not change the output.
Each single-filter distribution is insensitive
to the remote choice. All these conditions
held in the calculation.

But the joint instrument produces powers
in **four channels of one coherent input**.
It mixes both arms and opposite sites.
Its score is a signed sum of those powers.
We did not measure a pair of local binary
answers and average their products. Drawing
one random output from the joint powers
would require access to that joint
instrument too.

To restrict the information, give each
reader just its own + fraction at the
selected setting. Report +1 if a uniform
number is below the fraction. Independent
numbers give a product of the two means.
For a shared number and fractions p,q the
signs disagree with probability |p−q|.
Writing C for 553's signed visibility,
the respective scores are

    √2 C²,    2−2|C|(1−1/√2).

The first is at most √2, the second at
most 2. Even allowing more sophisticated
local binary readers cannot recover a
score above two for independent settings,
no communication and complete sampling.
The [local bound](../547-settings/README.md#the-classical-signals)
holds for any shared initial data,
including the whole wave history.

### Can separate readers reach exactly two?

Yes, even with the same four means.
This is a construction after the test.
Calibrate C in advance, set D=C/√2 and
use shared random numbers independent
of both setting choices. Fix four answers
for each trial before seeing either
choice. Each reader outputs only the
answer for its setting.

* With probability |D| set both spatial
  answers and the first arm answer to
  the sign of D. Make the second arm
  answer a fair sign. Skip this case
  when D=0.
* Otherwise choose a fair sign for the
  first spatial answer and its opposite
  for the second. Give the second arm
  answer the first spatial sign. Give
  the first arm answer mean
  (C−D)/(1−|D|), feasible since |C|≤1.

The respective arm means are C,0 and the
spatial means are D,D. In the first case
the spatial sum contributes two to the
score and the difference contributes zero.
In the second case it is the difference
that contributes two. The local limit
is therefore sharp for these means.

## Verification

At radii 12 and 24 respectively the
[joint scores](tests.csv) exceeded two
at 131 and 133 of the 225 sampled times.
The largest were 2.522209 at 6.375 and
2.543617 at 6.5. These peaks were found
after the runs. The closest approach to
two was still over .003 away and no
threshold decisions changed on refinement.
The [controls](controls.csv) give the means
and signed contrasts at all times. These
determine all four relative output powers.

The [driver](ports.py) propagates both
rings with 553's Fourier method and applies
the rotations in both orders. The
[checker](check.py) uses 553's independent
finite differences and computes C and H
directly. It reconstructs the powers from
the marginals and signed contrasts. Both
methods retain the complete power for
each of the four equiprobable setting
pairs. The largest refinement change was
below 7.46·10⁻⁶ and the largest discrepancy
against the stored table below 1.52·10⁻⁶.
Both solvers reproduced the earlier 553
total brightness and contrast.

    python run.py 557
    python -B experiments/557-ports/check.py --details
