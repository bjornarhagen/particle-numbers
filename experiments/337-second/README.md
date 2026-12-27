# 337 · Where should the camera look a second time?

**Seeing the first angle before choosing the second setting
strictly improves the leading accuracy.** This holds for
every fixed noise width between zero and one turn. Even the
distance to the center of the noise arc can matter.

Keep the guessing game of [334](../334-rate/). Toss a fair
coin, then draw n uniformly from one of two lists in [N,2N).
One list has the primes. The other has the composites left
after crossing off multiples of all primes through
z=⌊√(10 log₂ N)⌋. Each reading adds an independent uniform
error up to **L/2 turn** either way. The camera can see both
lists and gets the short block containing n for free.

## Try two readings

Call the first two primes above z **p** and **p′**. Look
first at position 1/p of a lap, at time zero. The ideal angle
is n/p turns, wrapped onto the circle. If n is a multiple of
p, the report must fall within L/2 turn of zero. Call that
region the zero arc.

* **Outside the arc**, we can rule out a multiple of p.
  Try a fresh position 1/p′.
* **Inside**, try another position k/p. A multiple of p
  always puts the second angle in the zero arc too. Choose
  k to make that happen as rarely as possible for all other
  counts consistent with the first report.

Consider the [finite example](feedback.csv) with p=11,
p′=13 and L=1/4. It uses a simple model of the two lists.
One gives independent uniform residues at 11 and 13.
The other excludes zero at each prime. Use the first
reading to choose between 3/11 inside and 1/13 outside.
With the best final decision, the probability gap between
the two lists rises from 4347/40898 with the best fixed
second setting to 5023/40898. That takes accuracy from
about 55.31% to 56.14%. At this width and pair, two
regions already give the best score in the menu.

At L=3/4, splitting into just these two regions helps
at **none** of the three tested pairs. Allowing the setting
to depend on the **exact** first angle improves on a fixed
choice at all nine combinations of pair and width. The
test used every k/p and 1/p′. These are results for the
residue model. They give no guarantee on a particular
finite range of actual counts.

## The sharp accuracy as N grows

For the actual lists, the best balanced accuracy is

    1/2 + (C + o(1))/(2z).

With fixed settings C is the larger of two numbers.

* **1−L²** comes from looking twice at the same prime.
  Use k=⌊√p⌋. The two ideal angles become uniform on the
  square in the limit. The missing residue lives in a
  square of area L² after adding noise.
* **2(1−L) max(1−L,L)** comes from using two primes.
  Each zero arc gives a separate small change in the
  probability of the reports.

For feedback, first try k=⌊√p⌋ inside the arc and the
fresh position outside. This gives the column marked
“Simple” below. The best feedback uses more choices
inside. For example, with L=1/2 the simple rule only
ties the best fixed choice. A report near the middle
of the arc makes k=3 useful. At the exact center, ideal
first angles consistent with the report fill the arc
uniformly in the limit. Multiplying them by three
covers one full lap plus half a lap around the point
opposite zero. After the second error, the chance of
landing back in the arc is 5/12, below 1/2. This makes
a return stronger evidence for a multiple of p.

The [formula for feedback](PLAN.md#predictions) takes
the smallest return probability separately at each
first angle. It includes every rational slope A/B,
implemented by choosing k with Bk equal to A modulo p.
The [upper bound](PLAN.md#reduction-for-an-arbitrary-camera)
also allows arbitrary positions, positive radii, waits
up to any fixed power of N and arbitrary polynomial phases
of bounded degree. In the limit, each prime that matters
can spread the two ideal angles along a line or across
the whole square. If the others already spread them
that far, that prime leaves no leading signal. At most
two prime contributions can survive at any one setting.

One step in the [feedback proof](PLAN.md#what-can-change-when-the-first-angle-is-known)
uses a uniform shift along a line or across the square
to average away frequencies outside a chosen linear
space. If that space excludes (1,0), it also excludes
every (h,0) with h a nonzero integer. The shift then
averages **every** nonconstant harmonic of the first
angle to zero, making that angle uniform.

| L | Fixed C | Simple C | Best feedback C, bounds rounded out |
| ---: | ---: | ---: | ---: |
| 1/5 | 1.28 | 1.44 | 1.44799 to 1.44918 |
| 1/4 | 1.125 | 1.3125 | 1.32381 to 1.32481 |
| 1/3 | 8/9 | 10/9 | 1.12666 to 1.12748 |
| 2/5 | 0.84 | 0.96 | 0.98052 to 0.98127 |
| 1/2 | 0.75 | 0.75 | 0.76881 to 0.76950 |
| 3/5 | 0.64 | 0.64 | 0.65616 to 0.65682 |
| 2/3 | 5/9 | 5/9 | 0.57039 to 0.57105 |
| 3/4 | 0.4375 | 0.4375 | 0.44724 to 0.44791 |
| 4/5 | 0.36 | 0.36 | 0.36698 to 0.36766 |

## When more choices matter

The [exact table](limits.csv) tests 1,024 midpoints of
the zero arc. Restrict reduced positive slopes by A B²≤H,
keeping the uniform choice too. At H=512 there are 688
slopes. The [error bound](PLAN.md#can-infinitely-many-slopes-make-a-big-difference)
includes **both** the untested slopes and the gaps between
midpoints. At L=1/4 and 3/4, noninteger slopes improve
on all tested integers and the uniform choice at 74
midpoints each. At L=4/5 they do so at 146.

We guessed that H=32, just 40 slopes, would already
match H=512 at the midpoints. **Two misses** came at
L=1/5 and 1/2. For both widths the integer slopes and
uniform choice alone already give each menu's best score.

**Post-score explanation.** We compared the integer
winners again at those same midpoints. Write h for the
distance from the left edge of the first arc. To check
the return chance at integer A, average the triangular
function

    max(0, 1 − distance to the nearest integer / L)

over the interval from −Ah to A(L−h). This is
[formula (2)](PLAN.md#why-feedback-can-strictly-help)
at these widths. Every whole lap contributes the same
average L. Where the leftover piece lands matters.

* At L=1/5 and h=243/10240, the smaller menu chose 27.
  After four laps the extra 0.4 lap lies entirely outside
  the triangle, giving 5/27. At 33 the extra 0.6 lap
  runs from about 0.217 to 0.817 after six laps. It
  barely clips the triangle starting at 0.8. Diluting
  the whole laps this way brings the average down to
  50361577/276824064, about 0.182.
* At L=1/2 and h=65/4096, every even integer covers
  whole laps. Every odd integer through 31 puts the
  extra half lap around a peak or close enough to it
  to give at least 1/2. At 45 it runs from about
  0.286 to 0.786, near the trough. The return chance
  falls to 93344873/188743680, about 0.495.

The larger menu improved 106 and 86 midpoint values,
respectively. The changes in the midpoint estimate of C
were only about 0.000038 and 0.000113. Exact equality
was a stronger guess than close agreement.

Run `python run.py 337` or
`python -B experiments/337-second/check.py --details`.
The [driver](second.py) and [checker](check.py) agreed
on all 18 slope rows and nine finite menus. The
[plan](PLAN.md) scored **53 hits, two misses and no
unresolved comparisons**.
