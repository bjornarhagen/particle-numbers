# 425 · Can the lamp prepare its filter only once?

**Yes.** For 100 possible counts the
first answer takes six convolutions.
Each later answer takes two if we
keep the prepared filter. The previous
[one-lamp design](../421-power/) took
22 on each wave at the same reference
setting.

We pay for this change in peak signal.
One prepared array reaches about **384**
on a scale where the incoming wave
has amplitude one. And a lookup with
stored answers still uses far fewer
products.

## What gets prepared?

The ring makes n turns, starting at
an unknown angle. Use 400 equally
spaced samples for counts 1 through
100. The speed must stay positive and
may differ from n by at most one turn
per lap. We want a light that reports
prime for any such smooth wave.

A convolution takes two arrays. For
each shift x it averages the products
of the first at y and the second at
x−y around the whole ring. It multiplies
their gains at each frequency.

Start with the [four-square reference
from 418](../418-polynomial/). At the
prime frequencies in range it has
gain zero. Every other frequency in
range has gain at least a known positive
amount. We can turn that into a filter
that passes the primes at full strength
and reduces the rest.

1. Subtract a scaled copy of the reference
   from the identity. Here the identity
   is a spike of height 400 at one site.
2. Convolve the result with itself,
   scale and subtract a multiple of
   the spike. This doubles the degree
   of the polynomial describing the
   filter. Do it four times. Keep the
   resulting array.
3. Convolve that array with the input
   wave. Call the result v.
4. Add a small multiple of the input
   to one copy of v. Subtract the same
   multiple from another copy. Convolve
   those two waves and scale the result.
   Light the lamp when the average of
   its squared magnitudes exceeds **.154**.

Only steps 3 and 4 need repeating on
later waves. This example uses the
higher of the two reference peaks.
The [formulas](PLAN.md#doubling-a-prepared-reference)
give all scalars for both settings.

## Why shift the two copies?

For a single frequency, multiplying
(v+d) by (v−d) gives v²−d². The two
mixed terms cancel. The subtraction
and scaling in step 4 then complete
another doubling of the filter degree
while squaring the input at that
frequency. This permits a final
multiplier that can also be negative.
Only its magnitude matters to the
power reading.

At this setting, filtering first and
then squaring requires filter degree
at least 21. Doubling to 32 takes
five steps. The shifted finish needs
a final multiplier of degree 32.
We can stop at 16 after four steps
and get the last doubling during
readout. The price is less suppression
at some frequencies. At count four,
the two final multipliers have
magnitudes about .059 and .242
respectively. Both meet the limit
of .25.

With that limit the [power bounds](PLAN.md#what-we-require-of-the-answer)
give a reading above .1625 on primes
and below .146 otherwise. On the
[smooth test wave](../411-filter/PLAN.md#a-ring-with-one-turn-reshaped)
the shifted design gave at least
.6245 on primes and at most .0568
on nonprimes through 100.

The [minimum of six](PLAN.md#exactly-how-many-convolutions)
requires a particular contract. Allow
linear combinations and convolutions
of any arrays built so far. Require
the final multiplier to pass zero,
stay bounded by one and suppress
**every** gain in a specified interval.
The output formula must hold as a
polynomial identity. A filter tailored
only to the finite list of frequencies
or a different way of reading the label
falls outside that minimum.

## Does preparation pay?

For counts through 100 each convolution
takes 160,000 complex products in our
direct implementation. The [totals](kernels.csv)
include 800 to make the reference.
Keep the final filter array of 400
complex entries for the later jobs.

| Design with reference peak about 7.77 | First wave | Each later wave |
| --- | ---: | ---: |
| Sequential updates in 421 | 3,520,800 | 3,520,000 |
| Double by squaring alone | 1,920,800 | 320,000 |
| Chebyshev filter then square | 1,120,800 | 320,000 |
| Chebyshev filter with shifted finish | 960,800 | 320,000 |

Both Chebyshev recipes saved products
already on the first wave at every
tested size and setting. Shifting
saved one convolution for two of
the eight settings and tied for the
other six. The new count of two per
later wave is minimal for the same
polynomial output. It applies even
with arbitrary stored polynomials
of the reference, processing one
new wave at a time.

**If stored answers are allowed**,
keep 100 bits for the labels. The
[explicit mask in 411](../411-filter/)
can make those bits for 1,600 products
to prepare its reference and another
40,000 to measure the channels. An
ordinary list can also supply them.
This calibration cost is separate
from reading the unknown wave.

* A bank of 100 channels reads the
  count for 40,000 products per wave,
  then one lookup gives the label.
* With the same stored choices we
  can check only the 25 prime channels,
  paying **10,000** products per wave
  and testing each power against
  (9/16)². Any success lights the lamp.
  Exactly one raw channel in the full
  bank would exceed the threshold.
* If we still want the final single
  power reading, make a kernel by
  adding the 25 unit waves at those
  frequencies. A given phase table
  allows this in 400×24 additions.
  The gains are exactly one there
  and zero elsewhere. Apply it and
  square as in 421 for the same
  320,000 products per wave.

The last two counts are direct
comparisons from the proved channel
bounds, outside the scored forecasts.
All costs above assume classical
arrays we can copy and combine.
The [ledger](PLAN.md#counting-the-work)
also lists additions, scalings, power
readout and storage.

## How much precision?

For the six-convolution example we
need **20 bits** for the stated
[amplitude target](errors.csv). Allow
absolute error 2⁻²⁰ per reference
site and the same root mean square
error after each whole normalized
update and after applying the prepared
kernel. Through step 3 these give
worst error about .0004265. One bit
less permits about .0008530, over our
target of 1/2048. The worst example
brightens a steady two. Missing the
amplitude target need not flip a label.

Allow position errors of 2⁻²¹ laps
on the input at the same time. Give
step 4 a further 1/1024 in root mean
square error after scaling, then allow
1/1024 absolute error in the power.
The [combined error](PLAN.md#error-in-the-final-answer)
stays below .008 in the reading.
The decision is safe. These limits
assume exact scalar constants. They
leave individual operation precision
open.

## Checks

The [driver](doubling.py) and
[independent replay](check.py) agreed
on 24 designs, 24 error budgets and
1,374 distorted inputs. All 3,401
checks and predictions passed. Both
programs predict the outputs from the
frequency components. The product
counts describe the direct design.

From the project root use standard Python.

```sh
python run.py 425
python -B experiments/425-doubling/check.py --details
```
