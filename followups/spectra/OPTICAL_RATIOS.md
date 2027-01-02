# What one hydrogen line already fixes

Experimental methods · [Standard energy law](https://openstax.org/books/university-physics-volume-3/pages/6-4-bohrs-model-of-the-hydrogen-atom) · [Verifier](optical_ratios.py) · [Control](optical_ratios_check.py)

The earlier [hydrogen question](../../experiments/64-balmer/README.md) compared a formula with a line list. Here is a separate test with no measured values. It uses the ordinary ideal hydrogen law as a **baseline**. Any new model that puts this law in gets the following ratios for free.

Assume a transition from n to m has frequency proportional to 1/m² − 1/n², with the same positive scale for the series. Vacuum wavelength varies inversely with frequency. For m = 2 and a first line at n = 3, every wavelength divided by the first equals 5n²/[9(n²−4)].

| n | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ratio | 20/27 | 125/189 | 5/8 | 49/81 | 16/27 |

No dimensional constant survives that division. For example the familiar 8/5 is the **frequency** ratio of lines 6 and 3. A common wavelength stretch leaves the table unchanged.

## Where do the labels come from?

If the first two lines really come from m+1 and m+2, their wavelength ratio (second divided by first) is

    (2 + 3t − t³)/4,    t = 1/(m+1).

This is strictly increasing in t between zero and one. It therefore decreases with m. The nearest other integer series to m = 2 in this statistic is m = 3. Absolute error below 395/13824 in the ratio preserves the nearest-series decision for m = 2.

If lines can be missing, the interpretation changes. Multiply **every** level label by the same positive integer. Each energy difference is divided by its square. All wavelength ratios stay fixed. A direct search up to level 16 finds both the original sequence and the doubled one, with no other exact matches in that window. The general scaling ambiguity has no upper limit unless we supply other information.

A detector that reports only ratios cannot on its own establish the lower label, prove that consecutive levels were seen or predict the strength of a line. Knowing the absolute scale or detecting an intermediate line changes the question. This calculation does not recreate the earlier withheld comparison.
