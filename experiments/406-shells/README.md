# 406 · A lamp that goes dark on primes

**At 19 the lamp goes dark. At 49 it
lights up.** The same pattern works for
all the counts from 1 through 100. We
built the pattern from square numbers,
without putting a list of primes in it.

The lamp needs a full scan of a ring
whose arrows turn at a steady rate.
The initial direction can be anything.
The experiment calculates the ideal
brightness and checks how much error
the comparison can take.

## Try 19

Imagine four rows of marks. Each runs
from −10 through 10. Pick one number
from each row, square all four and add.
One way to get 19 is

    4² + 1² + 1² + 1² = 19.

Put the 4 in any of four places. Each
of the four numbers can have either
sign. That gives 4 × 16 = 64 choices.

The other way, ignoring signs and order,
uses 3, 3, 1 and 0. There are twelve
orders. Only three numbers can change
sign, so this gives 12 × 8 = 96 choices.

That makes **160 points**. Each is a
point with four coordinates at the same
distance √19 from the origin. Together
they form the shell for 19.

The lamp subtracts 8 × (19 + 1) = 160.
Everything cancels.

## Now try 49

| Absolute coordinates | Orders | Signs per order | Points |
| --- | ---: | ---: | ---: |
| 7, 0, 0, 0 | 4 | 2 | 8 |
| 6, 3, 2, 0 | 24 | 8 | 192 |
| 5, 4, 2, 2 | 12 | 16 | 192 |
| 4, 4, 4, 1 | 4 | 16 | 64 |
| **Total** | | | **456** |

Subtract 8 × (49 + 1) = 400. This
leaves **56**, enough to light the lamp.

Why does this work for every odd count
above one? [Jacobi's four-square theorem](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf#page=1)
says that for odd n the number of points
is eight times the sum of its positive
divisors. Only a prime has exactly the
two contributions 1 and n.

One needs its own check. It has just
eight points. Subtracting sixteen leaves
−8, which gives positive brightness. At
two we subtract exactly its 24 points.
At higher even counts we keep all the
points. Every such shell has at least
24, by the same theorem.

## How can the lamp do that without knowing the count?

1. Make an arrow for each mark. At −4
   and +4 the arrows both turn sixteen
   times per lap. The arrow at zero
   stays still. Add all 21 arrows.
2. Multiply four copies of the sum.
   Multiplying arrows adds their turns.
   Every choice of four marks contributes
   one arrow. All 160 choices for 19
   turn nineteen times together.
3. Make the subtraction with a second
   row of arrows turning 0, 2, 4, up to
   98 times. Multiply two copies of this
   sum, add one turn and scale by sixteen.
   For nineteen turns there are ten
   ordered pairs, from 0 + 18 through
   18 + 0. Subtract that entire pattern
   and a separate 24 copies of two turns.
4. Compare this reference to the unknown
   ring at **400 equally spaced places**.
   At each place rotate the reference
   back by the angle of the unknown
   arrow. Average the resulting arrows,
   then measure the square of the average
   length.

Only arrows keeping pace with the ring
survive that average. A different starting
angle rotates the final arrow without
changing its length.

## How can it go wrong?

* **Drop zero.** At 19, only 64 points
  remain. Subtract 160 and the lamp
  lights up by mistake. At eight, every
  point disappears. The lamp goes dark
  on a composite.
* **Keep only nonnegative coordinates.**
  At 19 the count drops to 16. At 49
  it drops to 44. The lamp stays lit on
  all 100 counts.
* **Shorten the rows.** Dropping ±10
  costs eight points at 100 and no
  answers change. Stopping at ±5 lights
  up 37 and makes 56 go dark.
* **Use 398 equally spaced places.**
  The sixteen corners of the box turn
  400 times. At those samples they keep
  pace with a two-turn ring. Prime 2
  now lights up.

See the [point counts and changes](lamps.csv).
Changing the shape of the ring so that
the arrows turn unevenly can also spoil
the cancellation.

## How bright is lit?

We divide the reference by 234,505 to
keep its length at most one. At 49
the brightness is (56/234,505)², about
5.70 × 10⁻⁸. One threshold of about
2.91 × 10⁻¹⁰ works for the full range.
At or below that threshold report dark.

Suppose we weaken a k-turn arrow by
multiplying its length by rᵏ. The lamp
still cancels exactly on primes with
the full scan. The positive readings
can become extremely faint.

| r | Dimmest lit count | Brightness there | Position bits | Brightness bits |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1.16 × 10⁻⁹ | 29 | 34 |
| 7/8 | 96 | 1.23 × 10⁻¹⁸ | 49 | 73 |
| 1/2 | 100 | 6.26 × 10⁻⁶⁶ | 129 | 234 |

These are [sufficient error budgets](budgets.csv)
with a fresh threshold for each r. For
example, in the first row allow each
ring and reference position to miss by
up to 2⁻²⁹ laps and the final brightness
by up to 2⁻³⁴. All other operations are
exact. With r=7/8 the 398-place error
at two is still present, but its brightness
of about 1.88 × 10⁻⁵⁵ falls below the
new threshold. Reporting dark can hide
a failure of exact cancellation.

The lamp is a way to see the geometry
behind a number. For counts this small,
ordinary arithmetic is often easier.
One lamp still needs a reference with
up to 400 turns, a whole ring of readings
and a precise final comparison.

## How to check

We also tested ranges ending at 16, 49
and 64. The [plan and proof](PLAN.md)
give the reference for each size and
the error bounds. All 3,311 checks and
predictions passed, covering 229 lamps
and twelve budgets. The [driver](shells.py)
counts signed points and the [checker](check.py)
multiplies polynomials independently.

Run these commands from the project root.

```sh
python run.py 406
python -B experiments/406-shells/check.py --details
```
