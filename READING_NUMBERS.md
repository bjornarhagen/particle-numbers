# Can you see whether a wave represents a prime?

**A plain wave can show odd or even at a glance. A specially
prepared picture can show prime or composite.** The difference
is what we had to do before looking.

Imagine a circle of little arrows. Start at the top with an arrow
pointing up. Walk around the circle once. If the arrows turn at a
steady rate and make 19 full turns on the way, the number we put
in is 19. We call the turn count the **winding**.

## Try 19 and 49

Look straight across the circle. For 19 turns the opposite arrow
points down. For 49 turns it also points down. Both are odd.
Yet 19 is prime and 49 is 7 × 7.

| How far you walk | Direction for 19 | Direction for 49 | Extra full turns on the way |
| --- | ---: | ---: | ---: |
| Halfway | 180° | 180° | 15 |
| One third | 120° | 120° | 10 |
| One fifth | 288° | 288° | 6 |

Try one seventh. Now the arrows differ. The one for 49 points
up, showing that seven divides the count. **We picked seven.**
Another composite can pass all four checks.

## One pattern for both 19 and 49

Try a [lamp made from four squares](experiments/406-shells/).
Pick four integers from −10 through 10.
Count the ways their squares can add to
the number, including order and signs.

| Count | Ways | Amount subtracted | Left over |
| ---: | ---: | ---: | ---: |
| 19 | 160 | 160 | 0 |
| 49 | 456 | 400 | 56 |

How can a lamp do that before we know
the number? Each mark makes an arrow turn
as many times as its square. Multiply
four copies of the sum of those arrows.
The turns add, so all 160 contributions
at 19 now keep pace with the 19-turn
wave. A second prepared pattern subtracts
8 × (count + 1) at
every odd number. It cancels 19 exactly.
At 49 the leftover 56 come from the
extra divisor seven.

The [full pattern](experiments/406-shells/README.md#how-can-the-lamp-do-that-without-knowing-the-count)
also handles even numbers. It gives a
dark lamp exactly on primes through 100.
One brightness reading takes a whole scan.
Average at 400 equally spaced places
before measuring the brightness. At 398
places the fastest part of the reference,
turning 400 times, matches a two-turn
wave at every sample. Now 2 lights up.

Can we get the squares by [watching
a pulse return](experiments/450-evolution/)?
Spread one impulse over 21 spatial modes.
In the quadratic model, mode three turns
nine times while mode four turns sixteen.
Take the fourth power of the returning
signal. Its frequencies now add four
squares. We still need to scan the
frozen unknown ring against this signal
and its rate of change. These two
averages already give the full count.
At radius one with the original linear
frequencies, the same test misses every
prime through 100.

We can [drop the derivative](experiments/453-twoorders/)
by reusing one record of the quadratic
pulse. Take its fourth and eighth powers
and compare each with the hidden wave.
For odd counts the two scaled readings
sum the divisors and their cubes.
Subtract one from each. At 23 there is
just one divisor left, so cubing the
first result gives the second. At 15
we also have 3 and 5. Now (3+5+15)³
is bigger than 3³+5³+15³. The two
counts gave the same first reading.
The second separates them.

Keep the 400 places. Make the arrows
[turn a little faster here and slower
there](experiments/409-steady/) while
keeping the same total count. Every
prime can give a little light. How faint
is faint enough to ignore? In [one test
at 19](experiments/409-steady/distortions.csv)
the leftover amplitude was about .00016
in the same units as the original 160.
At 49 it was
about 56.00062. Calling anything up
through four dark still gave all 100
answers correctly in that test.

Can the lamp tolerate a whole turn per
lap of speed error? [Separate comparisons](experiments/411-filter/)
at each frequency make this possible.
At 19 turns, only channel 19 clears a
threshold of 9/16 in amplitude. At 49,
only channel 49 does. Keep just the
prime channels and the lamp lights
for 19. This version stores all 100
answers. Repeating a filter made from
the four-square pattern avoids storing
them at a cost of 595,593,159 passes.
Reading the channel number directly
would give us the count.

Each pass costs two convolutions,
each averaging products of two waves
at every shift. [Study 418](experiments/418-polynomial/)
changes the pattern and keeps two
successive waves. Using both to make
the next one brings the total down
to **57 convolutions**, or 21 with
a stronger reference. The lamp still
needs all 100 frequency comparisons.

With [one more convolution](experiments/421-power/)
we can replace those comparisons by
a single reading. Combine the filtered
wave with a copy of itself. This squares
the power at each frequency, giving
more weight to a strong peak. For one
smooth speed change, the new total is
about .625 at 19 turns and .00018 at
49. The threshold .154 works for all
the allowed changes. The last step
alone takes four times the products
needed to read all the raw channels.

What if we keep the filter for the
next wave? [Study 425](experiments/425-doubling/)
prepares a reusable array by combining
the filter with itself four times.
Two more convolutions apply it and
give the final power test. Only these
last two need repeating. At 400 sites
the prepared array can reach about
384 times the incoming amplitude.
If we store the list of primes through
100, reading just their 25 channels
also works and uses 10,000 products
per wave instead of 320,000.

Repeating that last step lets the
lamp tolerate [more speed variation](experiments/424-threshold/).
With 400 samples, thirteen extra
steps after filtering suffice at
1.15 turns per lap of speed error.
The upper limit is about 1.15382.
At the limit itself the separate
channels still work. A single light
using these power thresholds can
give a stronger signal at four turns
than at seven after every step of
any chosen finite schedule.

If a precise complex mean is available,
[average the steps](experiments/428-neighbors/).
At 400 equally spaced sites use
unit arrows, each multiplied by
the conjugate of the preceding one.
Read the direction of the average
in units of .9° and round. This
takes 400 complex products and
recovers the count through 100.
At a speed error of one turn per
lap even a disk of radius 1/128
around the true mean is safe.

With an exact mean the speed error
limit rises to about 35.754 turns
per lap. At the limit, slowing down
137 steps of the 97-turn wave and
speeding up the rest can make it
match a 98-turn wave with the
opposite adjustments. Even asking
for just the prime label then fails.

Why 137 steps? The limiting group
has about one third of all steps.
The grid size and allowed error
move it away from that fraction.
An approximation worked in 11 of
12 [new tests](experiments/432-harmonics/README.md#the-one-missed-prediction).
At 1,600 sites and error radius
1/1,600 it gave 539 slow steps.
The exact answer was 540.

Can the same 400 arrows give more?
Take a [second average](experiments/432-harmonics/),
doubling each step angle before
averaging. The two readings together
give the count even when speed
varies by up to 66 turns per lap
and each complex mean has error
of magnitude up to 1/1,600.
Repeating the first average would
preserve the tie between 97 and 98.

Which reading carries the most
weight? On [large grids](experiments/435-staircase/)
the doubled angles can lead for
steady turning. With more variation
the first average can take over.
With still more, combining the two
can cancel the largest error.
Eight forecasts about the changes
in useful harmonics missed, including
one where two harmonic choices
moved down together.

How many averages are enough?
With 400 unit arrows and speed
error 100, [four work](experiments/438-bandwidth/).
[Three suffice](experiments/444-sines/).
Take the first three powers of each
step direction before averaging.
Rotate the three averages back
through 90°, 180° and 270°.
Call their vertical components x,
y and z. In radians the mean step
is close to

    π/2 + 1.650 x − .445 y + .084 z.

Multiply by 400/(2π) and round.
Even with errors of 1/1,600 on
the averages, the estimate misses
by less than .404 turns. Two exact
reports can confuse 97 with 98.
For exact reports with speed error
fixed at a quarter of the number of
sites, the least number of consecutive
averages grows logarithmically.

What if the 400 [positions move](experiments/447-sites/)?
Keep speed error 100 and the same
error allowance of 1/1,600 on each
average. Moving a site increases
one gap and decreases the next.
The total angle stays fixed but
the three averages can change.
Adjusting the three weights and
the reference angles covers shifts
of up to 3% of one spacing per site.
At 5.5% one layout can give the
same three reports for 97 and 98.
The exact limit remains open.

At [speed error 300](experiments/441-seam/),
a step can just reach a whole turn.
It points the same way as a step
of zero, although the speed must
always be positive. On 400 sites
the count now needs 200 consecutive
averages. Asking only for the prime
label saves one. At 199 averages,
99 and 100 turns can still match
but they are both nonprime. All
these averages must be exact.

Now [let one half be dim](experiments/433-amplitudes/).
Each product carries the lengths
of both arrows, so the bright
steps get more weight. A wave with
three turns can speed up on the
bright half and slow down on the
dim half. Reverse those changes
at four turns. With speed errors
within one turn per lap, the first
averages can have identical lengths
and both point at 3.15°. Dividing
each original arrow by its length
restores the unit-arrow guarantee
for exact, nonzero samples. Correcting
only the final length cannot help.

What if a [sample is already wrong](experiments/436-noisy/)
before we divide by its length?
Even replacing any two arrows with
arbitrary directions leaves the
count certain at speed error one
on 400 sites, with the other
arrows exact. Three dim neighbors
can spoil the result. A small
change in a short arrow can turn
it through a large angle.

Even [using both averages](experiments/439-together/)
on those same noisy samples can
leave three turns tied with four.
The original readings can still
give the count. Find the longest
bright stretch, add the signed
angle changes along it and divide
by the fraction of the lap it covers.
In the 400-site example at least
363 steps remain. The errors at
interior sites cancel in the sum.

To see why [half a turn matters](experiments/442-halfstep/),
let the speed differ from the
count by up to .49 turns per lap.
On 400 sites, the fastest step
at three turns and the slowest
at four are still .018° apart.
At .50 both can give 3.15°.
They can keep that speed on
nearly half the ring while a dim
stretch hides the extra turn.
With a fixed mean squared length
of one, the critical budget for
changes in length drops by a
factor of 101 at this speed limit.

[Read all 400 lengths first](experiments/445-sparse/).
Under the same error guarantee we
can then choose at most 14 directions
to recover the count. A small
measurement error can turn a dim
arrow through a large angle. Choose
pairs that are both bright enough
and far enough apart. On one wave
with a bright peak near site 31,
the seven pairs started with sites
30 and 32 and ended with 367 and 96,
crossing site zero.

Can we [reuse one direction](experiments/448-fourpoints/)?
Take steady turning and a budget
of 50π for changes in length.
Allow each arrow tip an error of
.0046875. After the 400 lengths,
**three directions** suffice.
For instance, if all measured
lengths are one, compare 0 with
1 and 0 with 2. The uncertainty
in each change is at most .844°.
The first comparison leaves at
most two adjacent counts. Those
counts predict changes 1.8° apart
in the second comparison.

We can also [look at individual
directions](experiments/415-lifts/) on
one frozen wave. Here the initial
direction is unknown. Each report can
be off by a bounded amount, even if
all the errors go against us. With
steady turning through 100 and exactly
1/400 turn of allowed error, two sites
cannot always give the count. A spacing
of 1/99 lap still gives the prime label.
The only possible tie is between 1 and
100, both nonprime.

For [odd or even](experiments/423-diameters/)
we can forget the starting direction
and the range. Measure three relative
angles across equally spaced diameters.
Append the first angle with its sign
reversed, then count the turns by
taking the shorter step each time.
If the readings go 330°, 90°, 150°,
the last angle after reversing the
first is 30°. On the running scale
this lands at 390°. Add the first
angle to get 720°, two turns, so the
count is even. The method works for
a speed error of one turn per lap
and angle errors below 30°.

The same six sites also give the
[remainder on division by three](experiments/426-residues/).
Compare each arrow to the one two
sites ahead. Suppose we read 300°,
330°, 10°, 30°, 50° and 0°. Keep
following the shorter steps. The
first, third and fifth readings now
give 300°, 370° and 410°. Together
they make three turns. The count is
divisible by three. Adding the raw
numbers would give only one turn
and the wrong answer.

Now allow half a turn per lap of
speed error and [30° per arrow](experiments/431-oddcycles/).
Each arrow's error enters twice
with opposite signs. A single
comparison can be off by 60°.
Three sites can give 240°, 60°, 60°
for both three and four turns. Six
sites form two interleaved triangles.
To confuse them at 30° would require
a jump in speed. With continuous
speed the six sites give the right
remainder even at that limit.

## What can one look settle?

One arrow, one light and one photograph can each give
a single answer. They take different amounts of work.

| Question | What we see | What we have to do first |
| --- | --- | --- |
| Odd or even? | One arrow points down or up. | Set the starting arrow up and look halfway around. |
| Divisible by seven? | One arrow points up exactly for a multiple of seven. | Choose seven and look 1/7 of a lap from the start. |
| Prime or composite? | One noisy look at the plain wave gives no guarantee for all counts. | A [prepared picture](experiments/292-chords/) can give certainty. For 49, combine 49 waves and check 48 places. |
| Do two counts agree? | One [average arrow](experiments/295-match/) has length one or zero. | Compare steady waves point by point around the entire ring. |
| Does 2 × 3 equal the third count? | One [comparison](experiments/338-product/) shows whether the arrows keep pace. | Prepare two new waves, play both movies and scan the third ring. |

The [point sensor test](experiments/291-eyes/) goes further.
Pick any finite set of positions. Allow even a tiny error in
each direction. For every prime there is a larger composite
that can give exactly the same reports. Even choosing where
to look next based on earlier answers cannot guarantee success
on every number in finitely many steps.

There are ways to learn more. Follow the entire curve closely
enough to count all the turns. Or supply a range. For numbers
from 1 to 64, the arrows at 1/4, 1/16 and 1/64 of a lap give
three digits in base four. You can then calculate whether the
number is prime. Photograph only the brightness of the original
arrows and every point looks the same.

## How did four checks score 92.5%?

In the [balanced test](experiments/318-screen/) choose prime
or composite with equal chances, then pick a count at random
from that group between 32,768 and 65,535. Look 1/210 of a
lap from the start, with error up to 1/1,000 turn. That one
reading checks divisibility by 2, 3, 5 and 7. Say “prime”
whenever the count passes all four checks. That scores 92.5%.

Now leave out composites divisible by 2, 3, 5, 7 or 11.
The same rule always says prime and scores 50%. Even using
everything in the first reading gives at most 52.06%.
Add a movie reading with error up to 1/32 turn and the best
score in the two-step test rises to 62.46%. The choice of
examples and the precision of each reading both matter.

## Can waves check a sum?

The [sum experiment](experiments/314-add/) takes three
waves with unknown steady turn counts. Mix and release them
eight times with carefully chosen changes of direction.
Measure the average arrow around the whole ring at time
1/16 after each release. Use a common reference direction
to combine those eight measurements.

One pattern in the mixture adds the first two counts and
subtracts the third. For 3 + 4 = 7 that leaves
zero turns. Its arrows all point the same way and their
average survives. A nonzero number of turns cancels out.
The eight releases cancel other leading patterns that can give the
wrong answer. Our first idea with six releases accepted
3 + 7 = 4.

The equipment matters. Take the average at just 16 equally
spaced places and even 3 + 4 = −9 looks true. The unwanted
pattern makes exactly one full turn from each place to
the next.

A [single release](experiments/317-single/) also works.
Fit eight copies of each wave around the ring, then add
one extra turn to the first, three to the second and four
to the third. Now 3 + 4 = 7 becomes **25 + 35 = 60**.
The extra turns make the other leading patterns cancel
around the ring. One light can read the squared length of
the average arrow. Combine the arrows before measuring
brightness. This preparation needs much finer detail.

## Can waves check a product?

Take two turns and three turns. At each place add the
directions of the two arrows. This makes a wave with
five turns. Subtract them to make another wave with
minus one turn. Now start the [two movies](experiments/338-product/).
At the top of the ring the five-turn arrow spins 25
times in a cycle. The other spins once. In a quarter
cycle the first gains **six turns**.

Scan a third, still ring backwards once during that
quarter cycle. Six keeps pace. Seven slips by a full
turn. Average the arrow showing the difference over
the entire scan. Its length is one for a match and
zero otherwise. The same preparation works for any
two input counts in this model, where the spin rate
is the turn count squared.

The order of the steps matters. Start the three movies
separately and combine the arrows only when measuring.
Now even a fixed budget of many noisy readings cannot
guarantee 51% accuracy on every proposed product.

What if the faster wave runs slightly slow? In the
movie with a finite ring radius, try doubling both
waves to ten and minus two turns. Watch them for a
quarter as long. The ideal gain is still six turns,
but the first error term grows four times as large.
[Combining the two comparisons](experiments/342-layers/)
can cancel that error. More pairs cancel more terms.

For input counts up to 256, the original pair needs
a radius of at least 65,535 in whole units even after
adjusting the reference speed. With 64 pairs the
smallest working integer radius falls to **1,808**.
Running all pairs in parallel cuts the wait by a
factor over 600. The fastest winding now makes
32,768 turns. Keeping all those clocks in step is
part of the cost.

Can we keep the radius at **one**? Take the waves
with five and minus one turns. Add four turns to
both and we get nine and three. Subtract four from
the originals and we get one and minus five. In
that pair the second arrow spins faster. Combine
many such gains and losses, giving each pair its
own time. We can [set those times](experiments/344-carriers/)
to reproduce the square rule throughout a chosen
range. With inputs up to 32, 127 pairs can finish
in less than a quarter cycle.

With just [two pairs](experiments/346-shifts/) at
the same radius, one working setup adds 752 turns
to both waves in one pair and subtracts 784 in the
other. It needs **56,426,498 cycles**. A timing
error of four parts in a trillion can spoil a match.
As the range grows, doubling the largest input
eventually multiplies the shortest possible wait
with two pairs by about 64. In each case the
observer still reads one final comparison.

## Can you choose where to look at random?

Suppose you can afford ten readings, or a hundred, or any other
fixed number. Allow each direction to have an independent random
error, equally likely anywhere in a small interval. Even with a
choice of where to look after each answer, you cannot promise
51% accuracy or better on **every** input.

The [random viewing test](experiments/296-look/) also shows
what changes when you can keep looking. For 19, the first
base-four digit suggests three. Check that guess at four random
places. If those readings rule out three, read another digit.
The next candidate is still three. Try five fresh checks.
By the third digit you have 19 and can stop after six checks.
You might stop too soon by chance.

With exact positions drawn uniformly around the circle and direction
errors up to 1/16 of a turn, the risk of a wrong count is at most
1 in 192. Restrict the random checks to 257
equally spaced marks and try 1,030. The first guess is two.
The extra 1,028 turns make four whole extra turns per mark.
Every check agrees with two. The rule always stops too soon.

## Can a random error leave the exact count visible?

Imagine an [error made of coin tosses](experiments/321-noise/).
For heads on the first toss add a quarter turn to the reading.
For heads on the second add a sixteenth, then a sixty-fourth
and so on. Tails add nothing. The total can reach a third
of a turn, yet the possible errors have gaps at every scale.

At one special position the sets of possible readings for
different counts never overlap. **One exact reading gives the
whole count.** This can require inspecting infinitely many
digits. Adding even a tiny independent uniform error of fixed
positive width takes away that guarantee.

What if the camera [rounds the angle](experiments/324-bins/)?
Give it a range from 1 to 64 and divide the circle into 4,096
equal bins. At 127/4,096 of a lap, pick the smallest count
that fits the reported bin. That gave the right count 99.05%
of the time with equally likely inputs. On the hardest input
it scored 82.81%. With this error, doubling the range calls
for roughly four times as many bins to keep high accuracy.

Move the camera two bins farther along the circle. At
129/4,096 of a lap it can now [read every count from 1
through 53](experiments/328-packing/) for **every sequence
of coin tosses**. The 54th count introduces a tie. With
the same error law we can always get perfect readings by
allowing enough bins. Doubling the range still costs
roughly four times as many. One way to read the answer
uses alternate bits of the bin number.

## Would a movie help?

In [one movie](experiments/305-movies/) the arrow at the top
makes 19 × 19 turns in one cycle for 19, and 49 × 49 turns
for 49. The difference is 2,040 turns. Look after a quarter,
a third or a fifth of the cycle. The two arrows agree each
time. A test that starts at a quarter and then tosses a coin
to pick the next time admits both numbers 95% of the time
with independent uniform errors up to an eighth of a turn.

Other times can separate this pair. Even so, the same limit
on 51% accuracy holds for every viewing strategy in the
[model](experiments/305-movies/PLAN.md#the-class-of-measurements).
Each reading can combine many places and times. Even the
average number of noisy readings would have to grow beyond
any fixed budget on some inputs.

What if we [retune the camera](experiments/327-retune/)
for the range? Take counts from 8,192 through 16,383 and
skip composites divisible by 2, 3, 5, 7 or 11. Try 30
positions, from half a lap to one thirty-first, with error
up to 1/64 turn. The best pair scored 79.87% in the
balanced test. Choosing the second position after seeing
the first answer raised that to 82.51%.

As the range and the list of excluded small primes grow
by the [screening rule](experiments/318-screen/), the best
score tends to 50% even with free choice of positions and
times in the movie above. This keeps the average number
of looks bounded and the error width fixed.

How fast does the advantage shrink? At 8,192 try
[one look](experiments/334-rate/) at 1/13 of a lap
before the movie starts. Thirteen is the first prime
we left unchecked. At the same error of 1/64 turn,
130 of the 830 remaining composites can land within
1/64 turn of the starting direction. All 130 always
do. None of the 872 primes can. Say composite there
and prime everywhere else. That scores **57.83%**.

At much larger ranges the possible readings for
neighboring marks begin to overlap. With this fixed
error the best one-look advantage above 50% eventually
shrinks in proportion to one divided by the first
unchecked prime. Looking at one lap divided by that
prime gives the right leading constant. This need
not be the best place at a particular range.

With [two looks](experiments/337-second/), we can use
the first answer to choose the second place. Suppose
we start at 1/13 of a lap. If the first angle rules
out a multiple of 13, try 1/17 of a lap. If it still
fits, try a different thirteenth of a lap. A multiple
of 13 must fit again. The second place can depend
on exactly where the first arrow landed.

In the growing test, the best use of that flexibility
beats choosing both places in advance for all sufficiently
large ranges. This holds for every fixed positive error
allowance below half a turn. The gain over a fixed pair
shrinks toward zero along with the advantage over guessing.

With a [growing budget](experiments/341-budget/),
the saving comes from **moving on after a no**.
Suppose we test divisibility by 13 at random
thirteenths of a lap. Any reading too far from
the starting direction rules out a multiple of 13.
We can immediately spend the next look on 17.
Choosing all the places ahead of time means we
might spend many looks on the same question after
we already know the answer.

Let z be the cutoff for crossing out small primes.
Give the camera m looks, at most a fixed multiple
of log z. As m and z grow, choosing where to look
after each answer can multiply the best advantage
over guessing by a factor of order log m. Even
the improved advantage still tends to zero.

## Can the time itself store the answers?

In a [different movie](experiments/327-retune/) the arrows
slip out of step with the repeating one. Start them pointing
right. Count one cycle of the repeating movie as one tick.
At tick **1,937**, the arrows for 2, 3, 5 and 7 point
roughly right and those for 4 and 6 point roughly left.
At tick **2,272** every answer reverses.

At one carefully chosen radius we can get **any** list
of yes and no answers for any finite range. We have to
supply the answers first to pick the time. The wait can
be very long, and the longer we wait the more accurately
we may have to set the radius.

Even [radius one](experiments/345-unitclock/) can
store any yes or no list for a finite range starting
at two. For the six counts above, tick **197** puts
the primes roughly right and the composites roughly
left. Tick **7,461** reverses them. All 64 possible
lists turned up in the first 16,422 ticks.

At this radius some arrows move together. At each
whole tick the angle for 38 is 17 times the angle
for two, up to whole turns. To aim them in opposite
directions we must allow some error. One eighth of
a turn is enough even for any longer list. The
choice of time still requires the answers in advance.

How long is long? Take counts from N through 2N−1 in
the growing balanced test. Even [waiting N⁶ ticks](experiments/331-waits/)
leaves the best score tending to 50%. Replace six with
any fixed power and the limit stays the same. This holds
even if the camera can choose a different radius, time
and position after each answer. The average number of
looks stays bounded and the angular errors stay fixed.
There is no numerical starting N for this conclusion.

Can we trade one long wait for [many short movies](experiments/347-wiring/)?
For counts from 2 through 513 we put all 97 prime labels
into 282 movies running together. Each took less than
three quarters of a cycle. Combining their directions
with one launch reading and a known rotation gave one
arrow pointing roughly left for prime and right for
composite. We set the clocks by comparing each answer
with the one two places farther along. At any fixed
error allowance below one eighth of a turn, every
disagreement costs time. Even a made-up list like
00110011… can be expensive because every such pair
differs.

An [unknown radius](experiments/329-radius/) changes
the problem again. Draw it uniformly between one and
two and keep it for the entire experiment. Now the 50%
limit holds even with unlimited waiting and the exact
frequency given away. The same frequency can come from
a larger count at a smaller radius. For just two carefully
chosen radii, we could use one tick at either. Tick 22,633
separated 101 and 149 from 121 and 169 at both radii.

## What if we can compare two lights perfectly?

Take away all the noise. Let the camera choose the
radius again. Ask [which light is brighter](experiments/350-signs/),
even by the tiniest amount. Allow a third answer
when they are exactly equal.

At N=524,288 try 1/17 of a lap at launch. Add a
reference arrow pointing right. The light reaches
full brightness exactly when the wave arrow points
right too. That picks out 5,918 of the 61,928
screened composites and none of the primes. Calling
all other counts prime scores **54.78%**.

Compare the same light with a second one half a
cycle later at radius one. Move the second camera
just far enough to make the two lights tie for
a chosen count. Even tuning this comparison
separately in 26 blocks with both lists in hand
gave only **53.51%** in the tested menu.

In the growing balanced test, a bounded number
of perfect comparisons still leaves the best
score tending to 50%. Each can mix a bounded
number of arrows using a polynomial of bounded
degree in their components. The wait can be any
fixed power of N. The distinction between a
comparison and a whole angle matters. At an
irrational fraction of a lap, every count has
its own exact starting angle.

## How useful is one angle with a limited number of marks?

At N=524,288 the [marked circle](experiments/360-marks/)
has 7,429 marks. Light every 17th, 19th or 23rd
mark starting at zero. At 1/7,429 of a lap the
launch arrow lands at a lit mark for 14,800 of
the screened composites and none of the primes.
That gives 61.95% balanced accuracy. The mark
index fits in 13 bits.

Try [eleven equal bins at any position](experiments/362-arcs/).
For counts 128 through 255, crossing out multiples
of 2, 3, 5 and 7 leaves 23 primes and seven
composites. We can place the camera and rotate
the bins to separate them perfectly. For 256
through 511 even the best arrangement scores
only 89.53%. We used the full lists to choose
the settings and score them in each range.

What happens if we [freeze the settings](experiments/368-transfer/)
after the first range? Keep every bin decision,
calling an unused bin prime. Every perfect fit
then scores below 50% on the next range. In the
setting with the most room for position error,
the prime 271 lands in the bin learned from
169 and 247, both composite.

Could a different decision in an empty bin
save it? [All eleven bins](experiments/374-frontier/)
were used in every perfect fit. Only twelve
different lists of predictions on the next
range were possible. Instead allow one prime
on the first list to be missed. Then the best
second score jumps from 47.21% to 60.70%.
If we choose one grid to do well on both known
lists, the scores are about 82.61% on the
first and 82.87% on the second. The largest
possible lower score is exactly 19/23.

Now [let the arrow move](experiments/371-frames/).
At radius 128 after 128 whole cycles, one
of 1,089 position and time settings separated
the first 30 counts with eleven fixed bins.
Waiting 16,384 cycles gave at best 22/23.
We used the same lists to tune and score
each camera.

Keep that [perfect frame](experiments/377-clockfit/)
and try the counts from 256 through 511.
It calls all 15 screened composites prime
and gets 31 of 43 primes right. Giving
the two groups equal weight, the score
falls to 31/86, about 36.05%.

What if we [combine many sites at launch](experiments/380-grids/)?
Project the arrows onto the direction at
zero. On q equally spaced sites starting at
zero the signed projections average to one
if q divides the count and zero otherwise.
Average four such grids of sizes 11, 13, 17
and 19, then add uniform noise between −1/8
and 1/8. Call composite above 1/8. The square
289 gives a signal of 1/4 from grid 17. The
prime 263 gives zero. The rule scores 100%
on both lists using 57 distinct positions.
Every surviving composite below 512 must
hit one of these grids because 23² is 529.

Now ask a [sorter with both lists built
in](experiments/393-gaps/) to light just
one of two lamps, prime or composite.
It must send **all** the collected power
to the right lamp. The earlier device could
compare a small average such as 1/4 with
a threshold. Here even one detection must
give the right answer. At N=256 on the
screened list the sorter needs exactly 76
sites. Let every count from 256 through
511 back in and it needs 246.

One extra prime can [force sixteen more
sites](experiments/398-sorter/). On the
screened list from 128 through 255, the
minimum is 22. Shifting to 129 through
257 adds only 257. Its difference from
169 is 88. At sites spaced 1/44 of a lap
apart the two waves now agree at every
site if we start at zero. Even with
arbitrary spacing the minimum rises to 38.

What if we score the [average of the two
groups](experiments/400-ports/)? Call the
shared signal composite. The 22-site grid
gets every composite and all but one of
the 24 primes right. The score is 47/48
even though 257 always gets the wrong label.

In growing lists, can [irregularly placed
sites](experiments/403-walks/) improve the
limiting score? At a budget of about
exp((log N)^(3/4)) sites, a regular grid
can reach 66⅔%. Under a [condition on
real zeros](experiments/403-walks/PLAN.md#external-input)
even arbitrary placements can do no
better in the limit. The proof with
older estimates alone gives an upper
bound of 83⅓% at that budget.

With [a small error bound ε for each
count](experiments/401-unique/), keep 38
sites. Their doubled positions must stay
close to equal spacing, and their weights
close to equal. Remove 137 and the exact
minimum stays 38. The largest deviations
can now scale as ε^(1/4) instead of √ε.
The same effect appears in a different
list keeping 137 and changing which two
counts give a scaled gap of 55.

Give each site [a little blur](experiments/383-blur/).
At N=256 use a Gaussian profile with standard
deviation about .1325/256 laps. The signal for
289 falls to 64.30% of its previous value.
Its chance of detection falls by the same
proportion. The score over the whole list
falls to 74.11%.

Now let [each photon sample a hidden site](experiments/385-counts/)
without blur. It gives one sign. At N=128 with
four photons and visibility ½, keeping the
total number of plus signs scored 62.17%.
Keeping each sign and letting it influence
the next setting gave 64.17%. Both scores
use the best settings in the tested menu.
Keeping the signs separately at unchanged
settings gives no benefit.

Now let the observer [choose one known
site](experiments/387-arrows/) for each sign.
At full visibility, an arrow pointing along
the reference direction always gives plus.
One pointing across it gives a fair coin toss.
At N=128 in a menu of twelve settings, three
signs scored 80.67% when chosen in advance
and 86.71% with feedback. At N=8,192 the
same budgets gave 56.73% and 58.57%.

What if we can [choose any position and
reference direction](experiments/390-projections/)?
Let L=log N. With the [real-zero gap
stated in two recent preprints](experiments/390-projections/PLAN.md#what-assumptions-concern-zeros),
the best limiting score is 50% at √L signs,
66⅔% at L^(3/4) and 75% at L/(log L)³.
These scores are attainable with settings
chosen in advance even without that gap.
The older estimates leave room for a bias
in the primes and give only a 75% ceiling
at √L signs.

For comparison, ask for [the entire
count](experiments/396-capacity/) at full
visibility. Start with the lowest bit.
Each sign can reveal the next bit with
certainty after the earlier bits tell us
which reference to use. From 4 through 7
two adaptive signs suffice. With all
settings fixed we need three, because the
even and odd branches each need a separate
second setting.

Can we stop earlier for a different
label? Ask if the count is a [sum of
three squares](experiments/413-shellgame/).
Here the detector gives a random binary
sign with known starting direction and
full visibility. The right reference
can make the answer certain.

Read the last two binary digits. At 01
or 10 the answer is yes. At 11 one more
sign settles it. Only 111 gives no.
At 00 divide by four and ask again.
On uniform ranges from 1 through a
growing power of two these four endings
are equally likely. Thus the mean tends
to two, plus a quarter of a reading,
plus a quarter of the same mean. That
gives **three**, the best possible
limiting average for certainty.

For a [perfect prime label](experiments/397-splits/)
we can stop when the remaining counts
are all prime or all composite. From
32,768 through 65,535 the minimum is
8,853 signs with settings fixed in advance
and 15 with feedback. Screening out small
prime multiples cuts those costs to 5,100
and 14.

Can a [lucky string of answers](experiments/416-timing/)
settle the label much sooner? From
64 through 127, five signs can confirm
any prime and four never suffice.
After screening, the only composite
left is 121. Each prime can now be
confirmed by one well chosen sign
excluding 121. The best setting can
depend on which prime we hope to
confirm. To say composite we must
exclude all 13 primes. This still
takes at least four signs.

On large lists the shortest possible
prime answer takes nearly as many
signs as reading the whole count.
The average over a uniform count can
be much smaller because most counts
are composite.

With 25 marks at N=128 ask which half of the
circle contains the arrow. The [best pair of
binary questions](experiments/365-looks/) chosen
in advance scored 89.13%. Let the first answer
choose the second position and dividing line.
The score rises to 93.48%, as good as seeing
the whole mark. At 29 marks both ways of asking
the two questions scored the same.

## Can a camera stay in one place and read the whole count?

Set the unknown [radius by tossing coins](experiments/333-coins/).
Start at one. Add a quarter for heads on the first toss,
a sixteenth for heads on the next and so on forever.
Keep that radius for the whole movie. Now the exact
frequency gives the whole count with probability one.
The gaps between possible radii help us rule out other
answers. With only a bounded number of noisy looks,
even unlimited waiting still leaves the growing balanced
test tending to 50%.

Give the camera [more looks](experiments/335-precision/).
For any count from 2 to 1,024 and independent uniform
errors up to 1/8 turn, 271 looks at the starting point
guarantee at least 99% accuracy over the coin tosses
and errors. Double the time after each look. This keeps
track of whole turns but takes **2²⁵⁷ ticks**. Nine
random places at launch suffice if we can move.

Draw the radius uniformly between one and 4/3 instead.
At that same starting point even the exact frequency
now gives at best about **2.63%** accuracy for equally
likely counts in the same range. The nine looks at
launch still work.

## How to make a picture that answers the question

The [interference experiment](experiments/292-chords/) changes
what we draw. To test 49, draw 49 waves. Label them from −24
to 24. Each makes the square of its label in clockwise turns.
Add their arrows at each point, divide by seven and measure
brightness, the squared length of the result.

Skip the starting point where all the arrows line up. Look at
the other 48 equally spaced points. Light a lamp if **any**
brightness is above 1.5.

* At the first point the brightness is one. At the seventh
  it reaches seven. The lamp lights. **49 is composite.**
* Repeat for 19 with labels −9 through 9 and divide by √19.
  All 18 readings are one. **19 is prime.**

The [proof](experiments/292-chords/PLAN.md#exact-response)
covers every whole number from two up. The aligned model got
all 100 cases from 2 through 101 right. Using only the first
spot missed 49 composites. Moving the camera back by 1/n² of
a lap gave a false light for 25 of the 26 primes tested.

### What does that one light cost?

| Step | For 49 |
| --- | --- |
| Prepare the waves | Combine 49 contributions with up to 576 turns each. |
| Take the picture | Read 48 places. The proven tolerance for displacement is 1/28,812 of a lap with brightness error at most 1/8. |
| Decide | Compare each spot with 1.5 and combine the results into one lamp. |

A moving wave can trade those 48 detectors for 48 timed readings
at one place. If you have 49 written down, ordinary arithmetic
only needs to check possible divisors through seven. The wave
shows how a visible answer can arise. These experiments establish
no speed advantage. They test mathematical models. No one was
asked to guess by eye.

An ideal [frequency sorter](experiments/311-sorter/) can
also send all prime counts to one light and the others to
a second light. Someone has to decide where each count goes
when building the sorter. Giving the first light a separate
channel for every prime already supplies the answers.

## Could one fixed picture spot a square?

Give the observer a range, say 1 to 64. The
[square test](experiments/297-square/) uses one reference for
all 64 inputs. Start eight waves. The equation makes their
arrows turn 1, 4, 9, 16, 25, 36, 49 and 64 times in one cycle.
Scan the unknown ring once during that cycle. For 49 the
seventh arrow keeps pace. For 48 every arrow drifts through
at least one full turn relative to the input and averages out.
Four brightness measurements over a cycle reveal the difference
even if the starting direction is unknown. The rates have to
be right. A different wave equation can spoil the comparison.

Even [where the camera sits](experiments/303-edge/) can matter.
In one version the fastest wave runs almost half a turn slow
over the scan. With 128 waves, moving the camera one sixth of
a lap forward swapped the answers for 16,384 and 16,383. Moving
it the same distance backward got every number through 16,384
right. The other waves contribute a small signal that decides
the two closest cases.

Can we recognize squares with just a few perfect
brightness comparisons? [Try two lists](experiments/352-powers/).
One has all the squares from 65,536 through 131,071.
The other adds 6 to each square. At a quarter lap a
single bright region separates these two lists perfectly.
Squares land on marks 0 and 1 of the four, and the
shifted counts land on 2 and 3. As the range grows,
we can choose shifts that eventually hide every fixed
rational mark. In that growing test even changing where
and when to look leaves a bounded number of comparisons
scoring 50% in the limit, with any fixed power of the
range as the waiting limit.

Now give away which of 16 equal blocks contains the
count. [One light](experiments/353-root/) recognized
**all 107 squares** from 65,536 through 131,071 and
rejected every other count. Set the radius to the first
count in the block. Choose the position, time and
reference using the square root of that first count.
The angle follows the square root of the hidden count
closely enough to tell whether it is a whole number.
This works on every range from N through 2N−1 for
N≥256 using ⌊N^(1/4)⌋ blocks. The same block information
still leaves the [screened prime test](experiments/350-signs/)
tending to 50%.

[Combining two arrows](experiments/354-quadrature/)
can widen the interval. Around one million, one
choice of settings for two movies and a single
brightness test recognizes squares from
875,000 through 1,125,000. The calculation bounds
the error over the whole interval. It gives no
reason to expect the rule to fail just outside it.

How much does the [block hint](experiments/356-blocks/)
tell us on its own? Start at N=2⁴⁰. Pair each square
with the count 720 higher, keeping both in the range.
In 1,024 equal blocks **every pair stayed together**.
The block alone scored 50%. Using it to set one light
gave 100%. With 40 blocks the same light scored 54.36%.
Now grow N and use the largest factorial at most N^(1/4)
as the shift. If the block count grows more slowly than
every positive power of N, the best score with a fixed
number of these comparisons tends to 50%.

The [camera for powers of three](experiments/300-aperture/)
uses a repeating pattern of bright and faint stripes. Each new
layer has three times as many stripes as the one before. Nine
layers detected 1, 3, 9 and so on through 6,561. They missed
19,683. An ideal pattern with detail at every scale recognizes
every power of three. Even that much detail cannot give a
universal prime test with the fixed measurements studied there.

Can we [recognize Fibonacci numbers](experiments/302-scales/)?
Give the layers 1, 2, 3, 5, 8, 13 and so on ripples. Give
every third layer to the same stack. Combine the three stacks
by averaging. That recognized all 17 distinct positive
Fibonacci numbers up to 4,096 with no false lights. Putting
everything in one stack gave 209 false lights. We supplied
the rule of adding the last two ripple counts to make the
next. Changing the starting values changed the sequence that
lit up.

There is a [two-look Fibonacci test](experiments/348-golden/)
with no layers. At radius one, start a known two-turn
wave pointing right at the origin. After a quarter
cycle its arrow points at the **golden angle**, about
137.51° counterclockwise from right. Use that direction
to mark a position on the ring.

Now start the unknown wave the same way. Look at the
mark at launch and the origin half a cycle later.
Measure how far each arrow points away from right.
For eight turns the angles are about 20° and 22°.
For nine they are 158° and 20°. **Is the first less
than twice the second?** If so, the positive count is
a Fibonacci number. The rule needs no list or upper
limit. As the counts grow, we have to read finer
angles and set the mark and clock even more accurately.

We can also [stay in one place](experiments/451-fibclock/).
Watch a two-turn reference wave against an oppositely
rotating clock arrow making four turns per cycle.
Start aligned. At their second meeting read the unknown
wave against its own opposite clock arrow making two turns
per cycle. Read that pair again half a cycle from launch.
The same shorter-angle test works. The first reading
comes about .309017 cycle after launch. Rounding to .309
loses 233 and admits 322.

What if we start with 0 and 1 and each time add
**twice** the last number to the previous one?
That gives the Pell sequence 1, 2, 5, 12, 29, …
The [corresponding clock](experiments/454-pelltime/)
gave exactly the right number of hits through 65,536,
but missed six terms and admitted six outsiders.
No change of the first time and fixed multiplier alone
repairs this test for the whole list. Measuring from
the **opposite** direction at the first reading and
changing the clock works. The half turn excludes
near misses with the wrong parity.

Could [one look](experiments/363-oneangle/) suffice?
At radius 2/√5 watch the origin after 5/4 scaled
cycles. The arrow points right again exactly at
1, 3, 8, 21, 55 and the rest of the even-index
Fibonacci list. This reaches a sharp limit. Fix
one place, radius and time and a finite set of
trigonometric comparisons on that arrow. If the
fraction of all counts accepted tends to zero,
at most half the Fibonacci terms can be accepted
in the limit. Even exact ties obey that bound.

How closely can an incorrect count approach
the target? For the [same camera](experiments/370-records/),
every new record for a near miss eventually
comes from just five starting pairs and a
single recurrence. The smallest possible
integer gap wins about 60.18% of the time
when the ranges end at successive powers of
four. Larger gaps can win because the same
gap gives a smaller angular error at a larger
count.

## Can a single brightness recognize the whole Fibonacci list?

Yes, if we change the motion. The one-look limit above
concerns a rotating arrow of fixed length. In
[452](experiments/452-native/) every arrow on a damped
ring shrinks and stretches in unison. More turns make
them swing faster. After the right inward push on a ring
of radius 2½, look anywhere at time T=5π(3−√5)/4. If
the squared length exceeds exp(−T/2), the *starting*
count is Fibonacci. The golden angle enters through
our choice of time.

At that instant the Fibonacci counts bring the arrows
close enough to the top of a swing. The signal can be
tiny. At 377 turns the brightness is about .00000922
above threshold. Round the time from about 2.999954
to 3 and the reading falls below it. For large counts
the required timing and brightness errors both shrink
like the inverse square of the count.

Is T just one time among many? With this exact push
of 1¼ inward on every unit arrow, it is the
[only time](experiments/455-onlytime/) that works
with a single fixed brightness threshold even if
we allow finitely many mistakes. Why so restrictive?
Success on large Fibonacci counts forces their
numbers of half swings to get closer and closer
to whole numbers. Those nearest integers then have
to obey the Fibonacci addition rule themselves.
No choice of time and threshold makes this same
bright-above-threshold test work for primality on
all sufficiently large counts.

Changing the push to about 1.644 makes the worst
limiting brightness margin about 41% larger after
scaling by the square of the count. Only the original
push has been checked at every small count.

What if the arrows still turn forward, but a little
unevenly? [Add a sine ripple](experiments/456-ripple/)
to their initial directions. Keep the lengths, winding
and inward push. Now the returning signals from opposite
directions can be slightly out of step. With a ripple
of just 1/8 radian, the mean brightness at 514,229
turns is already too low to recognize this Fibonacci
number. Even an arbitrarily small fixed ripple of this
kind makes the mean miss every sufficiently large
Fibonacci count.
Given any fixed finite set of cameras we can also place
the ripple so all of them miss every sufficiently large
Fibonacci count with this threshold.

Could a better threshold fix the mean? In a [further
argument after the tests](experiments/456-ripple/README.md#an-exact-match-with-twice-the-count),
a rippled launch at 832,040 turns and an evenly
spaced launch at 1,664,080 can give **exactly the
same mean brightness**. Only the first count is
Fibonacci. The same ambiguity is possible at one
chosen camera, potentially with a different ripple.

## How much of the picture do we need?

With that single sine ripple, look where the two incoming
waves have picked up the same extra angle. This happens
at the original ripple's peak and trough. From a million
turns onward the [original brightness test works there](experiments/457-nodes/)
for ripple heights through 1/4 radian. Simply choosing
the brightest spot can admit 18,454,930, twice a Fibonacci
number. A small angle difference there helps cancel a
timing error.

Can we find those two sites without knowing which way the
ripple points? [Compare opposite readings](experiments/458-compass/)
in a frozen picture. For some counts the pair we want
has the brightest **average**. For others, seek the
dimmest average or equal brightness. In one example
at 1,346,269 turns, 90 brightness readings locate the
pair to within .000008°. Deciding whether the count is
Fibonacci still needs an accurate brightness comparison
at the chosen site.

If we only want that yes or no, [six fixed sites](experiments/461-sixsites/)
can do it. Take three opposite pairs evenly around the ring.
Average the brightness at the ends of each diameter. Undo
the main distortion from the sine ripple and fit the curve
through the three corrected readings. The curve tells us
whether the flash is present even when the bright spots
lie between cameras. With at most N turns, errors up to
1/(8N²) per brightness in units of the cutoff are safe.
In 48 Fibonacci tests the brightest sampled
pair alone caught 24. A fit without the correction caught
28. The corrected fit caught all 48.

Can we use fewer sites? [Five equally spaced cameras](experiments/468-grid/)
suffice with the same error bound. After undoing the
distortion, the important terms are a constant, a ripple
with one cycle and a ripple with two cycles. Five sites
separate them. At four or fewer equally spaced sites,
all readings can agree exactly for a Fibonacci count and
its double. This leaves other camera arrangements open.

The shape of the launch matters. [Add a second ripple](experiments/460-opposites/)
that cycles twice around the ring. In one example at
18,454,930 turns, a single bright end pulls the average
above threshold. Requiring **both** ends of some diameter
to light up rules out this false positive. Change the
phase of the second ripple and even that rule can miss
every sufficiently large Fibonacci count.

Could a better calculation always save those six cameras?
Allow a [ripple that cycles six times](experiments/463-masking/)
around the ring. At 63,245,986 turns a shift of less than
one ten-millionth of a radian in the starting directions
can make **all six brightnesses match exactly** those of
126,491,972 turns with no ripple. The first is Fibonacci,
the second is not. The ripple repeats at every camera.
Between them there is a point where the incoming waves
pick up the same shift. The first picture is above
threshold there and the second stays below throughout.

With more general smooth ripples and the same error budget
as the six-site test, seven readings can agree for this
pair. A [further proof after the tests](experiments/463-masking/README.md)
raises that to nine. This holds for any deterministic
strategy that chooses each site from the readings so far.
The ripple can be fixed before the first reading.

With a one-cycle sine ripple, keeping each arrow's direction too
lets us recover the whole starting count. Try
[17 equally spaced sites](experiments/459-spectrum/)
when the count is between 98,201 and 98,217. For each
candidate, undo that many turns around the picture and
average the arrows. At 98,209 turns a ripple can leave
almost nothing at the true count. But **both neighbors**
give long averages. The count sits between the two peaks.
With enough evenly spaced sites this works on any known
range from 32,768 upward. The allowed errors can shrink
as the inverse of the largest count.

How many of those arrows do we need? [Take five at a
time](experiments/462-sparse/), shifting the group a
little around the same picture. The change in the winning
average's direction resolves more of the count with each
shift. For 1,346,269 through 2,692,538 turns, forty sites
suffice. A [tighter bound after the tests](experiments/462-sparse/README.md#nine-choices-after-the-tests)
brings this to 35. Their positions have to be precise.
An error of 2⁻³² radians works in this example.

## What if we can see the entire brightness picture?

Keep the inward push and the observation time set by
the golden angle. Allow smooth changes in the starting
directions. Can a Fibonacci count and a count outside
the sequence look the same **everywhere**?

Start with a Fibonacci count and add at least 200,000
turns to reach the other count. With both counts above
a million, the [smaller count is brighter somewhere](experiments/464-heights/).
That difference can still be tiny. For [63,245,986
and 64,078,026 turns](experiments/465-twins/), the gap
can stay between 4 × 10⁻¹⁷ and 6 × 10⁻¹⁷ at every
point after removing damping. A camera with errors
up to 3 × 10⁻¹⁷ could report the same picture for
both counts.

Why so close? Near a bright return, arriving slightly
early looks much like arriving equally late. Changing
the sign of the timing error on part of the ring lets
two waves have different average errors, as required by
their different counts, while keeping the same leading
brightness pattern.

Reverse the order, making the [larger count Fibonacci](experiments/467-third/).
Now the smaller count has a higher ceiling on brightness
and room to imitate the larger count below that ceiling.
With a new smooth correction at each step, the gap can
shrink faster than 1/n², 1/n³ or **any fixed inverse
power** of the smaller count n along a sequence of pairs.
Whether they can agree exactly everywhere remains open.

These matches need increasingly fine adjustments. If the
added angles contain [only frequencies up to d](experiments/466-bands/),
then 100d fixed cameras suffice for Fibonacci membership
for all sufficiently large counts. For example, if the
allowed ripples make one or two cycles around the ring,
the proof uses 200 cameras and first covers the 128th
Fibonacci term. The actual requirement may be much lower.

Can we also hide whether the count is prime? Compare
[433,494,437 and 434,840,706 turns](experiments/470-turns/)
at the same Fibonacci observation time. The first count
is prime, the second even. With even spacing at launch
the normalized brightnesses differ by about 1.10 × 10⁻¹².
Tune a separate smooth ripple for each launch and the
difference drops below 3 × 10⁻¹⁹ at **every** point.
The pictures are distinct, but errors up to 1.5 × 10⁻¹⁹
can hide which is which. The construction uses a near
return of the wave at this time. It also works for
other pairs where neither count is prime.

## Can motion reveal the whole count?

Try [three frames very close together](experiments/469-movie/).
Keep the middle frame at the Fibonacci observation time.
The two extra frames show how fast each spot changes
brightness. If the starting count is between N/2 and N,
with N known and at least two million, four cameras a
quarter lap apart can recover it. This works with the
general smooth angle errors of 457.

Each camera sees two incoming parts of the wave. Their
original positions matter because a ripple in the
starting angles changes the apparent rate of oscillation.
Across the four cameras, the eight original positions
are almost evenly spaced. The shifts in rate largely
cancel. A [different middle time](experiments/469-movie/README.md#two-cameras-at-a-different-time)
lets **two opposite cameras** do the job.

The tradeoff is timing. For 1,346,269 through 2,692,538
turns, the spacing between frames is about 3.65 × 10⁻⁷
in the equation's time units. One sufficient error
budget allows a clock error of only 1.37 × 10⁻¹⁶.

Can we use fewer readings? In the same count range,
[three sites in one early frame](experiments/471-early/)
give the count. Set the time to πR/(4N), with R=2½.
This catches all the candidate waves on the first drop
in brightness. A faster drop indicates more turns.

The ripple can make that rate misleading at one site.
In a test with 1,346,270 turns, the first site suggested
1,346,271. Take two more sites a third of a lap apart
and average the three estimates before rounding.
All 90 tests gave the right count. Even two opposite
cameras can give identical readings at adjacent counts,
so three is the minimum for equally spaced sites at
this time. The proof allows errors of .01/N in each
normalized brightness with exact time and positions.

## What changes if we can measure motion directly?

At time .1 measure the change of the field along
a line moving at wave speed. First correct for
damping by writing y=exp(t/4)u. Take the length
of y_t+y_x at each site. Adding the derivatives
before taking the length picks out the contribution
traveling in one direction. Even when the field
passes through zero, this reading can be large.

With [three equally spaced probes](experiments/499-array/)
we can recover every positive starting count with
no upper limit. In a five-turn example the local
estimates are about 5.52, 4.74 and 4.74. The first
alone suggests six. The mean rounds to five.
The proof allows .0005 absolute error per reading.
Use four sites if zero is possible.

**Why three?** One more turn adds .4 to the
phase slope everywhere. An allowed ripple can
add .2 at two chosen locations on the first
ring and subtract .2 at the same locations on
the second. It makes up the difference elsewhere.
[Three ripple shapes](experiments/502-pairs/)
cover every possible separation. Even choosing
the second site after the first reading can
leave adjacent counts indistinguishable. A
[further argument](experiments/502-pairs/README.md#exact-derivative-readings)
shows how small adjustments hide the difference
even with perfect readings.

All three methods below use the same launch
and the known wave equation. Each has a
different cost.

| Measurement | What we need |
| --- | --- |
| [Three or four local derivatives](experiments/499-array/) | A clock and fixed absolute accuracy as readings grow without limit |
| [One wide detector](experiments/503-aperture/) | Local derivatives over at least 70% of the ring, an accurate clock and a calibrated average |
| [Two frames per site](experiments/504-frames/) | A known ceiling N≥10,000 and two complex samples on the same scale and phase at each site |

The wide detector takes a root mean square.
Square each local length, average, then take
the square root. Reverse that order by adding
the complex arrows first over the whole ring
and all pure positive counts give zero.
With the squared lengths a short 9° arc can
still hide one extra turn. The minimum
sufficient coverage is open.

The two frames are 1/N apart in time. Each
probe also moves 1/N along the ring. The
sampled field can have error .0002/N per
reading. The allowed independent time and
position errors are .00002/N². The displacement
during the gap matters. At the ceiling of 10,000
turns, treating the two-point difference as
the exact derivative gave 9,735 in one test.
Accounting for the gap restored 10,000.

## Can the wave tell us when to look?

With a known ceiling N of at least a million,
[one early picture](experiments/472-ceiling/) can
cover **every positive count** up to N. Three equally
spaced sites suffice with normalized brightness error
at most .001/N². At a million that means 10⁻¹⁵.
The smallest counts matter because the first loss
of brightness depends on the square of the local
rate of turn. Brightness can hide the sign of that
rate. [Zero and one turn can give exactly the same
three readings](experiments/475-zero/). If zero
is possible, four sites are necessary and sufficient
on a uniform grid at this time.

Remove the ceiling. Even a sequence of [whole
brightness pictures](experiments/474-aliases/) can
leave a Fibonacci count looking like a count outside
the list. The same problem affects primality. For
any fixed cap on snapshots, however accurate each
one is, a much faster wave can complete enough extra
swings between observations to fit all the same
reports. This requires a positive error allowance
on each picture.

Here are ways to read the whole count from a million
turns upward, with different costs. All allow the
smooth launch errors of 457 except the long wait.

| Approach | What it needs |
| --- | --- |
| [Time the first half-brightness event](experiments/473-trigger/) at three sites | Monitor continuously from launch. Allow timestamp errors up to .005 times the **square** of elapsed time. |
| [Compare a time and its double](experiments/476-triangle/) | Use an exact clock and identical replays at earlier and earlier times. The push makes a small mismatch that reveals the first swing. |
| [Wait for frequency drift](experiments/477-strobe/) | Start evenly wound. At a million turns, one camera takes 37 snapshots in order. Damping shrinks the final raw brightness budget so much that an error bound of 2⁻ᵇ takes b = 185,775. |
| [Check a small brightness peak](experiments/478-peaks/) | Replay while testing possible counts. A [proof after the tests](experiments/478-peaks/README.md#post-plan-a-faster-search) narrows the guesses by halving the time. At a trillion turns the bound is **at most 87 readings**, with the stated brightness accuracy and clock errors up to 2⁻⁹⁹. |

Each search with individual snapshots has a finite
length for each actual count. None has a common cap.

## Can a camera simply collect light?

Try [one weighted exposure](experiments/479-exposure/).
Integrate continuously for .01 time units. Give the
first instant the most weight and fade smoothly to
zero. This suppresses the effect of cutting off a
partial swing at the end. After removing damping the
average is just above one half. Doubling the count
leaves roughly a quarter of that excess. We can set
the spacing of [three later frames](experiments/469-movie/)
from this reading.

From a trillion turns upward, [three simultaneous
exposures](experiments/480-shutter/) can give the
whole count directly. They use a shorter duration and
a different weight. At a trillion turns the allowed
error per exposure is about 2.34 × 10⁻²⁹. Doubling the
count calls for eight times finer absolute precision
to tell neighbors apart. Both methods require enough
stored precision to read more digits as needed, or
identical replays at increasing accuracy.

The shape matters. Mixing in [one part per million
of uniform weight](experiments/479-exposure/README.md#one-part-per-million-can-change-the-sign)
can put the first average **below** one half. In the
three-exposure method a [small calibration change](experiments/480-shutter/PLAN.md#an-imperfect-shutter)
can make adjacent counts give the same reading
everywhere, even with exact measurements.

## Can we throw away the clock?

**One mark on the brightness scale can be enough.**
Start with an evenly wound ring of at least five
turns. Keep the usual radius 2½, damping and inward
push. Watch the raw squared length continuously
and exactly at any point.

1. Mark the brightness exp(−5π/2), about .0003882.
2. Skip the launch itself. Count returning peaks
   strictly above the mark until the first one at
   or below it.
3. Halve that tally and round up.

Why halve it? By the time the two parts of the wave
have each traveled a lap, the brightness has made
about two swings per starting turn. Damping brings
the peaks down to the mark around then. The [proof
after the tests](experiments/489-order/README.md#one-fixed-brightness-level)
puts the tally at either 2n−1 or 2n. Nine and ten
both give five. The clock can run irregularly, and
the brightness scale can bend continuously as long
as it preserves order, the endpoints and this mark.

Remove the mark and allow each possible explanation
its own clock and brightness response. At large counts
[the entire trace can match exactly](experiments/489-order/).
Keep brightness calibrated and even a small clock
error can hide a turn early on. As the peaks fade,
one wave has had more time to dim. For evenly wound
counts n and n+1 the [best possible match](experiments/483-drift/)
with small changes in clock rate and starting delay
leaves a maximum gap close to **1/(en)**. The factor
1/e comes from the maximum of (t/2) exp(−t/2) at
time two.

## What changes with noise or uneven winding?

**A five-turn wave can give four.** Add
.000003 sin(5θ) to the starting angle and
watch at θ=0. We found the failure in a
[numerical search](experiments/492-break/)
and [bounded the full wave](experiments/493-witness/)
in a separate calculation.

At peak nine the five-turn component of the
field is about −.02193. A part common to the
whole ring has grown to +.01151. The two
partly cancel. After adding the small remaining
components and squaring, the brightness is
about .000109. That falls below the .000388
mark. We tally eight high returns, so the
answer comes out four. An earlier measurement
with extra calibrated levels gives five.

We [checked all the peaks again](experiments/497-repair/)
on this five-turn wave after subtracting the
spatial mean from each reading. Peak nine now
reaches about .000507, and peak ten is the
first below the mark. The answer is five.
Half the difference of two simultaneous arrows
at opposite sites gives five too. We changed
only the measurement. The growing part still
affects the wave itself.

[Three ways of watching the same launches](experiments/496-subtract/)
help separate timing from sensing. With raw
brightness at one site the late count was
correct in 100 of 312 numerical traces. Reading
earlier with extra calibrated levels gave 310
correct and two without a stop by time 19.
Both rules gave all 312 counts when we first
subtracted the common field. Half the difference
between two simultaneous fields worked too.
Both changes require the arrows' directions
on a shared scale, before squaring.

This test used evenly wound launches and ripples
with exactly one cycle per turn, including
repeated observations by symmetry. Locating
the second probe can itself reveal something.
Try half a lap at launch, then a quarter, then
an eighth, stopping when the distance between
the tips of the two unit arrows exceeds one.
The number of failed tries gives the number of
times the starting count can be divided by two
before it is odd. The peak rule never uses this
information.

### When both probes miss the same turn

Keep the five turns and the same tiny ripple
amplitude. Change just the number of cycles
in the starting ripple from five to four.
[The opposite pair now gives four](experiments/501-slow/).
The growing component makes one cycle around
the ring. Like the main five-cycle wave, it
changes sign at the opposite point. Half the
difference keeps **both** components.

Move the second probe to 45° from the first.
Rotate its arrow back through 45°. The one-cycle
parts now agree, while the five-cycle parts
point in opposite directions. Half the difference
keeps the five-cycle wave. The ninth peak clears
the mark and the rule gives five again. This
repair uses the symmetry of the chosen ripple.

In [a wider test of five-turn launches](experiments/498-sidebands/)
the late count with opposite probes worked on
68 of 108 numerical traces. A filter using six
sites gave 107 correct answers. In the [one
miss](experiments/498-sidebands/README.md#why-the-six-site-reading-still-failed-once) the
filtered brightness at 45° equals the mean of
the readings at 0° and 90° at every instant.
Both outer peaks clear the mark. They arrive at
different times, and the mean stays below the
mark on that return. This filter was designed
to keep five cycles. It would discard seven.

### When can we trust one mark?

[From a million turns upward](experiments/490-ripples/)
the one-marker rule works for every smooth
ripple within the limits of 457. After a lap
the two arriving parts of the wave carry the
same starting phase error. The difference
cancels. The proof bounds both the height
error and the risk of counting extra peaks.
The smallest count where this guarantee starts
is still open.

For an evenly wound launch two different kinds
of error matter.

* If the [mark is misplaced](experiments/491-tolerance/),
  the critical relative error is about 3.927/n
  at large n. At the boundary two adjacent
  counts can give identical readings from
  launch onward under different calibrations.
* Add continuous noise **before** the unknown
  detector response. Even a tiny positive
  allowance can prevent a reader with only two
  known levels from deciding when to stop.
  [Three levels can suffice](experiments/494-gates/)
  at the stated accuracy. Two levels identify
  a completed return and the third tests it.

## What if brightness itself is calibrated?

These four rules tolerate the smooth initial angle
errors of [457](experiments/457-nodes/). They require calibrated
brightness and continuous observation. The three-site
rules use cameras one third of a lap apart. Each rule
gives a whole count with no prior ceiling.

| What to keep | Sufficient conditions |
| --- | --- |
| [Two drop times](experiments/481-ratio/) at three sites | From a million turns upward, a ratio removes each camera's unknown constant clock rate. At time t allow .001t² in brightness error and .001t³ in timing error in true time units. |
| [The first peak](experiments/482-height/) at three sites | From a million turns upward, allow brightness error .05/n². No timestamps are needed. |
| [The last peak and number of returns](experiments/484-pace/) at three sites | From a million turns upward, stop as the maxima fall below .5. After m returns allow .0001/(m+1) error. |
| [A tally against a changing threshold](experiments/485-lap/) at one site | From 100 million turns upward, watch through n+1 returns. Allow .03/n error. The starting ripple cancels as the two incoming parts meet on the far side. |

For evenly wound rings, that last rule tolerates
the same errors [from 34 turns onward](experiments/487-small/).
With exact readings it works from seven. At five
and six the peak we need falls short of the .01
needed to register a return. Lowering that level
to .007 fixes both.

If we only know the damping coefficient lies between
.4 and .6, the launch push can still set the scale.
For evenly wound rings of at least a million turns,
[read at three and four times
the first half-brightness time](experiments/486-gain/).
This allows an unknown constant clock rate and gain,
but needs precise timing and brightness.

## Can two fading peaks recognize Fibonacci?

For an evenly wound launch of at least 100,000 turns,
watch as the raw brightness peaks drop past a level
set by the golden angle. Keep the last peak at or
above that mark and the next one. Their difference tells
us how much room to allow when comparing the higher
one to the mark. The [two-peak test](experiments/488-marker/)
allows errors of .1/n² and uses no tally. It still
requires continuous observation. At 121,393 turns
we watch through 46,369 returns.

The score must lie between .25 and .80. With no
added bias, 121,393 and 196,418 give scores near
.64 and .41. Both counts are Fibonacci. Their
doubles give about .98 and .07. One misses high,
the other low. Both limits matter.

For a smooth ripple that reverses sign halfway
around the ring, try [two opposite cameras](experiments/495-opposite/).
Each keeps two peaks. At **14,930,352 turns**,
with .6 sin θ added to the starting angle,
one camera selected peak 5,702,887 as the
last high peak. The other selected 5,702,886.
The four heights tell us how to adjust for
the different returns. Averaging then cancels
the ripple and gives the correct Fibonacci label.

This second test starts at ten million turns
and needs brightness errors at most .1/n².
It uses the same golden marker as the first.
The cameras can run on different clocks but
must each watch roughly .382n returns. A ripple
with two cycles can shift both readings in the
same direction. In one [tuned example](experiments/495-opposite/controls.csv)
that made 29,860,704 turns pass as Fibonacci.

A [deduction after the tests](experiments/495-opposite/README.md#a-frequency-limit-on-the-starting-ripple)
covers a starting angle error with frequencies
up to L cycles per lap. Take L+1 equally spaced
cameras. Align their chosen peaks with the
first camera and average. Each allowed ripple
frequency cancels. With only L cameras, a ripple
of L cycles looks the same at every site. This
can fool the averaging rule even with exact
measurements.

### The spacing also tells us the count

[Study 500](experiments/500-placement/) uses
the same two heights per camera in a different
way. The drop from the higher peak to the lower
one narrows the starting count to at most two
neighboring integers. The position of the golden
mark between the heights helps separate them.

For example, **1,134,903,170** is Fibonacci.
The next integer is not. At one camera these
counts can give the very same [two reported
heights](experiments/500-placement/controls.csv),
even with the same choice of return. The two
launches have different smooth ripples. We use
the permitted brightness error in this example.

Take a second camera at least 75° away. Align
the two readings if the cameras chose different
returns. Their combined error is now small
enough to exclude the wrong neighbor. This
recovers the **whole count** for every allowed
smooth ripple from ten million turns upward.
One camera suffices if the phase error contains
only one and two cycles per lap or a mixture
of them. Allowing three cycles permits the
ambiguity above.

Even [two cameras within 20° of one another](experiments/500-placement/README.md#a-deduction-after-the-tests)
can be fooled by a ripple that mixes one and
three cycles per lap.
Later studies narrowed that interval.

This method uses calibrated heights, the exact
golden marker and the same .1/n² error allowance
as 495. It still watches about .382n returns.
Recognizing Fibonacci after recovering the count
requires a separate arithmetic check.

### What the drop between two peaks tells us

At **64°** a Fibonacci count and the next integer
can put the golden mark in [the same average
position](experiments/506-separation/) between
the peaks. The four heights still tell us
which count we have.

The wave brings in information from both sides
of the camera. The **position** of the mark
between peaks tells us about the accumulated
change in angle. The **drop** between the
heights tells us how fast that change is
happening. The general fading of the wave
makes this possible even without a clock.

A ripple that hides an extra turn has to
fit both facts at both cameras. Its steepness
and how fast it can bend are limited. [Using
the two facts together](experiments/507-spacing/)
guarantees recovery from 60° apart. Halving
the permitted error brings this down to 44°.
With perfect heights, 27° suffices. These
are sufficient distances, each measured
along the shorter arc.

At the original accuracy, [56.7° or less](experiments/505-overlap/)
permits **identical reports** from 1,548,008,755,920
turns and one more. Here both peak heights
match at both cameras. Even choosing where
to put the second camera based on the first
pair of heights can fail within this range.

A [tighter bound on how fast the ripple
can bend](experiments/511-margin/) brings the
guarantee down to **57.9°**. This leaves just
1.2° between the two results at .1/n². We
have no proof of a single sharp transition
inside that gap.

### Do more marks help a single camera?

Suppose we keep just one height per mark.
Use the last peak above or at the level, or
the first below. Even with perfect readings,
[any fixed finite set of distinct marks](experiments/509-singletons/)
between launch and half a lap can be fooled.
The starting counts can be arbitrarily large.

For example, with the golden mark and its
reflection, adding 17,711 turns advances each
phase by almost a whole number of swings.
Small changes to the starting ripple can hide
the remainder at both marks. At 53,316,291,173
turns and 53,316,308,884 turns the retained
heights can agree exactly. Only the first
count is Fibonacci. The argument allows
different launch ripples on the two rings.
It concerns the selected heights. The full
movies may be easy to distinguish.

Now [keep one more peak](experiments/508-reflect/).
Take both heights around the first mark and
the first low height at the later mark.
The initial pair leaves at most two neighboring
counts. Adding one turn moves the expected
positions in **opposite directions** at the
two marks, after allowing for whole swings.
A smooth ripple cannot change fast enough
between these marks to hide the turn.

One camera now recovers every starting count
from ten million upward. It must watch roughly
.618n returns instead of .382n. The first pair
still needs accuracy .1/n². For the later
peak .009/n already suffices. Relax that
to .045/n and even the three reports can
agree on different counts. The precise limit
between those allowances is open.

### What if we move the mark itself?

At the [quarter lap](experiments/510-quarter/)
we can try a simpler choice. Set the brightness
mark to exp(−5π/8), about .14037. This is
the brightness predicted by the fading envelope
when each incoming wave has traveled a quarter
of the ring. We need only the brightness scale.
We never have to read the elapsed time.

There is a reason to choose this point.
For a perfectly even launch, an even count
puts a peak center at the reference time.
An odd count puts the reference halfway
between centers. That half swing is the
largest possible separation for two positions
that repeat every swing.

A ripple shifts the peaks. The drop in their
heights can also make the apparent count
round to the wrong integer. So we ask two
questions about each candidate.

1. How much would the ripple need to shift
   the peaks to explain where the mark falls?
2. How fast would the ripple have to change
   there to explain the drop between peaks?

At a quarter lap the two incoming points on
the starting ring are opposite each other.
A ripple that has built up a large shift must
undo it over the other half of the ring. If
the slope is still steep at the join, it needs
room to flatten and reverse. The limits on
bending put a ceiling on the shift possible
at that slope. That ceiling is what lets the
two questions together rule out the wrong count.

In [120 deliberately chosen examples](experiments/510-quarter/tests.csv)
rounding the spacing gave 32 wrong answers.
Choosing the nearer phase among the candidates
missed a different 32. The combined rule got
all 120 right. The proof covers the full family
of smooth ripples in this model. Its original
count floor was ten billion. A [separate
calculation after the tests](experiments/510-quarter/README.md#a-deduction-after-the-tests-for-ten-million-turns)
lowered the floor to **ten million** with
adjusted tolerances.

These two numbers still cost a lot to obtain.
At ten million turns, we watch about five
million swings. We need continuous observation,
the exact mark, exact processing and an
absolute brightness error no larger than
**one part in a quadrillion** on the unit
scale. Doubling the count divides this error
allowance by four.

Can we relax the accuracy as the count grows?
At .14/n², every even count from ten billion
up can share both reported heights with its
next neighbor. This includes 20,365,011,074,
a Fibonacci number. An error allowance that
eventually exceeds .14/n² cannot work for
all large counts with this pair.

### Why two extra turns matter

[Study 514](experiments/514-tolerance/) finds
a tighter limit. The decisive pair consists
of **two odd counts two turns apart**. At
the quarter lap one extra turn moves a peak
by half a swing. Two extra turns move it a
whole swing. A camera with no tally then
sees the same position within the swing.

The drop in height still helps. In the
frequency units of the study, adding two
turns changes the expected reading by .8.
A smooth ripple can push the lower reading
up by .25. A different ripple can push the
higher one down by .25. Their remaining
gap is .3. An error of .15 on each side
can close it.

Both ripples are simple. Each makes two
cycles around the ring. Reversing the sign
switches which way the gap moves. The proof
checks that both individual heights can be
made to agree. It also checks the harder
part of a guarantee, ruling out every other
pair of counts at smaller errors.

Write the allowed absolute brightness error
as **e/n²**. The limiting coefficient is

    e* = (5/2)² exp(−5π/8) · 3π/80 ≈ .10335367808.

* For any fixed e below e*, the count can
  be recovered for every sufficiently large n.
* For any fixed e above e*, every sufficiently
  large odd n can give the same reports as n+2.
* The proof leaves equality open. The
  [finite-count bounds](experiments/514-tolerance/tests.csv)
  give separate guarantees on either side.

For example, 1,836,311,903 is Fibonacci.
The next term is 2,971,215,073. With e=.104,
1,836,311,903 and 1,836,311,905 can share
both readings, so these heights alone cannot
always decide Fibonacci membership. With
e=.103, the rule distinguishes all counts
from a billion upward. These figures apply
to the specified smooth launch family,
continuous observation and exact calibration.

### Is the quarter lap unique?

No. With the same two peaks and .1/n²
accuracy, [a whole interval works](experiments/512-window/).
The reference time T sets a brightness
mark exp(−T/2). We can use **any T from
3.895 to 3.948** for counts from ten million
upward. At the quarter lap T is about 3.927.

At T=3.895 the incoming waves have traveled
about 89.267° around the ring. The camera
waits for about .495927n returns. At ten
million turns this saves about 40,700 swings
compared with the quarter lap. The mark
is also about 1.6% brighter.

We tried to go earlier still, to T=3.80.
[Two launches can then give the same reports](experiments/513-mimic/).
One has exactly one more turn. That defeats
every rule restricted to the two saved heights.
The construction works for every fixed angle
above zero through 88.59° and from 90.93°
through 103°. The proof needs very large
counts, at least 2.5 × 10²³ near 90°.
It gives no such failure at ten million.

At exactly 90° the two possible ways to
go halfway around a phase cycle have equal
length. Moving the mark makes one shorter,
so a ripple can more easily hide one turn.
Moving it earlier also makes the peaks
brighter, so the same absolute error does
less damage. These effects compete.

### Can an earlier mark be better?

Yes, even in the example with two odd counts.
At the original 90° mark and e=.104, we can
hide the difference between 1,836,311,903
and 1,836,311,905 turns. Move the marker to
[89.6484375°](experiments/517-detune/).
Now the same error allowance permits recovery
of **every count from a billion upward**.
We save about 3.59 million returns in this
example because we finish n/512 swings earlier,
up to a few returns near the marks.

The earlier peaks are a little brighter. Their
positions still suffice to distinguish adjacent
counts when combined with the spacing. For
counts two apart the phase is no longer
identical. But a different pair of smooth
ripples can cancel that small difference
while keeping the largest slopes allowed
at the mark. The new limiting coefficient
is about .10414944, a gain of about .77%.
This argument gives no reason to expect
the gain to continue at much earlier marks.

[Study 518](experiments/518-band/) shows what
controls that gain. For every fixed mark
from 89.568° through 90.432°, the limiting
coefficient on 1/n² is the brightness of
the mark multiplied by **15π/64**. The
exact threshold for a particular finite
count can differ.

Even when a marker angle is an irrational
fraction of a lap, whole multiples can come
arbitrarily close to repeating a phase.
The proof adjusts both predicted peak heights
to account for the small remaining difference.
It only needs indistinguishable pairs at
arbitrarily large counts to rule out a
guarantee for all sufficiently large counts.

### Can we gain more by waiting?

Yes. [Study 515](experiments/515-stride/)
changes **which two peaks we keep**. Return
to the quarter-lap mark and follow the peaks
from launch. There is still no need to
count the swings on the way to the mark.

1. After the first peak below the mark, save
   the height of the very next peak.
2. Use that height to set a countdown. The
   closer it is to the mark, the longer the
   countdown. Save the height when it ends.
3. From those two numbers, reconstruct the
   countdown and check the spacing and phase.

Why skip the first low peak? It might be
arbitrarily close to the mark. By the next
peak the drop represents roughly one to
two full swings. That gives a reliable scale
for the countdown even before we know n.

The general fading makes a large drop easier
to measure than a tiny one. We gain precision
because the two small reading errors now
affect a change accumulated over many swings.
Wait too long and the speed of the ripple
could change substantially. The proof limits
how far it can change over each permitted gap.

Here are [two constructed runs](experiments/515-stride/tests.csv)
on an evenly wound ring. The starting count
was ten million in both. We used the rule
whose countdown grows like the square root
of the count.

| First saved height, rounded | Extra returns counted | Recovered count |
| ---: | ---: | ---: |
| .14036681242178 | 39,994 | 10,000,000 |
| .14036681247870 | 40,005 | 10,000,000 |

The detector and reader must use **the same
stored height**. The displayed values are
rounded here. A small change before storage
can move the countdown by several swings and
both calculations still agree. Changing the
value after the observation can cause trouble.
In the [boundary tests](experiments/515-stride/controls.csv),
replacing the countdown by one more made
the spacing estimate miss by at least 250.

At ten million turns, the original allowance
of .1/n² is 10⁻¹⁵. With this countdown we
can allow 1/(n√n), about 3.16 × 10⁻¹¹.
That is about **31,600 times as much error**.
The observation still takes roughly five
million returns to reach the mark. The
temporary counter is extra memory even
though only two heights reach the reader.

### Does keeping every peak help?

[Study 516](experiments/516-block/) tests a
block with equal numbers of peaks before
and after the transition. Take w to be
the number of gaps from the first peak in
the block to the last. A pair has w=1.
A block of 100 peaks has w=99.

Keep w fixed, or let it grow more slowly
than n so that w/n tends to zero. Compare
counts with the same block size. The
limiting error allowance is about

    .10335367808 × w/n².

That is the same coefficient per gap we
found at the quarter lap. The endpoints
tell us the average speed. For the finite
bounds we also use a peak near the mark
to estimate the phase. As w/n tends to
zero, the first endpoint alone gives a
good enough phase estimate. This assumes
the detector still selects the same block.

Above the limiting coefficient, counts
two apart can give identical reports for
**every height in the block**.
Collecting the intermediate heights cannot
improve that limiting guarantee against
the allowed worst-case errors.

For the square-root countdown in 515 the
limiting error is about 1.30733/(n√n).
The proof leaves exact equality open. At
20,365,011,074 turns and two more, the
[constructed example](experiments/516-block/controls.csv)
needs at most 1.318/(n√n). Both waves
can give the same second low peak, the
same countdown of 1,805,104 returns and
the very same final reading. The first
count is Fibonacci. The other is outside
the sequence.

### Can the camera tell if it missed a peak?

**Yes, with one extra reading during the
countdown.** Keep the same brightness
mark, smooth starting waves, continuous
observation and sensor error of at most
1/(n√n). The count n is at least ten million.
The camera still has to find the correct
second low peak. From there a missed count
makes it wait one extra return. A double
count makes it stop one return early.
All saved peaks have to be real.

First try the two outer readings alone.
[Study 520](experiments/520-slip/) gives
two launches with **exactly the same peak
heights**, even with a perfect sensor.

| Starting turns | Programmed wait | Actual wait | What happened |
| ---: | ---: | ---: | --- |
| 10,000,000 | 56,523 | 56,523 | Counted correctly |
| 10,000,176 | 56,523 | 56,524 | Missed one |

Why 176? The faster wave fits one more
return into about the same time. The
expected difference in turn count is
roughly 10,000,000 divided by 56,523,
or 176.92. An even difference preserves
the quarter-lap phase. The nearest even
number is 176. Small starting ripples can
cancel the remaining difference in both
heights.

The proof also runs the other way. If
we already know the count lies in an
interval whose endpoints differ by at
most 175, the two heights suffice even
with the allowed sensor errors. This
works across the whole range. It also
works without a prior interval if the
wave starts evenly wound and we measure
the heights exactly.

### Why a third of the way works

[Study 519](experiments/519-split/) keeps
the first and last heights and adds one
at a third of the planned wait, rounded
down. It compares the fading before that
point with the fading across the entire
wait. Taking logarithms makes steady
exponential fading look like a straight
line.

Imagine the counter is set to 60,000.
We plan to save the middle reading after
20,000. If we miss a count in the first
stretch, the actual waits from the start
to the two readings become 20,001 and
60,001. At a steady rate, a third of
60,001 is 20,000⅓. The middle reading
comes about two thirds of a return late.
A miss in the second stretch leaves
the middle reading at 20,000, about
one third of a return early.

Double counting reverses the signs.
The five cases, including no error,
have five distinct shifts. The measured
shift stays within .0013 of the
corresponding value, even with a smooth
ripple and the allowed sensor errors.
All 400 [test triples](experiments/519-split/tests.csv)
recovered the count, direction of any
error and affected stretch. They cannot
tell us where inside that stretch it
happened.

At **halfway**, a miss in the second
stretch can look just like a double
count in the first. [Study 521](experiments/521-alias/)
gives two different starting counts with
the same three reported heights within
the sensor allowance. If we know errors
can only be misses, halfway works too.

The fraction depends on what can go
wrong. For one possible mistake in
**each** stretch, a third can fail and
a quarter works. For two mistakes in
total, even if both happen in the same
stretch, a fifth works. These rules
recover the net change in each wait.
A miss and a double count in the same
stretch can cancel.

### How much of the middle reading must we keep?

For one possible counting error and the
one-third split, [study 524](experiments/524-label/)
lets the camera discard the middle height
as soon as it calculates a short label.
It still keeps the first and last heights.

* **Two extra bits** recover the starting
  number.
* **Three extra bits** also identify the
  affected stretch and direction.

The camera uses the first two heights to
mark a position on a repeating scale. Once
the last height arrives, we can predict
where the middle reading would have landed
with a correct counter. Comparing the two
positions reveals the correction.

Why do we need at least this many bits?
[Three possible counts](experiments/524-label/controls.csv)
can give exactly the same two outer
heights, even with perfect measurements.
They are 10,122,860, 10,123,038 and
10,123,216. A single bit can distinguish
only two answers. For the two outer counts
the mistake can occur in either stretch,
so there are five possible full answers.
Two bits can distinguish only four.

These are minimum whole numbers of bits
for a fixed-length label sent with the
two unchanged heights. The camera still
needs a counter and precise arithmetic
to form the label.

In fact, if the label depends only on
the first and middle readings and fixed
settings, the smallest lists contain
**four** labels for the count or **six**
for the full answer. The [additional proof](experiments/524-label/README.md#a-deduction-after-the-tests-about-alphabet-size)
uses a chain of overlapping middle
readings. A camera that has to choose
its label before seeing the last peak
must allow for all those possibilities.

### Can three heights correct many mistakes?

Yes. [Study 522](experiments/522-many/)
moves the middle reading much earlier.
For a planned wait of m returns, take
the first stretch to be the whole part
of √m. Keep the middle height in full.

Here is the first [test case](experiments/522-many/tests.csv)
at ten million turns. The counter missed
72 peaks in **each** stretch.

| Stretch | Planned | Actually elapsed | Estimated from fading |
| --- | ---: | ---: | ---: |
| First | 199 | 271 | 270.50953 |
| Second | 39,795 | 39,867 | 39,867.15296 |

The long stretch gives a good scale.
Being off by 72 out of nearly 40,000
makes only a small relative error.
Apply that scale to the short stretch.
The estimate is just close enough to
round to 271. Now we know the short
stretch exactly. Use it to measure the
long stretch and round again. With both
waits known, the outer heights give the
starting number as before.

This works for every allowed starting
wave from ten million turns upward with
up to **72 net errors in either direction
per stretch**. The guarantee grows with
the programmed wait. The proof gives
at least the integer part of .362√m.
The limiting coefficient for this split
is (√3−1)/2, about .366025. It comes
from setting the worst error before
the first rounding equal to half a
return. [Matching examples](experiments/522-many/README.md#two-pairs-sharing-a-ratio)
show that even a different way to
use those heights cannot guarantee
recovery at that coefficient.

### Is 72 the actual limit?

For this particular split, **72 is the
largest fixed allowance that works for
every count from ten million upward**.
Larger counts can tolerate more mistakes.
[Study 526](experiments/526-boundary/) shows
why we cannot promise 73 across the
whole range.

The camera asks for 200 returns and
then 39,868. Here are two possible
explanations of the same three reported
heights. Positive errors mean extra
returns elapsed.

| Starting turns | Actual first wait | Actual second wait | Net errors |
| ---: | ---: | ---: | --- |
| 10,000,396 | 272 | 39,795 | +72 and −73 |
| 10,037,086 | 273 | 39,941 | +73 and +73 |

The second wave fits one more return
into the short stretch and 146 more
into the long one. The two ratios are
close enough that a small ripple and
the allowed sensor errors can hide
the difference. Even the first height
can be identical, so the camera sets
the same wait on both waves.

Our original prediction failed. We
made an arithmetic error when choosing
the two counts. The final peaks were
too far apart. The [table](experiments/526-boundary/tests.csv)
keeps those three failures first, then
the three examples for the corrected
pair.

### Could we choose a better time for the middle reading?

For very large counts, yes. In [a deduction
after the tests](experiments/522-many/README.md#a-deduction-after-the-tests-for-an-earlier-reading),
we shortened the first stretch to the
whole part of √m/2. Choose any fixed
positive multiplier c below 1/2. The
same two rounding steps then correct up
to c√m net errors per stretch once m is
large enough. We have no guarantee of
72 at ten million turns for this shorter
first stretch.

Suppose the actual waits are in the
ratio 2 to 3. Making them 4 and 6, or
6 and 9, gives the same ratio. The
same idea works with much larger waits
and smaller relative changes. One wave
can run faster and fit more returns
into both stretches. If the proportions
match, the extra returns can disappear
from the measurement.

[Study 523](experiments/523-ceiling/)
finds two proportional pairs of waits
near **any** choice of split. It also
proves there are smooth ripples that
make all three true peak heights equal
on the two waves. No sensor error is
needed. For every square m from one
million upward, the construction needs
at most √m−1 net errors on each stretch.

Allowing the full sensor error gives
[a tighter bound](experiments/523-ceiling/README.md#a-deduction-after-the-tests-about-the-best-split).
Every fixed multiplier above 1/2 can fail
at arbitrarily large counts. This assumes
the total planned wait still follows 515
and the split depends only on the first
height and known settings.

**Exactly 1/2 is possible too.** The
[last step of the proof](experiments/525-golden/README.md#a-deduction-after-the-tests-at-the-optimal-split)
shifts the middle reading a little later
to avoid two nearly identical ratios.
The bound requires a planned wait of at
least 4 × 10²⁴ returns. That is enough
to settle the mathematical limit. It
gives no improvement at ten million turns.

### Why do Fibonacci numbers show up again?

[Study 525](experiments/525-golden/) puts
the middle reading at the golden angle
fraction of the wait, about .381966011.
The experiment uses that fraction in
the counter. We chose it in advance.

A ratio of two Fibonacci numbers can
be extremely close. For instance,

    987 / 2584 ≈ .381965944.

Here 2584 is 987 + 1597. All three
are Fibonacci numbers. In the first
[matching example](experiments/525-golden/controls.csv)
the actual waits on one wave are
1,762,288 groups of 987 returns in the
first stretch and just as many groups
of 1597 in the second. The other wave
fits one extra group into each stretch.
Both have the same ratio. We can make
all three peak heights exactly equal
with suitable starting ripples.

Why does this set a limit? A better
fraction needs a larger group. Adding
a group then costs more counting errors.
A smaller group fits the chosen fraction
less closely. Over many returns that
difference adds up. Balancing the two
costs puts the limit near the cube
root of the planned wait m.

For this split, the limiting error
allowance per stretch is about
.552032 times the cube root of m.
Every fixed smaller coefficient works
for all sufficiently large counts.
At the exact limiting coefficient, the
Fibonacci construction gives ambiguous
cases at arbitrarily large counts.

The golden fraction tolerates a growing
number of errors. At a planned wait of
40,000 the finite proof guarantees eight
per stretch. The earlier reading after
200 returns in 522 guarantees 72. The
Fibonacci connection explains a limit
of an observation rule we chose. It
does not show that waves prefer to start
with Fibonacci numbers.

## Which peak did the camera save?

Suppose the wave started with ten million
turns. The camera saved peak 5,000,002
and another one 60,000 returns later.
Just those two heights identify both ten
million and the exact peak the camera saved.
Did the camera start counting too early?

Here are [two possible histories](experiments/527-anchor/controls.csv).
We told the camera to save the third
peak below a brightness mark.

| First peak below the mark | Target peak | Saved peak | What happened |
| ---: | ---: | ---: | --- |
| 5,000,000 | 5,000,002 | 5,000,002 | On target |
| 5,000,001 | 5,000,003 | 5,000,002 | One peak early |

Peak 5,000,000 sits so close to the mark
that the allowed noise can move it across.
Everything the camera sees afterward can
be identical. One extra bit settles it.
The camera compares how far the first low
peak and the saved peak fell below the mark,
then keeps only the yes or no answer.

Why aim for the third low? If we aim for
the second and start one early, the first
height can be almost on the mark. The
camera takes a small drop as a reason to
wait longer. In the first example the old
rule would ask for 320 trillion returns
if applied to the first low. The wave
gets too faint long before then.

[Study 527](experiments/527-anchor/) gives
the new timing rule. It handles a genuine
peak one early or late for every count
from ten million up under the same smooth
launch and noise bounds as [515](experiments/515-stride/).
The countdown after that peak must be
accurate. At odd counts the mark falls
far enough between peaks to tell which
one was first below it even without the bit.

### What if we start anywhere near the mark?

[Use the next peak briefly](experiments/531-pilot/).
Its drop gives a rough estimate of how
fast the wave is oscillating. Choose a wait
from a list, keep one bit saying whether
its position in the list is odd or even,
then discard the temporary height. The
two remaining heights and the bit tell us
the starting count and the first saved
peak's index. At ten million turns the
allowed window contains over 176,000 peaks.

Why keep the bit? Compare 11,808,000 turns
with 13,248,000. The first camera counts
61,500 returns. The second counts 69,000.
In each case the starting count is exactly
192 times the wait. Both waves can fade
by exactly the same amount from the same
starting brightness. The waits sit next
to each other in the list. Their bits
differ.

Could a finer list remove the need for the
bit? [A later proof](experiments/531-pilot/README.md#post-test-result-for-any-nondecreasing-square-root-timer)
shows why the difficulty persists. Estimate
the count from two successive peaks. Choose
a wait that never decreases as this estimate
rises and stays within fixed positive multiples
of its square root. Discard the second peak.
Every such rule can give identical saved
heights at different counts, even with
no starting ripple.

The key is the fraction of the starting
count that the camera waits. If the wait
jumps by a lot, that fraction can repeat
exactly. With small jumps, sensor error
lets nearby counts use the same estimate.
We can then match the fractions closely
enough for noise to hide the difference.
This holds even if the wait changes only
one return at a time.

What if we let the wait jump backward?
[A second proof](experiments/531-pilot/README.md#post-test-result-without-monotonicity)
allows that too if we include smooth
starting ripples. The range of possible
counts grows faster than the range of
fractions the camera can distinguish.
Two different waits must overlap in what
they can show. A small ripple can make
up for rounding the counts to whole numbers.

In [one check](experiments/531-pilot/README.md#swap-every-adjacent-pair-of-waits)
we swapped every adjacent pair of waits.
At 100,007,300 and 100,020,300 turns,
opposite ripples let the two records agree.
Removing the ripples at the same waits
put the final heights over nine noise
allowances apart. One bit suffices with
the rule in 531.

Could the camera replace the bit by
watching more peaks and throwing those
readings away? For [a range of waits that
includes ours](experiments/531-pilot/README.md#a-concrete-limit-for-the-first-part-of-the-wait),
it can even use every peak through the
first **4% of the eventual wait** to
choose when to finish. The first and
last heights alone can still agree at
different counts. This assumes the choice
uses just those peaks and their local
positions. The argument gives a limit
for large counts. Below we [let the camera
watch for as long as it wants](#could-we-just-wait-until-the-wave-lights-up-again).

### What if a reading is completely wrong?

A camera can still recover the starting
count if one of [four saved heights](experiments/529-false/)
gets replaced by any number. The first
wait depends on the first height. The
second wait is 3,000 returns longer, the
third another 3,000 longer. The change
in spacing means that even if the first
height is lost, the later heights give
clues to the original wait.

Every pair of unaltered heights gives
the same count and wait. Look for three
positions that agree in all three pairings.
Another group of three would have to
share a pair with the first group, so
it cannot give a different answer.

With the same first height, three reports
can fail. Take two launches with identical
first heights. Use the second height from
one launch and the third from the other.
Each launch needs only one replacement
to produce that same record.

What if a false height sets the timer
itself? The old rule can then fail even
with four heights. A [different camera](experiments/532-trigger/)
waits for two consecutive low peaks.
It looks at three more peaks eight, nine
and ten returns later, and chooses the
middle of the three brightness values.
This can still be the false one. The
two genuine values keep it in range.

The camera uses this middle value to
choose its first wait, then increases
each wait by 3,000 as before. If the
false reading set the timer, the other
three saved heights are genuine. Their
spacing gives an independent check
on the timer. All 360 constructed cases
recovered the wait and the count.

Both versions work from a hundred million
turns upward with the stated noise bound.
Four is the number of heights sent to the
reader. The camera sees many more. The
second version allows a single replacement
at any point after a peak was detected.
It still needs the right sequence of
swings. Inserting a whole extra swing
or losing one is a different fault.

### Can the camera trust its brightness scale?

Imagine multiplying every brightness
by the same number. The ratio of two
heights stays the same. But one height
compared to a fixed mark can move across
it. The reader loses a clue about which
part of a swing the mark cuts through.

[Study 528](experiments/528-gain/) tests
this effect using the two heights from
515, with noise added after multiplication.
A log gain error of at most .060/n works
from ten million turns upward. At ten
billion the guarantee rises to .075/n.
At .095/n the Fibonacci number
1,548,008,755,920 and the next whole number
can share both readings. The two launches
have different starting ripples, gains and
noise. This works for every even starting
count from a trillion upward paired with
its next neighbor. The Fibonacci examples
are checks on the measurement method.
The exact threshold remains open.

The camera can also remember the brightness
at launch and the darkest point of the
first dip. [Study 530](experiments/530-affine/)
uses those two references to subtract a
fixed offset and divide out the gain.
Only two normalized peak heights need
to leave the camera. Here both the signal
and the bounded noise get multiplied by
the gain. The arithmetic is exact, even
when the offset dwarfs the signal.

There is a catch. How can a camera with
no clock know it has seen a full dip?
It needs a rough scale for the gain. If
the possible gains span too wide a range,
noise at a high gain can imitate the entire
low-gain recording while the wave has
barely started to move. The imitation can
last until the camera decides to stop.

Here the first rebound after launch sets
the scale. The camera has to recognize a
rise too big to come from noise alone.
At ten million turns, the maximum noise
swing is only about 6.32 parts in a hundred
billion before amplification. It takes a
factor of roughly 15.8 billion for that
swing to match a full rebound. The
[sharper bounds](experiments/530-affine/README.md#a-narrower-gap-after-the-tests)
leave less than .01 between the gain
ratios where success is guaranteed and
where recovery can fail.

### What happens when we follow every swing?

The large-count tests above construct
possible readings and check them against
wave bounds. In [study 533](experiments/533-swings/)
we integrated a pure wave from launch,
checking the dim and bright parts of
each swing. We let the error alternate in
sign between peaks. We removed the reader's
ten-million-turn cutoff for this test.

At 121,393 turns, a Fibonacci number, we
saw 71,178 detectable returns. In one
trial the camera kept peak 60,698 and
waited another 7,620 returns. It reached
peak 68,318 with light to spare. Both
121,393 and its neighbor 121,394 gave the
right count, peak position and selection
error in every trial.

At 10,000 turns one trial started its
wait at peak 5,001 and needed 2,708 more.
Only 862 detectable peaks remained. All
twelve trials at 10,000 and 10,001 turns
ran out. The wait grows roughly like the
square root of the count. The number of
peaks left grows roughly in proportion to
the count itself. That favors larger counts.

The two numerical methods agreed on the
decisions. [Study 536](experiments/536-visibility/)
then asked how far we can lower the
guarantee for seeing the last peak.

At 97,152 turns a camera can save peak
48,577 and need another 8,388 returns.
It needs peak 56,965. The last visible
one is 56,964. Four counts higher the
same trial lands exactly on the last
visible peak.

For pure waves, 97,152 is the last count
that can run out under the allowed noise.
Among odd counts the last is 64,719.
An even count can put a peak almost
exactly on the mark. The next peak is
then just one spacing below it. With
odd counts the nearest peak is about
half a spacing away and the next one
is about one and a half spacings below.
The larger drop calls for a shorter wait.

This settles visibility for the pure
wave. It leaves open the lowest count
for guaranteed decoding.

## Can the choice of peak carry information?

Imagine the camera knows the answer.
It has to tell us that answer using two
genuine brightness readings. We supply
the first peak near the mark and the
camera chooses the last. It can look at
all the possibilities before deciding.
We get no clock, no index and no note
of how many returns it waited.

**With small changes in wave speed this
can work.** [Study 534](experiments/534-timing/)
lets the camera first run the one-bit
method inside its own memory. It then
uses the count to choose a longer wait.
For each wait there is a range of starting
counts that could have chosen it. The
ranges are arranged so that even if two
waits look plausible, only one can give
a count close enough to a whole number.
The proof restricts the change in phase
slope during the wait. It uses about 200
times the square root of the count in
local returns.

**Allow the full range of ripples and
there is a limit.** [Study 535](experiments/535-limits/)
shows that if the wait is between 16 and
20 times the square root of the count,
no choice works for every launch. The
problem already arises between ten and
thirty million turns.

Why? A ripple can make a ten-million-turn
wave appear a fraction of a turn faster
or slower. The allowed noise widens this
range. An entire train of peak heights
can fit that apparent count. The last
brightness records the fraction of the
apparent count that the camera waited.

On a logarithmic scale, choosing a fixed
wait slides a whole interval of possible
readings without shrinking it. Even if
the camera switches waits within each
interval, [there is too little space](experiments/535-limits/README.md#why-the-bands-cannot-fit)
for all the answers. At least two true
counts have to share a report.

### Let the camera choose the first peak too

[Study 537](experiments/537-choice/) keeps the
original wait schedule from 531. Starting
at any eligible peak near the mark, take
three heights in succession. After the
chosen wait take the three corresponding
heights. The camera now has three pairs.
It sends **one** of them, in order and
unchanged.

Both camera and reader can compute a bit
from a pair of heights. The computation
uses the drop from the mark and the amount
of fading between the two heights. As we
move one peak forward, the value before
rounding increases by more than .64 and
less than .92. Two steps must cross a whole
number and neither step can skip one.
So the three values rounded down always
include both an even and an odd number.

The camera picks a pair whose bit tells us
which group of waits it used. We can then
read the count in the same way as in 531.

Take the two records that previously looked
identical, at 11,808,000 and 13,248,000
turns. The first two pairs on **each** wave
give bit zero. The third gives bit one.
One camera takes the first pair. The other
takes the third. Now the reader can tell
them apart.

This works from ten million turns under the
original smoothness and error bounds. The
allowed starting window is slightly narrower
to fit the two extra peaks. The reader
also learns the position of the **sent**
peak. The original position before the
camera chose its pair need not be known.

### What if we round the heights before sending them?

Take those same two waves. Raise the
first reading at the higher count by
just 10⁻¹⁸, within the allowed error.
This moves the label just across the line
from zero to −1. Both cameras now choose
the first pair. Round both reports to
16 decimal places and they are identical.

[Study 542](experiments/542-rounding/) adds
one precaution. Keep the number used to
choose the bit at least .03 away from
every whole number. The steps are small
enough to find a safe pair and the
delivery error moves the number by less
than .02. The camera changed 7 of its 200
choices. All 1,000 deliveries worked.

The guarantee depends on measurement and
delivery sharing the original error
allowance. As the count grows, the
allowance shrinks. No fixed number of
decimal places will always do.

### Two starts are enough with a different wait

Try starting at peak A or the very next
peak B. [Study 539](experiments/539-adjacent/)
uses a list of waits where each is three
times the previous one. The method needs
a longer countdown. It uses four heights
at the camera and still sends only two.

Why three? With either start the reader
can sometimes see two plausible counts.
One assumes a wait three times as long
as the other. To explain the same fading,
it puts about three times as many swings
in the same amount of time.

The reader uses a tie rule. If both
explanations fit, take the longer wait
when its proposed starting peak has an
even index. Take the shorter wait when
that index is odd.

What happens when we switch from A to B?
If the longer wait is right, the index
goes up by one. If the shorter wait is
right and both explanations still fit,
the proposed index for the longer wait
goes up by **three**. Either way the
odd-or-even answer changes. So one of
the two pairs will make the reader pick
the right wait. If only one explanation
fits a pair, that pair already works.

The camera can run the reader itself.
It knows how long it waited. It sends
the first pair that gives the correct
wait. It need never tell us which start
it chose.

This uses exact arithmetic on the same
stored heights and an accurate counter.
In [3,600 extra checks](experiments/539-adjacent/README.md#extra-checks-near-the-wait-thresholds)
near changes in the wait, the second
pair was needed 1,240 times. Every
selected pair worked.

We can [also protect the two-start rule
against delivery errors](experiments/539-adjacent/README.md#choose-a-pair-that-survives-every-allowed-delivery).
The camera needs to know how much of the
error budget is reserved for delivery.
It checks which pair will work for every
allowed change to the two heights. At
most [11 competing explanations](experiments/539-adjacent/README.md#at-most-11-systems-per-rectangle)
need checking for each pair, regardless
of the count. This extension follows from
the proof. The 3,600 checks used unchanged
reports.

### Could we just wait until the wave lights up again?

Return to the case where someone else
specifies the first peak. Give the camera
every later visible peak to choose from.
[Study 538](experiments/538-horizon/) first
considered all peaks through time 16.

Imagine assigning every possible final
brightness to a starting count, with
the first height fixed at the mark.
Each peak can move within a small interval
because of noise. At least one of those
intervals must give the right answer
throughout. Otherwise we could pick a
wrong answer inside every interval at once.
Even a camera that knew the count and
saw every measurement would have no
correct pair to send.

As we vary the starting ripple, those
intervals move. There is too little room
to keep the answers for all the counts
separate. The argument works above any
lower limit on the counts.

What if a dim wave later gets brighter?
Some slow patterns can grow while the fast
oscillations fade. [Study 540](experiments/540-tail/)
found a family of waves for which three
very small corrections to the starting
angle suppress that growth. The corrections
are small enough for the allowed noise to
hide their effects on all the early readings.
By time 4.7 the entire ring is below the
camera's brightness threshold and stays
there forever.

This removes the time limit from the
counterexample. A rule that works for all
permitted waves must also work for this
family. The proof requires sufficiently
large even counts. It gives no explicit
minimum count or recipe for how precisely
to set the three corrections. Whether
the same wave without the corrections
ever brightens again remains open.

### Does a fast oscillation matter after averaging?

A small change in the starting angle
creates a slow pattern and a fast one
together. It is tempting to ignore the
fast one because it averages to zero.
But it interacts with the original wave.
The product can change slowly even when
both factors change very quickly.

[Study 541](experiments/541-response/) checked
this part of the argument on a pure wave.
With 4,096 turns, one slow response at
time 6 was −.280301. Remove the fast
component at launch and it became −.335089.
The two predictions were −.280272 and
−.335092 respectively.

For the original change in angle, the
largest error across three slow patterns
and two times fell from .004713 at 64
turns to .000074 at 4,096 turns. These
tests check one prediction at finite
times. The argument about staying dark
forever still rests on the proof.

## Can the camera commit before the distant peaks arrive?

**Yes.** In [543](experiments/543-causal/)
the camera keeps two neighboring starting
heights. It counts the returns and checks
one more height 99% of the way through
the wait. It then **commits** to one
start, discards the other and waits for
only the matching endpoint. It can send
the chosen start immediately.

Why can that work? The extra reading,
called a pilot, gives an estimate of how
quickly the wave is oscillating. We can
bound how much that estimate can change
before the final reading, even if the
sensor error suddenly changes sign.

* If a shorter wait might also fit the
  final pair, the pilot already tells us
  which starting peak has an even index.
  That peak wins the reader's tie rule.
* Otherwise a longer wait might fit. Ask
  whether that wrong explanation could
  win from the first peak. If there is
  any danger, choose the second peak.
  The change of parity protects it over
  the whole remaining error range.

We kept the full smooth-wave assumptions
of 539 and the same list of possible
waits. We changed where the camera switches
waits and one cutoff at the reader. That
can **triple the wait** for a given input.
The last reading still arrives by time
4.5. The guarantee starts at ten million
turns and assumes an accurate counter.
Two peak heights reach the reader. Four
heights enter the procedure. At most three
are held together, excluding arithmetic
workspace. The proof uses exact arithmetic
on the noisy heights.

All 400 tested pilot histories worked for
both continuations we tried. In 416 of
those 800 reports the reader had two
plausible explanations before using the
tie rule.

### Is a pilot really necessary?

For the wait rules in 539 and 543,
**some observation span is essential**.
In [548](experiments/548-pilot/) we let
the camera store every early reading
and use any decision algorithm. We
also let the reader change its rule.

Take counts near 99,495,000 and counts
one third as large. The camera gets the
first peak and every peak through the
33rd return from it. That can still
leave two different counts with exactly
the same pair at the reader.

The obstacle is easier to see as a
coloring problem. Mark a possible first
height red if a high count could choose
it. Mark it blue if a low count could
choose it. We build examples where the
later heights could agree exactly, so
no height may get both colors.

Now arrange four heights at the corners
of a rectangle. Each row represents two
starting choices for a high count. It
needs a red corner. Each column gives
two choices for a low count. It needs
a blue corner. There is only room for
a checkerboard. Every step must flip
the color.

But two carefully chosen sequences of
steps reach the **same height**. One
takes 552,749 steps, the other 184,250.
One must change the starting color
and the other must keep it. There is no
consistent assignment.

This scales to arbitrarily large counts.
Under these rules a guarantee requires
a span growing at least like the square
root of the count in the worst case.
543 gives that growth with a much larger
constant. The gap between the two bounds
is substantial. We have no conclusion
here about other wait policies, access to
earlier peaks or a clock giving exact
timestamps.

There is related work on [recovering
signals from event times](https://arxiv.org/abs/1108.3149).
Our camera has only local return counts
and heights. Losing timestamps changes
which reconstruction arguments apply.

### Can an oscillator make the choice?

[550](experiments/550-latch/) gives a second
copy of the wave equation two opposing
pushes. Each push comes from one measured
height. The first push continues to affect
the motion when the second arrives. The
oscillator compares them without being
handed the result of the comparison.

It can decide **which of two tests to use**
in 543. Read a weighted sum of position
and velocity and the sign is ready by the
deadline. Wait for the position alone to
settle and the answer comes too late.
In all 180 trials the position was still
negative at the deadline, even when the
decision had to be positive.

The oscillator needs a calibrated time
scale. In the eight trials that sped up
or slowed down the interval between
pushes, every required decision failed.
Other components still have to detect the
peaks, count returns, prepare the pushes
and use the chosen test. This is a model
of one part of a camera. We built no
hardware. For a different approach to
[storing and computing with oscillator
phase](https://arxiv.org/abs/1410.5016),
see Roychowdhury.

### How much memory does that take?

A few heights can still cost many bits.
[554](experiments/554-precision/) uses
integer arithmetic for the 99% rule.
For a known ceiling N on the count,
ceil(1.5 log₂ N)+11 fractional bits per
height suffice. At N=2³² that is **59
bits per height**. A counter, working
registers and the shared scale cost extra.
This preserves the continuous sensor's
full error allowance.

Try 36 bits at that ceiling. The counts
3,221,225,472, 3,221,225,474 and
3,221,225,476 can all give the same
four rounded readings at one wait.
Whichever start the camera picks, there
are only two possible reports for three
counts. At least two counts must collide.

A counting proof in 554 allows **any**
selector and decoder, even giving the
camera the true count. For the specified
list of waits up to the ceiling, the two
starts and uniform rounding of the two
reported heights, it still needs at least
1.5 log₂ N minus a constant in fractional
bits per height. The proof does not rule
out coding the message differently.

### What changes with ordinary camera frames?

[558](experiments/558-frames/) replaces
continuous peak measurement with a stream
of samples. Across four simulated streams
with 768,768,000 frames in total, the
largest sample missed the accuracy goal
at **all 16** peaks used by the camera.
Fitting a curve through nearby frames
recovered all four counts and starting
indices. Each peak used up to 23 frames.
All four cases chose the first start.
Study 554 also tests the second choice.

This result has narrower assumptions.
We used a pure wave, a known band of
counts, one tenth of the brightness
error budget and an accurate clock
starting at launch. The simulated input
uses a wave approximation with a bound
on its error. We did not integrate the
wave equation for hundreds of millions
of frames.

**The clock itself supplies information.**
With this timing and a total count of
dark swings from launch, at most two
consecutive counts remain possible at
the end of the stream. A single frame
at nominal time πR/2 distinguishes
even from odd. This simpler comparison
also worked in all four examples. It
uses history and absolute timing that
the original two-height reader lacks.

### Can we move the decision earlier?

**Halfway works.** [562](experiments/562-early/)
keeps the same wait and noise allowance
as 543. It needs just the two starting
heights and one peak at the midpoint
to make the commitment. For a wait of
663,300 returns it decides at 331,650.
The reader still gets only two heights.

The key is to estimate the gap to the
finish in a way that works for **either**
start. In the coordinates used by the
reader, extrapolate from the middle.
Use both starting readings and correct
for their one-step separation. When we
compare the forecast with either actual
gap, the error from one starting reading
cancels. There is no need to guess the
sign of the future noise.

The reader also uses which way a ripple
can change the phase and spacing together.
In an ambiguous case it now checks whether
the larger explanation's **index plus
count** is even. That gives a stronger
separation between neighboring counts.
The two tests and the tie rule work
together. This proof uses exact arithmetic
on the measured heights. The finite-bit
and frame studies above use the 99% rule.

The decision worked in 2,560 planned
reports, including 1,590 in which the
reader had two possibilities before
applying its tie rule. A further 8,640
reports near boundaries also passed.
The earlier rule, simply run at halfway,
also survived those additional trials.
We have no proof that the changes are
necessary. The bound from 548 still
leaves open how early we can decide.

## What if the arrows turn unevenly?

The odd-or-even shortcut can fail. In [one worked example](experiments/294-opposite/)
opposite arrows differ by just 60°, yet the count is odd. A
second comparison a quarter lap further on gives enough
information to follow the change in angle and get the right answer.

We need a limit on how unevenly the arrows can turn. Measure how
much the local rate differs from the average, square that difference
at each place, average around the ring and take the square root.
Call this number B. One exact opposite pair guarantees parity
when B is below 0.5. Two equally spaced pairs raise the limit to
about 0.707. Overlaying the whole ring with a half-lap copy and
measuring the average brightness raises it to about 0.844.
Three equally spaced pairs reach about 0.866. Each rule can fail
at its exact boundary.

Another approach sends [a second wave](experiments/301-projections/)
past a row of filters set by the arrows. Each filter passes
along half the change in direction. Three turns give one and
a half turns, so the returning wave points backward. Four
give two, so it points forward. Every step in the original
wave must be less than half a turn. Each filter also costs
some signal. In one test 3,072 slightly misaligned filters
left less than 0.25% of the starting amplitude.

Uneven turning can fool the square test too. With 64
reference waves a [test at one point](experiments/304-spectrum/)
missed one and called two a square. The test inputs were
designed to fool that observer. The arrow stayed within 21°
of its expected direction throughout each scan. At one point,
pieces of different waves can cancel each other out or add up.
Measuring how well the arrows match over time at 64 places,
then averaging the squared strengths, removed that interference
and got both answers right.

## Can two waves tell us they carry the same number?

[Compare two rings](experiments/295-match/) point by point.
At each place draw a unit arrow showing the difference of their
directions. Average these new arrows and measure the length.
For two steady turning rates, equal counts give one. Different
counts give zero because the differences turn through one or
more complete laps.

With uneven rates and B at most 0.45 on **each** ring, the
whole-ring reading still separates equal and unequal counts.
Equal counts give at least 0.6339. Unequal counts give at most
0.5517. At B=0.50 some pairs with opposite answers give the
same length. Measuring just a few points also changes the
problem. A whole extra turn between every two samples can
be invisible.

## Which ring makes more turns?

When both rings turn steadily, the difference arrows turn
forward if the first count is larger and backward if the
second is larger. If we know how far apart the counts
can be, a [weighted sum of comparisons](experiments/332-order/)
gives the order. Neither starting direction matters.

Even two rings turning forward can fool this test.
Take one steady turn and squeeze two extra turns into
an eighth of a lap. Along the rest of the ring the
three-turn wave moves more slowly than a steady two-turn
wave. **All six cameras picked two over three.** We
expected the same failure with the extra turns spread
over a quarter lap. One camera picked two. Five reported
a tie.

There is a [way to fix this](experiments/336-current/)
if we know how quickly the difference arrows can turn.
In that example they turn at a rate of 15 turns per lap
over the first eighth and −1 elsewhere. Square the rates
and average over the ring. We get 29.

For **any** pair with this average at most 29, compare
the difference arrows at points 1/232 of a lap apart.
Measure the sideways component of the second relative
to the first and average around the ring. At this short
spacing it tracks the rate well enough to give the order,
including ties.

Try a detector that flashes +1 or −1 with that sideways
component as its mean. Each comparison starts at a
fresh hidden point chosen uniformly on the ring. To
guarantee 90% accuracy for every allowed pair we need
a budget of at least 859 flashes, even if we can adjust
the spacing and direction of measurement after every
flash.

What changes if we can [aim both ends](experiments/340-aim/)
of each comparison? Split the lap in half, then split
each half again. Keep going until no small piece can
hide a whole turn. Compare the two halves of each piece
with the piece itself. Whenever the two readings add
up to about one turn more than the reading for the
whole piece, put that missing turn back in. Subtract
one for a slip the other way.

At a fixed high target accuracy, the necessary budget
now grows in proportion to the allowed average squared
rate, up to constant factors. With hidden starts it
grows like the square of that limit. For a limit
of 32,768 and a target of 93.75%, **246 million** aimed
flashes suffice to read the full difference. Even
deciding the order with hidden starts needs **more
than 1.49 billion**. These are bounds in the specified
detector model.

## What would a cloud photograph show?

In [two cloud launches](experiments/298-carrier/) the upper
tube has three turns in one case and four in the other.
The lower tube turns the opposite way. The starting brightness
is identical everywhere. The local charge and energy density
also agree. Some energy can go into changing direction as you
walk out from the axis instead of around it.

Measure how much of the current goes **around** the axis at
one bright point in the upper tube. With the distance to the
axis and the local brightness, that tells you the signed count
in this family. Looking down the axis, even the first three
time derivatives of brightness agree in every pixel. The fourth
time derivative of the total brightness separates the two.
That takes time information and a known model of the cloud.

What if the whole pattern [rotates steadily](experiments/357-bright/)?
Suppose brightness is positive off the axis and constant
on every horizontal circle around it. For localized waves
in this model, the phase then has no extra outward twist.
Measure amplitude near the axis and again at twice the
radius. Three turns give a ratio close to eight and four
turns give a ratio close to sixteen. The sign stays hidden.
These readings take the square root of brightness at
each point before averaging over height. In the four-turn
test, an absolute error of 10⁻⁸ could hide both signals.

For a smooth steady cloud we can also use
[one photograph down the axis](experiments/361-disks/).
Total the light in a small centered disk and then
in a disk of twice the radius. Ratios near 4, 16
and 64 indicate zero, one and two turns. With
a known global bound in the wave equation we
can choose the disks small enough to allow 10%
relative error on each reading. In the three-turn
example, even a trillion photons across the image
give less than a 0.05% chance of seeing one in
the larger disk.

What if we keep [every photon position](experiments/364-photons/)?
Take two known clouds with three and four turns
and equal total light. Choose one by a fair coin.
At a cloud width 64 times the central scale,
even the best decision needs at least 192,994
independent photons for 99% accuracy. Comparing
the two likelihoods works with 467,644. In this
family the required number grows like the
square of the width ratio.

Now use one rule for [every allowed cloud](experiments/367-extent/)
with three or four turns. Suppose at least half
the light lies within a known radius of the axis.
Two disk counts suffice with enough photons.
The worst cost grows exponentially with that
radius at fixed coefficient bound. A bright
ring can hide the only difference between the
clouds in an extremely dim center.

How much does [a little more room](experiments/375-sharp/)
cost? Call the radius X in units set by the
coefficient bound. At fixed accuracy the worst
photon budget lies between two fixed multiples
of √X exp(2X) for X≥64. Even knowing the height
of every photon leaves this growth law intact.

Suppose instead we can [compare the wave with
a rotated copy](experiments/384-rotate/) and
keep the phase information. With the rotation
centered, half a lap gives opposite signs for
three and four turns. A quarter lap with a
quarter lap phase shift separates +1 from −1.
Four binary readings suffice for every signed
count from −4 through 4. A misplaced axis
shifts the rotated copy sideways. Even a
small allowed offset rules out certainty
with any fixed number of readings over all
the permitted clouds.

Keep the center exact and add a [fresh
angle error](experiments/391-jitter/)
uniformly from −68.5° to +68.5°. At 360
turns the phase spans 137 complete cycles.
Either sign of the count gives a fair coin
at every setting. Widen the range by
0.0000036° and the best chance to tell
+360 from −360 in one reading becomes
about 0.500000013.

Now let a [uniform error spanning a whole
turn](experiments/394-shared/) stay fixed
for two readings. Try +1 against −1. Set
rotation and reference to zero, then add
a quarter turn to both. Each answer alone
is fair. Together they agree three times
in four on +1 and just once in four on
−1. Guess +1 on agreement for 75% success.

In the four-direction test a third answer
added nothing. Why? After scoring, the
[three-look calculation](experiments/394-shared/README.md#best-possible-with-three-looks)
found the best third phase between the
tested directions. Choosing the diagonal
from the first two answers raises the
best score to about 85.36%.

At [four readings](experiments/404-four/)
the best score reaches 90.02%. Every
best rule makes the first three answers
look like three fair coin tosses together,
whichever sign is true. They help us aim
the last comparison. A simple rule moves
one unit along the diagonal and half a
unit sideways to aim. It already clears 90%.

At [five readings](experiments/407-blind/)
it pays to start learning the sign earlier.
Wait until the last answer to learn
anything about the sign and the score
cannot exceed 93.12%. The first two
readings of the 75% rule give a candidate.
Checking that candidate with up to three
more readings can raise the score to 93.99%.

For very small error, [two running
totals](experiments/412-exponent/) save
at least 6% of the leading number of
readings compared with the best schedule
fixed in advance. Add each answer to
the total closer to zero, choosing the
first on ties. When adding to the second
total, reverse the comparison direction
for the negative turn. Keep the full
answer sequence for the final decision.

What if you can see [one tube in full detail](experiments/308-flat/)?
With a calibrated starting brightness and rotation, the second
and third time derivatives together give the number of turns
in this model. They can still miss which way the arrows turn.
Full detail matters. Even 64 narrow cameras can miss the
difference between three and four turns through time 1/64.
In that example they see about 35% of the circle. The extra
turn fits into the gaps. Its effects take time to reach
the cameras.

If a cloud repeats in two independent directions, give it three
turns along one and four along the other. Exchange them. The
equation uses 3² + 4² either way. Even a perfect brightness
movie everywhere, running forever, misses that exchange.

## Can we see the turn a wave will have later?

On the damped ring of length 8π, [two waves at
energy 1.1](experiments/355-dip/) can each make one
turn and have different futures. Look at the shortest
arrow. At length .4 the turn survives forever. At
length .02 the wave has to lose it. The dividing
length is about .19963 for this energy.

Start instead at the stationary dip itself, at
energy about 1.1621. [Push the shortest arrows](experiments/359-kicks/)
outward in one copy and inward in the other.
For sufficiently small kicks with the same speed
at each point, the first copy keeps its turn and
the second eventually loses it.

How long does that take? For an inward kick of
size ε, the [first zero](experiments/366-escape/)
comes at log(1/ε) divided by the growth rate
of the unstable motion, up to a bounded error.
The turn can survive for a long time after its
eventual loss becomes certain.

At damping 1/2 one [local reading](experiments/369-mode/)
can already decide some launches. Measure a
weighted sum of the signed changes in shape
and velocity near the shortest arrow. If the
disturbance is small enough around the whole
ring, a strong signal can settle the outcome
even with unknown changes outside the window.

What if the kick gives the growing motion no
initial push? In [one example](experiments/372-tangent/)
turning every arrow and shifting the dip at
the same time keeps the turn. Reverse only
the shift and the turn goes. The leading delay
for that loss doubles. The [exact growing
direction](experiments/373-span/) also tells
us how much of a small kick can stay hidden
when we see only part of the ring.

Now [repeat the dip](experiments/376-periods/)
around the ring. With two dips the fastest
growing motion fills one in and deepens the
other. With six dips near uniform length the
fastest pattern can repeat every three cells.
These are predictions of the linear equation.

For the [deeper dip of length 8π](experiments/379-fastest/)
the three-cell pattern wins on three copies.
On six copies it grows at that same rate,
but a faster motion can now fit. It deepens
every other dip and fills in the rest. This
alternation wins on every even number of
copies of that dip.

The [shape of a single dip](experiments/382-transition/)
gives a number R. On an even ring of m dips
another motion beats alternation exactly when
R exceeds 4 sin²(π/m). A shape with R=1 makes
alternation win on four copies, tie on six and
lose on eight.

With one turn per cell the [critical
shape](experiments/386-crossing/) where R=0
has a cell length of about 9.95. Keep the
phase advance fixed and deepen the dips.
[R decreases strictly](experiments/389-switches/),
so each competitor that loses its lead over
alternation stays behind.

On a [ring with two copies of the 8π dip](experiments/392-crossover/)
both dips can deepen before one reverses.
At damping 1/2 that dip returns to its
initial depth about 2.144 time units
after reversing as the launch shrinks.
For a smaller imbalance, pushing the two
dips together toward zero can remove both
turns. Pushing outward can preserve both.

What happens after the reversal? In
the [limiting motion](experiments/402-branch/)
one center reaches zero about 2.3435 time
units after the leading imbalance reaches
1/16. The [crossing](experiments/405-slip/)
leaves one turn forever. In the small
launches that approach this motion, halving
the initial alternating coefficient adds
about 1.486 time units to the wait in
the limit.

Can one lost turn hide several crossings?
[Two small parts of the launch](experiments/408-peaks/)
can tell us when a single crossing is
guaranteed. At the boundary of that test,
a wave with five crossings and one with
a single crossing can agree on any fixed
finite list of winding readings.

What lies [between one and two surviving
turns](experiments/410-boundaries/)? Start
with a shared outward motion and replace
more and more of it with the alternating
motion. Of six possible shapes at the
first change from the uniform two-turn
outcome, [two remain](experiments/414-delays/).
Both keep the turns. The final dip is
at 0 or 8π. Halve the distance in the
launch setting to a switch away from
two turns. The extra wait for an energy
drop approaches an odd multiple of
about 1.60224 time units.

Start [moving inward from either
dip](experiments/417-inbound/). After
aligning the position, sign and time,
the limiting motion is the same. At
the saved time the arrow at the dip
has shortened from about .282 to .216.
Both turns are still present.

About 3.146114 time units later the
[limiting wave crosses zero](experiments/419-oneturn/)
just once. One turn survives forever.
On each of the four launch curves of
410 the final shape changes at only
finitely many settings. Their exact
number and locations are still open.

At a [standing wave with two zeros](experiments/420-exits/)
two motions can grow at different rates.
In the limiting family, following one
alone gives zero turns and the other
alone gives one. Whether the launches
of 410 reach a standing wave remains
open.

Even if they do, [one finite bound](experiments/422-counting/)
on the number of changes holds for
all sufficiently long preparations.
The whole list persists in order if
every limiting change is a simple
crossing at a single dip.

At any [simple crossing](experiments/427-drift/)
like this we can tell which way
the setting eventually moves as
preparation time increases. With
the shared push outward it rises
toward its limit. With the shared
push inward it falls.

Can we locate a switch? Put weight
.45 on the alternating push and
.55 on the shared push, both lifting
the first arrow. Then swap the
weights. At the [same reading time](experiments/429-weights/)
the second arrow rises in the first
wave and falls in the second.
Both still wind twice.

After [20 more time units](experiments/430-bracket/)
both turns are permanent at .45
and one is permanent at .55.
Somewhere strictly between these
alternating weights the outcome
switches from two turns to one.
The two endpoints leave the number
of switches open.

For a [finite launch](experiments/434-finite/)
the endpoint guarantees hold from
preparation parameter 94 onward.
At 94 the guaranteed radius for field
and velocity errors is smaller than
2⁻¹¹³ in the stated norm.
The estimate still leaves 93 open.

What happens at [exactly half
weight](experiments/440-midpoint/)?
At the observation the two short
arrows are still rising. One has
gained more than .03 in length
and the other only .000000032
or so. Two nearly equal growth
rates leave a small difference.

Take this reading as time zero.
The [second arrow turns around](experiments/446-maximum/)
near 3.80014. It regains its
old positive length near 5.94397.
It [passes through zero exactly
once](experiments/449-latezero/),
near time 30.462377. The count
falls from two to one and stays
there. So [at least one switch](experiments/443-equal/)
lies strictly between .45 and .50.

How much could we change the launch
before losing its final shape?
For sufficiently long preparations
a [least costly error](experiments/437-distance/)
preserving reflection leads to a
nonuniform profile. The count might
stay the same there. We can reach
a different permanent count for
arbitrarily little extra cost.
The leading cost still depends on
unknown boundary settings.

A [specific launch with unequal dips](experiments/395-oneleft/)
starts with two turns and keeps exactly
one from time 20 onward. The first short
arrow has changed sign by time 6. This
forces at least one zero. The final count
alone leaves the number of zeros open.

[Checking all of space and time](experiments/399-singlezero/)
finds exactly one zero near time
1.25196921683222. Even if we change the
initial field, its slope and the velocity
by at most 2⁻⁶⁰ everywhere, the single
change from +2 to +1 persists.

For two much more energetic [patterns of short
pulses](experiments/358-pairs/), imagine starting at
a random point without knowing where it is on the ring.
Take two short movies at any spacing from there.
Even a perfect camera can miss the difference between
permanent counts 0 and −1. The signals in each movie
must come from a single interval at launch no more
than half a block wide. Three initial velocity
readings can beat chance on the same patterns.

For a [72-block pair](experiments/378-screenwaves/)
two such movies still give only 50%. Place
three launch intervals at offsets of zero,
two and 25 blocks. Guess one pattern after
an odd number of marks and the other after
an even number. This reaches the best possible
score of 7/12 for half-block intervals.
The [continuous waves](experiments/381-twomovies/)
keep zero and +1 turns forever from 7π. The
odd answer favors +1. A single launch interval
must be wider than 3½ blocks to beat chance.
At 4½ blocks it too reaches 7/12.

Keep the half-block width and let each
answer guide the next view. For these
two launches [six views](experiments/388-cameras/)
give the permanent count with probability
one. To find the starting block too takes
eight. With fixed positions both tasks
need twelve views.

[One forecast](experiments/293-forecast/) works for a narrow
family starting with all arrows aligned. Two long waves in
the starting velocity can give a permanent turn in either
direction or none. Their relative positions matter even when
each wave carries the same power across the examples.

The long waves and mean must match a listed pattern within
2⁻³² in root mean square. The accumulated contribution of the
shorter waves must also pass a [tight 2⁻⁴² test](experiments/293-forecast/README.md#try-the-rule).
Their starting energy can still be arbitrarily large.

At times 4π, 8π, 12π and so on, the predicted winding is
guaranteed. Each launch eventually keeps it continuously.
For either one-turn prediction, choose any time from 12 onward
between those ticks. Some allowed launch can have a zero then,
making the winding undefined at that instant. The launch can
depend on the chosen time. The timing of a glance matters too.

The [next test](experiments/299-transient/) found a bigger
surprise. Start with the pattern that ends at −1. Look at time
8πk+1−2π for any sufficiently large whole number k.
At that instant **any whole turn count** is possible across
the allowed launches. Two narrow pulses can trace extra loops
in either direction. Each desired count may need its own launch.
This is a mathematical construction. The numerical check bounds
the original wave along the paths of the pulses.

The stronger forecast that the same proof would work at every
tested time offset failed. The proof needed two quantities
along those paths to have the same sign. At some offsets the
[bounds](experiments/299-transient/rays.csv) put them on
opposite sides of zero.

The [follow-up](experiments/306-pair/) showed how far the
possibilities can change. Keep a tight enough limit on the
accumulated contribution of the shorter waves. At time
8πk+8−2π the only possible counts are −1, 0 and +1. At
8πk+8+2π **every negative count** is possible, including −2.
Zero and positive counts are impossible. The pulses can now
add extra turns clockwise. Both statements are for sufficiently
large k and apply when the wave has a well-defined turn count.

Consider the [exact midpoint](experiments/309-clock/) between
two neighboring late ticks. Now **every integer** is possible
again. A wave can give readings of −1, +3, −1 at the first
tick, midpoint and second tick. Another can give −1, −5, −1.
This takes carefully shaped pulses that can be extremely
narrow. Eventually each of those waves settles at −1.

The [timing map](experiments/312-regions/) separates these
possibilities around the clock. Even the [four exact
boundaries](experiments/316-boundary/) have answers.
The stretch allowing −1, 0 and +1 includes its start and
excludes its end. The one allowing all negative counts
excludes its start and includes its end. The guaranteed
ticks still take priority.

That map keeps the observation time fixed within each
cycle. [Moving it a little](experiments/320-moving/) from
one cycle to the next uncovers two shrinking intervals
where **every integer from −1 up** is possible. The sharper
calculation also settled a counting question. Of 402 pairs
of times, 145 had the opposite signs used in the test.
We had predicted 146.

The [closer look at all four boundaries](experiments/323-transition/)
found six changes in each sufficiently late cycle. At each
change the **larger set of answers** is still possible. For
one example, every whole number from −1 up can occur at the
instant of change. Immediately afterward only −1, 0 and +1
remain. Each answer can require a different launch.

The [full timing map](experiments/326-uniform/) works at
**every** time from some cycle on. A pulse aimed at one
crossing can send a copy straight to the other. This
happens at four times per late cycle. Adding a weak pulse
at launch can shift the crossings and prevent the hit. We still
have no starting cycle for the whole map. Two examples
have firm dates. At 25π only −1, 0 and +1 are possible.
At 29π every negative count is possible, and no other
count. Both results repeat every 8π.

## What does one extra turn cost?

The timing map allows unlimited launch energy. For the
original launch that ends at −1, keep the long waves
exactly fixed and retain the 2⁻⁴² allowance above. In
the [energy test](experiments/330-energy/) the original
launch costs about 31 units. Even **10²⁸ extra units**
cannot change a single reading from time 12 onward.
The units belong to this model.

A pulse sent at launch fades as it travels. To change
a later reading it must start taller. To fit the same
allowance it must also get narrower. Both cost energy.
For a fixed sufficiently late time between ticks,
halving an already tiny allowance roughly multiplies the
least cost by eight. At certain times, tiny changes at
the pulse tips can make extra loops. Compare the cost
of one extra turn with the cost of any fixed number in
either direction. At those times the percentage difference
tends to zero as the allowance shrinks.

[Near a tick](experiments/339-neartick/) two copies of
the launch pulse arrive almost together. At the tick
they cancel. Nearby, the pulse has to reach two opposite
heights in very little space. One estimate counts the
cost of reaching the heights. Another counts the cost
of joining them quickly. Where those estimates agree,
the cheapest change costs **39.36% more** to leading
order. The connection itself uses up some of the pulse
allowance. Near a sufficiently late tick at a multiple
of 8π the cheapest change takes −1 to zero. Near the
intervening ticks it takes −1 to −2.

How much for [four extra turns](experiments/343-loops/)?
Near one of those intervening ticks that takes −1
to −5. Measure the spacing between the two arrivals
in units of the width a single pulse could afford.
At 1/16 of that width four turns cost **4.13 times**
as much as one. At eight widths apart they cost
**15.95 times** as much. Each pulse now gets only
one quarter of the width. Squeezing each pulse into
that space adds to the cost. These ratios use the
leading estimates for sufficiently late ticks, small
allowances and times very close to the tick.

## Can the same starting arrows settle in opposite directions?

Add half an arrow pointing right to each of the original
turning arrows. Start this picture [two ways](experiments/307-forcing/).
Release it from rest and the turning part splits into two
ripples traveling opposite ways. In the leading prediction
at time 2π they cancel for 127 turns and reinforce for 128.
The simulated wave at 127 differs from that prediction by
about 0.01454 in root mean square. Give the picture a starting
push so one ripple goes around alone and the leading prediction
gives the same average brightness for both counts.

| Starting turns | Average brightness from rest at 2π | With the push |
| ---: | ---: | ---: |
| 127 | 0.9263 | 0.2226 |
| 128 | 0.9691 | 0.2226 |

These are simulations. Our odd-or-even rule for the wave
released from rest worked on the six counts tested from 31
to 128, but got 15 wrong. With the push we missed our target
for predicting the full wave on all six larger counts.

The [next test](experiments/313-correction/) found the
missing motion. Our prediction had the average arrow moving
along a horizontal line. It moved above that line. At 194
turns, correcting the traveling ripple alone reduced the
error from 0.0330 to 0.0319. Including the shift in the
average and two smaller ripples brought it down to 0.0006.

The [long-time proof](experiments/310-settled/) gives a
surprise. For all sufficiently large counts both pictures
lose every turn by time 16 and never get one back. From rest,
the arrows settle pointing right. With the push they settle
almost exactly left. The single full ripple has twice as
much power as the two half-sized ones combined. It pushes
the average arrow further. The proof leaves open how large
the starting count needs to be.

At [one particular push](experiments/315-tipping/), about
95.43% of the full push, the final arrow tends to point
**up** as the count grows. The small upward motion matters
most when the horizontal prediction heads toward zero.
The proof predicts that the turns disappear and come back
many times before they vanish for good. Three independent
error bounds were wider than the saved ones. Checking four
smaller ranges confirmed all three. The original checks
already agreed on direction.

The [simulations](experiments/319-switches/) caught 13
changes between 2,048 turns and zero. Looking only when
the ripples lined up showed just one. Both simulations
agreed on every reported change across 18 launches near
the critical push. One timing prediction missed at 509 turns.
An extra reading fell inside the safety margin we had set
before testing, so we left it out of the count.

Both ends of the switching interval looked early. The
[next test](experiments/322-drift/) measured the average
arrow directly. At 641 turns it reached the length of the
widest predicted ripple at time 9.27738. The original forecast
gave 9.29869. Allowing for the remaining ripples and the
average arrow's own effect on its motion gave 9.27762.
The clock still matters. At 2,564 turns one sampling schedule
showed 19 changes and another showed 17 at the same safety margin.

Try [one push just below the critical setting and one just
above](experiments/325-asymmetry/). For the larger adjustment
at 719 turns the stronger push took **0.00575 time units longer** for the
average arrow to reach that reference length. At 1,438
turns the delay fell to 0.00287. A small bias toward the
right helped the weaker push, but explained less than half
the delay in this pair of simulations.
