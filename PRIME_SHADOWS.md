# What can a number tell us about its source?

On a ring with 13 slots, one exact number can identify every nonconstant pattern up to rotation. We need at least one marked slot and one empty slot. The empty and full rings both give zero. On 27 slots, a second instrument distinguished two patterns after seven steps. By the time it had seen the whole ring, the difference had disappeared.

## One wave, three answers

Picture an arrow at every point around a ring. Walk one lap and follow the arrow's tip in a flat view. Count how many times that trace goes around the center. This integer is the **winding**. It can change only when the trace passes through the center.

In [experiment 93](experiments/93-shadows/) we started with five turns. We gave the arrows near one point a small push out of the plane. Then we let the wave evolve and looked at **the same arrows at the same time** from three directions.

| Time | Original view | Tilted +60° | Tilted −60° |
| ---: | ---: | ---: | ---: |
| 0 | 5 | 5 | 5 |
| 448 | 5 | 4 | 3 |
| 704 | 4 | 0 | 0 |
| 4,096 | 2 | 2 | 2 |

At the first loss in the original view, one arrow pointed straight at the viewer. In the interpolated field its visible length fell to zero while its third component was about 0.99967. The three grids we tried agreed on every integer in the table. The disagreement between views was temporary. The original view still showed three fewer turns at the end.

We supplied the five turns at launch. In one family with reflection symmetry, odd starting counts stayed odd and even counts stayed even in the original view. We checked each solver step where the winding was defined. A shift of the sampling grid could break that symmetry.

## Can we tell that the turn count itself is prime?

Give a ring n turns at a constant rate. Compare 19 with 49. At a half, third and fifth of the way around, the extra 30 turns add 15, 10 and 6 whole rotations. The readings agree exactly. [Study 291](experiments/291-eyes/) shows that even choosing the next point after each reading cannot guarantee a prime decision for unrestricted n if each direction can have a small error.

[Study 292](experiments/292-chords/) asks a different question. Given n, prepare a pattern by adding n waves with frequencies given by successive integer squares. At n−1 chosen positions look for brightness above 1.5. For n≥2 that happens exactly when n is composite. The proof requires accurate placement. Shifting all sensors back by 1/n² of a lap gave false signals on 25 of the 26 primes through 101.

[Study 406](experiments/406-shells/) builds one reference for **every count from 1 through 100** without a prime list. Four rows of signed square frequencies give 160 ways to reach 19 and 456 ways to reach 49. A second pattern subtracts 160 and 400 respectively. The brightness after cancellation is zero at 19 and positive at 49. To read it we compare the whole ring at 400 equally spaced places. At 398 places the fastest reference arrows keep pace with two turns at every sample and the lamp lights up on prime 2.

Keep the 400 places but [vary the rate of turning](experiments/409-steady/), always turning forward. Even an arbitrarily small variation can spoil every exact zero. With a positive brightness threshold the lamp still sorts all 100 inputs if the local speed changes by at most 1/1,024 turn per lap and all measurements are exact. At 1/256 a change within the allowed speed range can light up 89 above that threshold.

[Study 411](experiments/411-filter/) keeps the comparisons at different frequencies separate. For a peak speed error up to one turn per lap, only the true channel can clear a threshold of 9/16 in amplitude. Let the prime channels through and suppress the rest before applying that threshold. Now prime 19 lights the lamp and 49 stays dark. The instrument either stores all 100 answers or uses 595,593,159 passes of a filter made from the four-square reference. The raw channels already identify the count.

Each pass takes two convolutions. [Study 418](experiments/418-polynomial/) changes the reference and combines successive waves so the same job takes 57 convolutions in total. Raise the peak of the reference from one to about 7.77 and 21 suffice. Even then, filtering costs 84 times as many complex products as reading all the raw channels directly.

Could we read just the total power after filtering? At four turns an uneven speed can shift much of the power into frequencies 3 and 5. Both pass the filter at full strength. With the same speed change at 23 turns the total reading can match exactly.

[Study 421](experiments/421-power/) combines two copies of the filtered wave in **one more convolution**. This squares the power at each frequency before we add it up. Splitting the power among several frequencies now hurts. A prime keeps enough in one place to clear .154. A nonprime always stays below that threshold. This removes all 100 separate frequency comparisons and brings the direct cost with the brighter reference to 3,520,800 complex products.

At this speed allowance [study 425](experiments/425-doubling/) prepares a reusable filter in four convolutions. Two more on each incoming wave give the power test. The first wave costs 960,800 products. Each later one costs 320,000. With the list of primes supplied we can read only the 25 prime channels for 10,000 products per wave.

How far can we raise the speed error? At 1.15 turns per lap the true signal at seven can approach .538272, while a four-turn wave can give about .534884 in the five-turn channel. The [two limits meet](experiments/424-threshold/) at a speed error of about 1.15382 on the 400-site grid. Right at that limit exact separate channels still work. Across all smaller allowances the single light can succeed by repeating the last operation enough times. At 1.15, thirteen extra steps after filtering suffice even with an error of one in each power reading and a threshold of nine.

[Study 415](experiments/415-lifts/) reads the directions at chosen places on **one smooth wave**, with a possible error in each report. In a test through 98 turns with large speed variations and angle errors just short of a quarter turn, separating 97 from 98 with certainty needs at least 274,027,862 fixed positions. A rule that revisits doubtful intervals at their midpoints gets the entire count with at most 15,680 positions. The readings can be wrong in the same direction every time. The guarantee uses no probability law for them.

What if the instrument can return one precise complex average? With 400 equally spaced unit arrows [study 428](experiments/428-neighbors/) averages the rotation from each arrow to the next. The starting angle cancels. This takes 400 complex products. Rounding the direction in steps of .9° recovers the count through 100, and a lookup gives the prime label. The distinction between 97 and 98 can vanish at a speed error of about 35.754 turns per lap, even in the exact complex reading.

Taking the same reading twice still leaves that tie. [Study 432](experiments/432-harmonics/) doubles each step angle before the second average. The two readings cost 800 products and guarantee the count at speed error 66, even with errors of up to 1/1,600 in each complex mean. At 79.948 the pair 97 and 98 can again give identical exact readings.

For J sites, [study 435](experiments/435-staircase/) shows how the allowed errors change with speed variation. With two readings and a steady wave, the limiting allowance on each complex mean is 2π/J. At speed variation well above J^(2/3) and well below J^(4/5) it drops to 2π/(3J). These are large-grid limits. Beyond a strict threshold even the prime label can be lost.

At 400 sites [study 438](experiments/438-bandwidth/) uses the first four averages to cover speed error 100. [Three are enough](experiments/444-sines/) even with an error of 1/1,600 on each average. Use the step angles once, doubled and tripled. Two exact averages can still confuse 97 turns with 98, so three is also the minimum for the prime label.

How precise must these 400 positions be? With the same errors on the averages, [study 447](experiments/447-sites/) still gives the count when each site can move 3% of one spacing either way. At 5.5% the prime 97 and the nonprime 98 can agree in all three reports. Both use the same positions, with 114 gaps wider by 11%, 114 narrower by 11% and 172 unchanged.

At 1,600, 6,400 and 25,600 sites the corresponding minima are four, five and five. With J sites the speed error here is J/4 and the error on each average can be 1/(4J). With this speed allowance and **exact** readings, the number of consecutive harmonics needed grows logarithmically. Asking for only the prime label can save at most a bounded number of these averages as the grid gets finer.

At speed error 300 a step can reach a whole turn. Now [study 441](experiments/441-seam/) gives the exact minimum on the same ring. To tell prime from nonprime takes the first 199 consecutive averages. At 198, the readings at 97 and 100 can all coincide. Recovering the full count takes 200 because 99 and 100 can agree at 199. Those two are both nonprime. Here even the prime test needs exact averages.

This depends on unit lengths. In [study 433](experiments/433-amplitudes/) longer arrows give extra weight to the bright half. Speed up three turns on that half and slow down four there. The first average alone can then have the same length and direction, 3.15°, on the two waves. A prime and a nonprime now agree at a speed error of just one. Dividing each original arrow by its length before multiplication restores the count here. Dividing the final average by its length leaves the tie.

If those individual samples already have errors, dividing a short arrow by its length can amplify them. In [study 436](experiments/436-noisy/) any two arrows can point the wrong way with all others exact, and the normalized average still gives the count at speed error one on 400 sites. With three dim neighbors, tiny absolute errors can rotate the arrows far enough to make three and four indistinguishable again.

Keeping both averages from the same samples [still lets three match four](experiments/439-together/). In the 400-site example the individual samples contain enough information. Adding angle changes on a bright stretch covering at least 363 steps gives the whole count through 100. The order of the bright sites matters.

Can the original noisy samples themselves lose the label? [Study 442](experiments/442-halfstep/) finds the precise budget for changes in arrow length at which arbitrarily small errors can hide three turns among four. On 400 sites it falls from 200π to 200π/101 when the speed allowance reaches half a turn per lap. Both waves can then move at the same speed on the bright part.

Where the error guarantee applies, [study 445](experiments/445-sparse/) recovers the count with 400 lengths and at most 14 directions chosen from those lengths. Take steady turning, a budget of 50π for changes in length and absolute error .00046 per arrow. Any 50 positions chosen before seeing the lengths can leave three and four tied, even if we supply all lengths afterward.

At that same budget [study 448](experiments/448-fourpoints/) uses at most three directions after the 400 lengths, even at error .0046875. For steady waves of unit length, two grid directions already suffice at this precision. Twenty spacings give the best separation for the count and 22 for the prime label. At the two extra spacings, 101 and 198 steps, the only counts closer than the best margin are 1 and 100. Both are nonprime.

The [guide to reading numbers](READING_NUMBERS.md) compares what we put into the wave with what we get from each measurement.

A simpler question needs no reference pattern. To [decide whether the count is odd](experiments/423-diameters/), compare pairs of opposite arrows on three equally spaced diameters. When the local speed varies by at most one turn per lap, errors below 30° in the relative angles still permit certainty for every positive count. Keeping only the cosines loses the distinction between the two senses of rotation.

For the [remainder on division by three](experiments/426-residues/), use those same sites and look a third of a lap ahead from each arrow. Six comparisons suffice with the same errors. Asking only whether the count is divisible by three gives no extra error allowance.

If each arrow has its own fixed error, two comparisons share that error with opposite signs. With continuous turning speed varying by at most half a turn per lap, [six sites still work at 30° per arrow](experiments/431-oddcycles/). With three sites, three turns and four can both give 240°, 60°, 60°.

Can we keep one instrument fixed? [Study 297](experiments/297-square/) does this **over a known range**. Watch a reference wave with eight modes at a single point. In the quadratic model they rotate 1, 4, 9, 16, 25, 36, 49 and 64 times per cycle. Compare with one lap of an unknown pure winding. At 49 turns the seventh mode keeps pace. At 48 every relative arrow makes whole turns and averages to zero. This is a test for a perfect square.

For unbounded counts, even a [fixed camera covering the whole ring](experiments/300-aperture/) has limits. In that model a positive measurement error prevents a guaranteed prime decision. A mask with detail on every scale can still recognize powers of three. A different approach [chooses new points at random](experiments/296-look/) and accepts a small chance of error. With exact positions the number of readings can grow with the hidden count until we identify it with high confidence.

The [Fibonacci camera](experiments/302-scales/) recognizes another sparse sequence. What if the wave is moving? In the quadratic model 19 turns give 361 rotations at the origin per cycle. For 49 turns the number is 2,401. Their difference, 2,040, is divisible by four, three and five. Looking after a quarter, third or fifth of a cycle still gives identical directions. [Study 305](experiments/305-movies/) lets the observer choose where and when to look. With independent uniform measurement errors of fixed positive width, no fixed number of these readings gives at least 51% correct prime decisions at every count.

For [Fibonacci numbers](experiments/348-golden/) there is also a rule with two looks and no supplied list. At radius one start the wave with the arrow at the origin pointing right. Look at a point (3−√5)/2 of a lap from the origin at launch, then at the origin half a scaled cycle later. Measure each arrow’s shorter angle from right. If the first angle is less than twice the second, the positive count is a Fibonacci number. A known two-turn wave can set the mark. As the largest count increases, the required precision of the position and clock grows with its square.

An interaction can reveal something simpler. [Study 307](experiments/307-forcing/) starts a damped wave with a small fixed arrow plus an arrow that turns n times around the ring. Released from rest, its average brightness at time 2π showed parity in six runs from 31 to 128. At 15 turns it gave the wrong answer. Giving the ripple a starting velocity also lost the distinction. At sufficiently large n [both launches eventually lose all their turns](experiments/310-settled/). Even with unlimited viewing time the noisy readings in this model cannot guarantee 51% accuracy on primality with a fixed average number of observations.

A [frequency sorter](experiments/311-sorter/) can route every prime to one output and every other count to another. The equipment must already know the labels. A [sum check](experiments/314-add/) uses the interaction of three supplied waves to test a different relation. It combines the spatial averages from eight launches to decide whether the first two turn counts add up to the third.

The [single-release version](experiments/317-single/) fits eight copies of each wave around the ring, then adds one, three and four extra turns respectively. This gives 25, 35 and 60 turns for the inputs 3, 4 and 7. Since 25 + 35 = 60, one product has no turns and survives averaging. The test still needs coherent collection around the whole circle. Eight individual points can give a false signal.

To [check a product](experiments/338-product/), combine two steady waves with two and three turns **before** starting the quadratic movie. Adding and subtracting their directions gives five turns and minus one. Their rates at a fixed position are 25 and one turn per cycle. In a quarter cycle one gains six turns. Compare this with a backward scan of a third wave. The average relative arrow has length one for six turns and zero for any other count. Accurate preparation and a continuous scan are part of the device.

At finite radius the faster movies run a little slow. [Study 342](experiments/342-layers/) combines several pairs with different turn counts to cancel much of that error. For inputs up to 256, using 64 pairs in parallel cuts the required integer radius from 65,535 to 1,808 with a common adjustment to the final rate. This saves time but calls for precise clocks and waves making as many as 32,768 turns.

Even [radius one](experiments/344-carriers/) works. Add or subtract a known number of turns before each movie and set the clocks to make the rates add up correctly. For inputs through 32, running 127 pairs together takes less than a quarter of a scaled cycle. With just two pairs, [a faster clock setting](experiments/346-shifts/) still takes over 56 million cycles and needs timing accurate to about four parts in a trillion. With two pairs the shortest possible wait grows as the sixth power of the input limit.

To [compare two unknown counts](experiments/332-order/), take the direction of the first wave relative to the second. For steady waves that direction turns once for each unit of difference. If the counts differ by at most three, comparing relative directions over an eighth and three eighths of a lap suffices to put them in order. At uneven rates this test can favor two turns over three even if both waves turn forward everywhere.

A bound E on the mean squared rate of the relative angle [restores the order](experiments/336-current/) for waves with unit arrows. Average the sine of the angle change over 1/(8E) of a lap, using every starting position. With the right scale this estimates the difference to within a quarter turn. A binary detector starting each shot at a fresh hidden random position needs a number of shots proportional to E² for 90% reliability.

What if we can [choose and revisit both positions](experiments/340-aim/)? Compare successive halves of the ring, then quarters, eighths and so on. Each split tells us how many whole turns the longer interval missed. With exact positions the required number of binary shots grows linearly with E at fixed reliability.

## Why can a simple prime test look so good?

Look at a uniform winding 1/210 of a lap from a known start. Its angle reveals the remainder after division by 210 if the error stays within 1/1,000 turn. Check for multiples of 2, 3, 5 or 7. Call everything else prime. [Study 318](experiments/318-screen/) gave primes and composites equal weight over 32,768 through 65,535. That rule scored **92.50%**.

Remove composites caught by the four checks. Now the same rule always says prime and scores **50%**. After also removing multiples of 11, even the best use of the full remainder gives only 52.06%. The proof shows why the best score tends to 50% for each fixed observer in its noisy model when the range grows and we gradually screen out more small primes. A camera designed for a particular finite range can still score 100% there.

The **distribution of the error** matters. [Study 321](experiments/321-noise/) assigns a quarter turn to the first coin toss, a sixteenth to the second, a sixty-fourth to the third and so on. Add the assigned amount for heads and nothing for tails. The possible errors have gaps at every scale. At one specially chosen position an exact report identifies the whole count, even though the error can reach a third of a turn. Reading that exact angle may require infinitely many digits.

Round the angle to a fixed number of bins and the limiting advantage on the screened prime test disappears again. For counts 1 through N, [study 324](experiments/324-bins/) shows that reading the whole count with any fixed confidence between zero and one takes a number of equal bins proportional to N² in its camera model. With 256 bins, one position separates counts 1 through 13 perfectly. No position separates 1 through 14 perfectly.

With that same coin error and 4,096 bins, [study 328](experiments/328-packing/) places the camera 129/4,096 of a lap from the start. One reading separates counts 1 through 53 for every possible sequence of tosses. The recovery rule splits alternate bits of the report after allowing for a carry. It needs no table of labels.

What if we can change the camera position and time after each reading? With fixed positive uniform noise and a bounded average number of looks, [study 327](experiments/327-retune/) still finds a **50% limiting score** on the screened groups for the quadratic movie. This holds even when choosing new settings for every range. A different movie, at a specially chosen radius, can display any finite list of answers if we prepare that list and search for a suitable time. Tick 1,937 gives the prime labels for 2 through 7. Tick 2,272 reverses every answer.

[Radius one also works](experiments/345-unitclock/) for any finite list of distinct counts from two upward. At tick 10,536 the arrow points left within an eighth of a turn for 2, 3, 5 and 7. It points right within the same tolerance for 4, 6, 8 and 9. Tick 74,203 swaps the answers. We supplied the prime labels to choose the tick. For every list we can find a setting that fits all its answers within 1/(8√2) turn. Any smaller fixed tolerance eventually fails for some list.

Another option is to [set many short clocks](experiments/347-wiring/). Compare the labels two places apart and add at most three shifted movies wherever they differ. For counts 2 through 513 this takes 282 movies to mark all 97 primes. Each runs at most 0.725 cycles. Here too the labels must be known before setting the clocks.

Can perfect brightness comparisons detect primes without such preparation? On the balanced screened test, [study 350](experiments/350-signs/) gets 54.78% at N=524,288 by testing for exact full brightness at 1/17 of a lap. The best score still tends to 50% if we keep the average number of comparisons bounded and limit waits to any fixed power of N. Each comparison takes the sign of a polynomial of bounded degree in a bounded number of arrow components. A tie can give a separate answer. An exact direction with unrestricted decoding falls outside this result.

Giving these comparisons a count interval still leaves the score tending to 50% when location questions cost any fixed fraction below two thirds of the count's binary length. A [pattern of marks](experiments/360-marks/) can instead approach **75%** at launch while the mark index needs a vanishing fraction of that length. The precision and preparation costs grow. At N=524,288 the lamp uses every 17th, 19th and 23rd mark on a circle of 7,429 marks. It scores 61.95%.

[Study 362](experiments/362-arcs/) lets the observer choose any position and label every arc separately. Using a [recent estimate on real zeros of Dirichlet L-functions](experiments/362-arcs/PLAN.md#two-versions-of-the-prime-estimate), the same 75% ceiling holds when the log of the cut count is o(log N). It also holds with uniform noise of half-width ε if log(1/ε)=o(log N). The [older estimates](experiments/362-arcs/PLAN.md#what-survives-without-the-recent-preprints) alone give an upper bound of 87.5%. The finite scores need neither estimate.

Can the same settings work on a new range? At N=128 a grid of eleven equal bins can separate all 23 primes from the seven screened composites. [Study 368](experiments/368-transfer/) kept every perfect grid and froze its decisions, calling unused bins prime. At N=256 **all scored below 50%**. The best reached 47.21%. Choosing the grid and decisions on the new list itself gave 89.53% in 362.

[Study 374](experiments/374-frontier/) finds that every perfect fit actually uses all eleven bins. There are twelve different lists of predictions on the next range, all wrong on the same six primes and twelve composites, with additional mistakes that vary. Optimize one camera on **both known ranges** and the best lower score is 19/23. The chosen grid scores 82.61% and 82.87%.

What if the first answer chooses the next position? At N=128 with 25 marks, [two binary questions](experiments/365-looks/) scored at best 89.13% when chosen in advance and 93.48% with feedback. Both lists were used to choose the questions. For growing N, under the same real-zero assumption and per-look budgets as above, the 75% ceiling survives even with feedback and a fixed bound on the expected number of looks under each label.

[Study 371](experiments/371-frames/) allows the same observer to choose the time and radius of each movie reading. Even waiting any fixed power of N in scaled cycles preserves these ceilings. Thus the perfect programs of 327 with fixed positive angular tolerance must eventually wait longer than every fixed power of N on these lists. The weaker 87.5% ceiling already suffices for this conclusion.

The perfect eleven-bin movie frame found in 371 called all 15 screened composites prime on the next list. [Study 377](experiments/377-clockfit/) measured a score of **31/86**, about 36.05%. It also checked every way to assign seven composite labels to the 30 training counts. Searching all 9,801 camera settings could fit 6.32% of these assignments perfectly.

[Study 380](experiments/380-grids/) takes one noisy average from 57 launch positions. Grids of sizes 11, 13, 17 and 19 detect every surviving composite below 512. The averaging device scores 100% on both lists with uniform noise of half-width 1/8 added after mixing. On growing lists, one such average with unlimited grids and noise of half-width 1/(4 log N) has a best limiting score of 75%. This result assumes exact positioning and uses elementary counting estimates.

Give each position a [Gaussian blur](experiments/383-blur/) of standard deviation about .1325/N laps. The same 57-site rule scores 84.39% at N=128 and 74.11% at N=256. A fixed positive blur in laps brings the growing-list score down to 50% with the same noise budget.

What if each [photon samples one hidden site](experiments/385-counts/) and the camera reports the number of positive signs? Let L be the natural logarithm of N. With L photons, no blur, fixed positive visibility and unlimited grids, one count has best limiting score 50%. Keeping √L reports gives 66⅔% and keeping L gives 75%. To benefit from more reports the observer must use different settings. Splitting a count at unchanged settings leaves the score unchanged.

Now [choose one known site for each photon](experiments/387-arrows/) and a reference direction. At full visibility an aligned arrow always gives plus. A perpendicular one gives a fair coin toss. At N=8,192 three signs with feedback scored 58.57% in a menu of twelve settings. Knowing the whole residue modulo 13·17·19 would give 100%. The odd counts passing the screen are all distinct modulo that product in this range.

For [any real positions and references](experiments/390-projections/), allow each sign to influence later settings. Under the [real-zero gap in two recent preprints](experiments/390-projections/PLAN.md#what-assumptions-concern-zeros), the best score as N grows is 50% at √L signs, 66⅔% at L^(3/4) signs and 75% at L/(log L)³ signs. All three scores are attainable without that assumption. The older upper bound allows one possible bias in the prime list. At √L signs it gives a ceiling of 75%.

**How many sites does a perfect sorter need?** In [study 393](experiments/393-gaps/) a sorter collects a single pure wave and sends all its power to one of two lamps. It has both lists built in. Only the prime lamp may light for a prime, and only the composite lamp for a composite. For N=256 the earlier 57-site device could compare a noisy average with a threshold. Routing all the power correctly on those same screened counts needs exactly 76 sites.

Why 76? Divide every difference between a prime and a surviving composite by two since all the counts are odd. Every absolute gap from 1 through 75 occurs. For the sorter to work, each of those differences must give zero after the directions from the sites are added with their weights. That forces 76 mutually perpendicular vectors in the space of readings. Gap 76 is missing, and every larger multiple exceeds the range, so 76 equally weighted marks on half a lap work. At N=65,536 the exact minimum is 32,761 after screening and 65,534 with all inputs restored.

[Study 398](experiments/398-sorter/) settles the three minima left open in 393. For N=127,128,129 after screening, the exact costs are 22, 22 and 38 sites. In the last step only 257 joins the list. Its gap from 169, divided by two, is 44. That rules out the previous grid of 22 marks on half a lap. A separate argument about the required perpendicular vectors rules out every other design with fewer than 38 sites.

How much does one error cost? At N=129 the [22-site grid](experiments/400-ports/) can send the shared signal from 169 and 257 to the composite lamp. With equal weight on the two classes this scores 47/48. Every prime except 257 goes to the right lamp. In a growing interval even arbitrary placements give only 50% in the limit if the number of sites is at most a fixed power of log N. This last bound needs no assumption on zeros.

Can arbitrary positions help as the site count grows? [Study 403](experiments/403-walks/) covers all budgets that grow more slowly than every positive power of N. For example, at exp(L^(3/4)) sites a regular grid reaches 66⅔% in the limit. Under the [real-zero gap](experiments/403-walks/PLAN.md#external-input) this is optimal. The general score formula for **all sequences** of such budgets implies the gap in return. The gap appears in two preprints whose proofs we have not checked independently.

Now keep 38 sites and require [error at most ε on every input](experiments/401-unique/). At N=129 the perfect design requires equal weights and equal spacing after doubling the positions. For small ε the largest possible deviation has order √ε. Deleting 137 keeps the exact minimum of 38 but removes the only pair giving a scaled gap of 55, since (247−137)/2=55. The distance scale changes to ε^(1/4). In a different list that keeps 137, deleting 281 breaks the pair with 391 and removes the same scaled gap. The rate changes in the same way.

[Study 396](experiments/396-capacity/) goes back to one position and reference per binary answer at full visibility. To learn a label with certainty, group counts by the low bits they share. Stop once the label is settled. Every remaining split with two nonempty branches needs a separate setting if all choices are fixed. Feedback charges only the splits on a single path. On 2¹⁰⁰ consecutive counts, asking for every bit with certainty costs 100 adaptive readings or 2¹⁰⁰−1 fixed ones.

For a simple example, ask whether a hidden count can be written as a [sum of three squares](experiments/413-shellgame/). A random sign from the detector can reveal one bit exactly when we set the reference using earlier answers. Two low bits settle half the cases. One quarter need one more bit and the other quarter repeat the question after division by four. The best average for certainty tends to three signs on uniform ranges from 1 through a growing power of two.

For the [prime or composite question](experiments/397-splits/) on 32,768 through 65,535, certainty costs 8,853 fixed signs or 15 with feedback. After screening it costs 5,100 or 14. Smaller lists can surprise us. At N=224 we predicted seven after screening. Six suffice because neither mixed pair 128 apart can branch at all seven levels.

What if some answers let us [stop early](experiments/416-timing/)? On either list, even the shortest path confirming a prime needs close to log₂ N signs as N grows. Give every count equal weight and put L=log N. The best average time to settle either label grows like L/log L on the full list and like L after screening, up to constant factors. Require every individual sign to be certain and both averages grow like L. Letting some signs vary can save work even when the final answer has to be right every time.

For powers, the location information changes the answer. [Study 352](experiments/352-powers/) gives a balanced test on a whole range [N,2N) where the same comparisons tend to 50% accuracy. If we know one of about N^(1/4) consecutive blocks, [one comparison](experiments/353-root/) recognizes every square from N=256 onward. It tracks the square root in turns and tests how near it comes to an integer. With [two rotating waves](experiments/354-quadrature/) a single comparison covers all counts from 875,000 through 1,125,000. Each construction also has settings for higher powers.

How much does the hint itself reveal? [Study 356](experiments/356-blocks/) paired each square with the count 720 higher at N=2⁴⁰. All 434,335 pairs stayed together in a split into 1,024 blocks. The block alone gave a score of 50%. Using it to set one brightness comparison gave 100%.

There are two costs to this timing trick. First, [study 329](experiments/329-radius/) shows that an unknown radius chosen uniformly on a fixed interval in [1,2] restores the 50% limit even with unlimited waiting and the exact frequency supplied. The radius stays fixed between readings. Second, even if we can choose each radius, [study 331](experiments/331-waits/) shows that **no fixed power of N** gives enough waiting time to keep an advantage as the range [N,2N) grows. Both limits use independent uniform angular noise of fixed positive width and a bounded average number of readings in each group.

How quickly does the advantage disappear? For a fixed cap on readings and the waiting rule of 331, [study 334](experiments/334-rate/) gives the rate. If p is the first prime beyond the screen, the advantage shrinks like 1/p. One reading at launch, 1/p of a lap from the start, already achieves that rate. At N=8,192 and error up to 1/64 turn, the position 1/13 of a lap gave 57.83% accuracy.

[Study 337](experiments/337-second/) finds a strict gain from choosing a second reading after seeing the first. If the first angle rules out a multiple of p, try the next prime. Otherwise look at another position with denominator p. Choosing it well can depend on how close the first angle was to zero. Both the best fixed rule and the best rule with feedback still approach 50%.

Give the camera more looks. For each prime just beyond the screen, try random multiples of its test position. As soon as an angle rules that prime out as a divisor, move to the next one. For a [slowly growing budget](experiments/341-budget/) of m readings this freedom improves the advantage over guessing by a factor of order log m. The gain still tends to zero when m grows no faster than a fixed multiple of the logarithm of the screen cutoff.

Try making the radius by adding the coin error of 321 to one. In [study 333](experiments/333-coins/) the exact frequency then identifies the count with probability one. A bounded average number of noisy looks still gives only 50% in the screened limit, even with unlimited waiting.

How many looks at the starting point would it take to read the **whole count**? In [study 335](experiments/335-precision/) we can recover any count from 2 through 1,024 with 99% accuracy over the coin tosses and independent uniform errors of up to an eighth of a turn. One rule needs 271 looks and waits until tick 2²⁵⁷. Choosing positions at random at launch needs only nine looks.

## Two patterns with the same distances

Number 13 slots clockwise from zero. Put identical pulses on four slots, using either row below.

| Pattern | Occupied slots | Final winding in one wave test | Cubic reading at launch |
| --- | --- | ---: | ---: |
| A | 0, 1, 3, 9 | −1 | +0.00228554 |
| B | 0, 2, 5, 6 | 0 | −0.00070792 |

Each pattern has six pairs. Measure distance by the shorter route around the ring. In both rows there is exactly one pair at each distance from one to six. You can check this by hand. The [wave test](experiments/89-homometry/) gave different final windings despite this match.

A [larger construction](experiments/358-pairs/) proves different permanent counts in continuous space. Even two short movies can miss the difference at every spacing. Their origin must be hidden and uniform, and the signals feeding each movie must start within one interval half a block wide. Three launch readings can distinguish the pair with repeated trials.

The last column uses [the first instrument](experiments/97-bispectrum/). Think of the marks as a signal around the circle. Measure the strength and phase of two waves that fit around it, one with a single cycle and one with two. Combine them with a prescribed phase offset. Cube the result and take its average, scaled by a factor of one sixth. Cubing mixes three contributions at a time, so this reading can retain information lost by counting pairs.

For a known size of at least three, this exact reading identifies **every** nonconstant binary pattern up to rotation precisely when the size is prime. Keep the direction around the ring. A mirror image can give a different answer. On a prime ring, the [proof](experiments/97-bispectrum/README.md#proof-for-the-global-reading) uses a constraint on the possible Fourier coefficients of a pattern made only of zeros and ones. The two measurements already involve every slot.

[Radcliffe and Scott](https://people.maths.ox.ac.uk/scott/Papers/reconzn.pdf#page=6) showed how counts of triples around a prime ring determine a pattern. [Keleti and Kolountzakis](https://eigen-space.org/ps/three.pdf#page=5) showed that the complete set of triple counts works at many composite sizes too. The prime condition above belongs to this particular way of reducing the information to one number.

Even triples can miss a difference. On [24 slots](experiments/96-triples/), two patterns gave the same distribution of initial velocities at a random start and any two fixed offsets. One wave finished with a clockwise turn, the other with a counterclockwise turn. Blocks of four consecutive marks occurred four times in one pattern and three in the other.

**Precision changes the answer.** The 19-slot ring has 27,594 nonconstant patterns after rotations are grouped together. All give distinct exact readings. With 16 bits spread evenly over the [chosen measurement range](experiments/97-bispectrum/resolution.csv), only 656 patterns have a bin to themselves. At 32 bits there are still 12 tied pairs.

We also [let a nonlinear wave mix two selected harmonics](experiments/98-mean/) with a different phase offset. On 17 slots we identified 5,952 of 7,710 patterns from one launch using a lookup table. Combining four launches recovered every label. Splitting 48 detector bits equally among those four readings drove the score to zero. The weakest signal occupied just two bins. The score measures this particular decoding rule.

## A memory that forgets by looking longer

[The second instrument](experiments/99-memory-ring/) uses a local rule. Start at zero. Each slot adds its own mark, zero or one, to a fraction of its left neighbor's previous reading. After seven steps each slot has heard from seven positions. Divide by what seven consecutive ones would give. Cube each result and average around the ring.

On 27 slots try these two patterns.

* A occupies 0, 1, 6, 10, 12 and 19.
* B occupies 0, 6, 7, 12, 16 and 25.

The common marks are 0, 6 and 12. The other three form an evenly spaced triangle that moves between the patterns. Look for three marks at offsets 0, 4 and 6 from any start. A has one such triple, at 6, 10 and 12. B has none.

After seven steps, keeping half the previous signal gives A a reading about 0.00011109 above B. After 27 steps they tie **for every retention fraction between zero and one**. Different triples contribute to the same powers of that fraction, and their differences cancel.

The [proof for a complete lap](experiments/100-obstructions/) gives a different boundary. On odd rings of size three or more, the whole curve of readings identifies every pattern up to rotation exactly when the size is prime or a product of two primes. Nine qualifies. Twenty-seven has three factors of 3 and fails. Even sizes work through ten. One exact reading at 1/e carries the same distinctions because no nonzero integer polynomial vanishes there. This property holds for any [transcendental number](https://web.math.utk.edu/~afreire/m400su06/transcendence%20of%20e.pdf).

At half retention, a single slot after one lap already stores the entire rotated binary word. This helps explain why an exact number can reveal so much. The final cubic average can throw some of it away.

The choice of fraction also matters. On 17 slots, keeping the inverse golden ratio (√5−1)/2 tied one pair. Raising or lowering that fraction by 0.001 separated the pair in opposite orders.

## How close can two different readings be?

Try a third instrument. At each slot take two windows of lengths s and t, both ending there. Compute the marked fraction in each window. Square the first fraction, multiply it by the second, then average over the ring. Keep every result for 1≤t≤s≤K, where K is the whole part of 2n/3 and n is the number of slots.

These readings recover all the **directed triple counts**. One such count asks how many starts have marks at the start and at two specified offsets around the ring. Equal triple counts can still hide different arrangements, as on the 24-slot ring above.

Consider any two rings whose triple counts differ. Find the largest absolute difference between corresponding readings. How small can that largest difference be? For n≥6 the [exact answer](experiments/172-precision/) is

    2/(n K² h),     h = whole part of n/3.

Allow each reading its own error. Errors strictly smaller than half that distance always suffice to recover the count table. At equality two different tables can explain observations halfway between their readings. On 27 slots, K=18 and h=9, so the threshold per reading is 1/78,732.

The [hardest pairs](experiments/178-nearest/) always consist of a ring and its mirror, allowing a shift. One example puts just three marks at 0, h−1 and K−1. Reversing which slots are filled gives another example.

**If three does not divide the length, those are the only two pairs.** If n=3h there are exactly φ(h) pairs, where φ(h) counts the positive integers smaller than h that share no factor with it except one. Count each unordered pair once and identify rotations.

| Slots | Closest pairs up to rotation | Possible numbers of marks |
| ---: | ---: | --- |
| 16 | 2 | 3, 13 |
| 25 | 2 | 3, 22 |
| 27 | 6 | 3, 6, 12, 15, 21, 24 |
| 40 | 2 | 3, 37 |
| 50 | 2 | 3, 47 |
| 75 | 20 | 3m with 1≤m<25 and m coprime to 25 |
| 137 | 2 | 3, 134 |

Why do 25 and 27 behave differently? Both are powers of primes. At 27, a step of nine slots divides the ring into nine groups of three positions. Exactly two such groups are partly filled. Choose a step around the nine groups that eventually visits them all. The six choices are 1,2,4,5,7,8. These give six different ways to place the full groups. The [rule for multiples of three](experiments/188-columns/) gives one pair with 3m marks for each m from one to h−1 that is coprime to h. At 25, no equal division into thirds is possible.

## How the classification covers every length

1. **Measure the gap.** The [window calculation](experiments/172-precision/) fixes the smallest positive distance. At that distance, only one of the readings used in the reconstruction can differ. The [mirror argument](experiments/178-nearest/) then fixes the change in every triple count under reflection. This step works even at eight slots, where an intermediate frequency comparison vanishes.
2. **Separate the case n=3h.** There the [three-position groups](experiments/188-columns/) explain all the extra pairs. Otherwise multiplying slot numbers by three simply permutes the ring. In those coordinates the comparison becomes the one for marks at 0,1,5.
3. **Group positions with a common remainder.** The [prime case](experiments/180-witness/) and [larger prime powers](experiments/197-powers/) gave the first restrictions on counts in these groups. The [smaller prime powers](experiments/211-smallpowers/) needed more checks. At powers of 17 and 19 an initial test left unexpected possibilities, excluded by a [separate argument after scoring](experiments/211-smallpowers/README.md#separate-repair-after-seeing-the-data).
4. **Look inside the groups.** At 50 slots group opposite positions into 25 pairs. Adding one to each count still passes the comparison with the mirror. Giving even and odd positions opposite signs detects the extra marks. The [general argument](experiments/216-products/) covers any prime power pᵉ≥23 dividing n with p≥5. Other versions cover a factor of [16](experiments/218-evenpowers/), [17 or 19](experiments/222-shortpowers/) and [7, 11 or 13](experiments/224-mixedroots/).
5. **Check what remains.** Any remaining length divides 40. A [search on even and odd sites](experiments/228-halves/) covers all four possibilities from eight through forty. The two-pair result holds at every one.

## Can a short reading predict the wave?

Yes, for one early signal. We [launched the raw slot patterns](experiments/101-contact/) and watched the spatial average of one component of the wave. For the 27-slot pair, the first unequal triples fit inside seven slots. Giving those triples equal weight predicts that A's average falls below B's when waves from the ends overlap. With slot width 1/16 at time 0.1875, the prediction for A minus B including damping was −5.39937 × 10⁻¹¹. We measured −5.39860 × 10⁻¹¹ on the finest grid. Wider slots gave a wrong sign in a later comparison.

For one restricted family we can [predict winding through tick 2,100](experiments/193-forecast/) from thirteen readings using windows no wider than ten. Each group consists of three marks at offsets 0,2,6 or 0,4,6. Group starts must be 11 to 18 slots apart. With the fixed launch and grid of [148](experiments/148-mixed/), the sharp error threshold at width ten is 1/(300n) for n≥69. At 137 slots that is 1/41,100, over a thousand times the error allowed when recovering the full triple table on an unrestricted ring.

For arbitrary placements the final winding remains a separate question. For new pairs with identical distance counts, can we predict which wave will end with more turns? A useful test would fix the rule in advance, repeat it after reflection and at several strengths, and check a finer grid. The score should include ties and wrong signs.

## What if we can see the brightness of every arrow?

Give each slot a complex arrow. Measure the squared length at every slot and the power in each Fourier mode around the ring. Keep all the labels. Join the arrow tips in order by straight lines and count the turns of that polygon around zero. Even if all the tips stay away from zero, a connecting line can pass through it. Then the winding is undefined.

On six slots take the arrows

    1, 3Z, iZ, 1, −3Z, −iZ

where Z has length one. Turning Z preserves all the readings. At even Fourier frequencies the four moving terms cancel. At odd frequencies the two fixed terms cancel, so Z only rotates the sum. The polygon makes no net turn at Z=(3+4i)/5 and one turn at Z=(−3+4i)/5.

[Study 274](experiments/274-shifts/) shows that **prime length guarantees a finite list of states**, counting a common rotation of the arrows as the same state. At every composite length some lists are infinite. Even on a prime ring with at least three slots, matching powers can hide a different turn count.

Finite can still mean many answers. At [13 slots](experiments/276-lag/), one pair of power lists gives 64 states. Their winding counts run from −2 through +3, with 2, 10, 20, 20, 10 and 2 states respectively. One large arrow dominates. For each pair of slots equally far from it, two small arrows can fit the same sum in two ways. Counting these choices gives the numbers above.

Now let each arrow interact with its two neighbors by the linear Schrödinger equation of [study 275](experiments/275-movie/). With no hopping phase, **odd length** gives a stronger guarantee. At n slots, n images half a time unit apart, together with the Fourier powers, recover the whole signal up to that common rotation. This works at nine slots as well as thirteen.

At eight slots two signals can agree in every image forever while starting with zero and two turns. To make the second signal, reflect every arrow across the real axis and reverse the arrows at odd slots. This keeps all the images the same. It swaps certain Fourier powers, so the ambiguity survives when those pairs already agree.

What if we can only photograph the slots? On an odd ring with at least three occupied Fourier modes, [three pictures](experiments/280-snapshots/) suffice even without measuring the powers of those modes. Start at time zero and take a second picture after a fixed short wait. Use the two pictures to pick the third time. [Two pictures can fail](experiments/282-twoframes/) even if we choose when to take the second after seeing the first. When the first picture is perfectly uniform, the second can still leave zero and nonzero winding possible.

[Waiting and guessing](experiments/286-horizon/) cannot remove the risk. Pick a pure state uniformly at random. For any fixed waiting limit, even an observer who can randomize when to take the second image still has a positive chance of getting the winding magnitude wrong. This holds away from resonance. At three through six slots the bound persists even if we lift the waiting limit. The proof gives no numerical estimate of the risk.
