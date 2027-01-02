# Can we remove the launch weight sensor?

Experimental construction · [Original four samples](ONE_VIEW.md) · [Lower-weight samples](SAMPLE_COST.md) · [Reference condition](REFERENCE_ORDER.md) · [Verifier](blank_stock.py) · [Control](blank_prefixes.py)

**Yes, if the source has a fixed number of slots and preserves the empty ones.** A heavy particle and a light one each use one slot. No launch weight, individual species counts or preparation event totals are given to the observer. The observer still needs a way to register each local weight drop and its chamber of origin.

Let N=i+a+b+c be the population, W=i+a+2b+2c the arithmetic reading and M≥1 a fixed capacity in particles. Each slot holds one input or one distinguishable blank. Therefore E=M−N blanks accompany a run. The source must supply actual blanks. A receiver cannot infer a blank from a quiet slot during asynchronous delivery.

## The same history has a second total

In the original chambers let the final visible drops be

    l=2i+b       r=2a+c       s=i+2b+3c       t=a+3b+2c.

Their ordinary sum gives 3W. A **different** total measures population.

    4l+4r+s+t = 9N.

Give each blank nine credits. Wait until the four weighted counters and the blank credits sum to 9M. All contributions are positive, so even one missing event prevents an early answer. Then obtain W from the ordinary sum and apply the original inverse. The factors are forced up to common scaling by the invertible four-row matrix once the desired total is N. Unequal weight and equal population are compatible. An I and a B each contribute nine credits but their ordinary drop sums are three and six.

## A smaller target

The [lower-weight preparations](SAMPLE_COST.md) allow only II in the first two chambers and BB plus II in the last two. They give

    p=a       q=b+c       r=2i+b       s=2i+c.
    4p+7q+r+s = 4W
    4p+3q+r+s = 4N.

Give each blank four credits. The target is 4M. No arithmetic weight measurement is needed even for inversion. Set i=(r+s−q)/4 and recover a=p, b=r−2i and c=s−2i. On input (1,2,3,4) the four counts are (2,7,5,6). They give W=17 and N=10. At capacity 12 two blanks bring the slot total from 40 to 48.

The verifier checks 4,802 inversions. The control independently derives the counts from the prepared chambers and explores 35,010 progress vectors including partially delivered blanks at M=4.

## What the blanks buy

This is a way of preparing the missing information. It is not a way of discovering that the sender has no more particles. In the fixed tray each occupied slot displaces a blank. Adding an input can therefore **remove** a resource, breaking the smaller-run argument. If an empty slot is forged for a missing particle, the reader can certify the wrong packet. If it remains genuinely missing, the reader waits. An intentional zero is the fully blank tray.

The source still supplies complete copies, stock transformations and separation into channels. A single physical specimen is a different assumption. A local realization of the credit test also has to pay for counting and for turning the observed drops into usable signals.
