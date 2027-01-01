# Can four colors tell the time and recover two numbers?

**Experimental follow-up · 1 January 2027** · [Earlier grid model](CIRCLES.md) · [Checker](phase.py) · [First arrival in the network](ARRIVAL.md)

**Four readings of one color sensor suffice without knowing the launch tick.** Prepare a shifted copy of the input. Both points follow the same motion. Their separation rotates every tick and tells the observer which part of the cycle it has seen. At the widths specified below the same four colors recover the two readings x+y and x−y that preserve addition and two-cell convolution. This works modulo 2026, 2027 and 2029. At width 2028 it works modulo 1014. One extra bit restores the missing distinction.

The cost is a correlated second point, a known offset, common stepping and a choice of which channel to sample first. No absolute time is supplied, but we deliberately embedded a rotating reference. This is a separate modular model. It does not solve the timing problem of the bounded force network.

## Why one point fails

Write J(x,y)=(−y,x), T(x,y)=(1−y,x), Q(x,y)=x²+y². Compute modulo n. Observing the launch (0,0) one tick late gives the same entire future as observing (1,0) immediately. The numbers x+y at launch are 0 and 1. Even observing both coordinates from then on cannot undo the ambiguity.

There is a stronger obstruction. If a phase-independent reading respects addition, it gives the same value to 0 and T(0)=(1,0). This latter point is the multiplicative identity for convolution. If the reading also respects multiplication, every point must map to zero. Even a nonunital additive and multiplicative reading cannot escape this argument. Merely watching more unknown points together still permits shifting every launch by a common tick.

## The new preparation

Prepare A=X and B=X+v with v=(3,2). Observe both now and again two ticks later. Equivalently, to use one sensor at four successive ticks, prepare B one tick behind, at T⁻¹(X+v), and alternate A, B, A, B starting whenever the observer arrives. Every point uses the same T. The four readings in either design are

    p = Q(U)          q = Q(U+w)
    r = Q(T² U)       s = Q(T²(U+w))

where U=TᵗX, w=Jᵗv and t is the unknown delay modulo four. T⁻¹(x,y)=(y,1−x). The relative delay is prepared algebraically. It does not require running time backward.

Let S(x,y)=x+y, D(x,y)=x−y and (a,b)=(S(w),D(w)). Since T² U=(1,1)−U, subtraction gives

    p+2−r = 2 S(U)
    q−s−p+r = 2a
    q−p−13 = a S(U) + b D(U).

The last identity is the cross term in a squared distance. The 13 comes from 3²+2².

| Delay t | a | b | Signature 2a |
|---:|---:|---:|---:|
| 0 | 5 | 1 | 10 |
| 1 | 1 | −5 | 2 |
| 2 | −5 | −1 | −10 |
| 3 | −1 | 5 | −2 |

Assume the signatures are distinct modulo n and 5 is invertible. The second equation identifies t. Set h=n/gcd(2,n). The first equation gives S(U) modulo h. When n is twice an odd number, choose the lift modulo n with parity p, since squares preserve parity. The last equation now gives D(U) at the same modulus. Undo the observed delay by applying (S,D) → (1−D,S−1) exactly t times. This inverts the forward action (S,D) → (1+D,1−S).

**Worked example.** On width 2027 take the sensor record (2,25,4,25). Its signature is 25−25−2+4=2, so the delay is one tick. The current sum is zero. The third equation gives −5 D(U)=25−2−13=10, hence D(U)=−2. Undoing one tick gives the launch readings S=3 and D=−1, consistent with X=(1,2). Signed values here denote residues.

The recovered launch readings give two arithmetic perspectives on one point. Under coordinatewise addition both add. Under (x,y)∗(u,v)=(xu+yv,xv+yu) both multiply. These are the familiar two Fourier coordinates. Neither arithmetic requires a new sensor setting. On even grids their parities must agree. The observer performs conventional arithmetic to recover them. This is a recovery test, with no speed claim.

## Why four and why (3,2)?

For these two copies **every fixed schedule of three individual readings fails even for S**. Choose the copy sampled at least twice as the primary. Make its current position Y identical for delays 0 and 2. The other copy is currently Y±v with opposite signs in the two cases. This argument also covers the staggered version because sampling its second copy at relative time k is equivalent to sampling the simultaneous version at k−1.

If the other copy is read once at relative tick k, choose Y=T⁻ᵏ(0) or T⁻ᵏ(0)+Jv. At that reading its squared distances agree between the cases. In the first choice the two vectors are opposites. In the second they are common rotations of Jv+v and Jv−v, which have equal norm by orthogonality. If there is no such reading take k=0.

For the simultaneous preparation, the two possible primary launches are Y and (1,1)−Y. If the primary was B, subtract v from both to obtain the A launches. Their sums differ by 2(S(Y)−1). The choices of Y change that difference by 2S(Jv)=2. For n>2 at least one choice gives conflicting sums. This lower bound concerns fixed schedules and this preparation. Adaptive or combined measurements have different costs.

The offset was designed around the test grids. For general v=(c,d) the four signature labels before doubling are ±(c+d) and ±(c−d). We selected 5 and 1 because each is a unit at every benchmark width and all four doubled labels differ. Solving gives (3,2). At 2028 the checker exhibits conflicting readings of S or D modulo 1014 for every one of the 25 integer offsets with both coordinates of magnitude at most two, for this four-reading pattern. This is a finite minimality result in maximum coordinate size. For example (2,1) introduces a coefficient of 3, which divides 2028. Widths such as 2025 require a different design.

## One bit at width 2028

For n divisible by four let h=n/2. Changing the launch by (h,0) leaves all square colors unchanged, including the shifted copy, since 2h and h² both vanish modulo n. This remains true after any number of steps. More generally, polynomial transformations with integer coefficients preserve congruence modulo h. Measuring only these squared norms modulo n after such transformations cannot recover the missing distinction.

The possible shifts in each coordinate are 0 and h. Shifting either coordinate by h changes **both** S and D by h modulo n. Thus the missing distinction requires at least one bit. To supply it measure p and r internally modulo 2n, transmitting their ordinary residues and just the XOR of their two high bits. For even n the lifted square is well defined on coordinates modulo n. If the XOR is e, then

    S(U) = ((p+2−r+n e) mod 2n) / 2.

This uses two higher-precision measurements even though only one extra bit is transmitted. Recover D(U) and invert the delay as before, now modulo n. This restores the two arithmetic readings. It still permits two different points with both coordinates shifted by h.

## Negative controls and replay

If the sensor cannot identify which copy it sampled first, the four-tick alternator can fail forever. The launch (−2,−2) produces the repeating record (8,1,18,1) with A first. Starting that alternator one tick later produces the same stream as the launch (0,1) starting with A. Their launch sums differ. Channel selection is part of the design.

Run `python3 -B phase.py` in this folder with NumPy and assertions enabled. The code checks small grids, all 512 ordered three-sample schedules per tested width, the smaller offsets and the negative controls. It directly simulates the alternating detector for all 65,772,120 launch-phase combinations on widths 2026 through 2029. The decoder evaluates same-phase batches for convenience. The equations work on a single record and use no other point as input. The grader knows the launch and phase. The decoder receives only the width, colors and, in the higher-precision test, the extra bit.

These are internal checks of the written arguments. The offset search and controls are exploratory. No priority or physical implementation claim is made.
