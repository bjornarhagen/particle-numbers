# Two waits that must balance

[Wave clock](README.md) · [Method credits](../../SOURCES.md#wave-clock)

**A ring wave starts at two turns. One eighth of a revival later it reads five. What must it read at three eighths?** Under the unit-amplitude assumption below the only answer is **minus one**. The wave must also have a zero somewhere on the ring at exactly one quarter of the revival. This is a relation between measurements at different times. The initial integer alone would not predict the five.

## Precise statement

Let u be a continuous map from the circle into the complex numbers with |u|=1, of winding n. Write e(x)=exp(2πix) and let T_t multiply the jth Fourier mode by e(−tj²). Count counterclockwise turns as positive as x increases. Amplitude means absolute value. Time is measured in revival periods and position in turns. At the rational times here this operator is a finite sum of translations. Define W_t as the winding of T_t u when that curve avoids zero, and let G_t be its minimum absolute value.

1. W at 1/8 and 3/8 is defined at both times or neither. When defined their sum is 2n.
2. Both G values are at least G at 1/4. If the latter is positive, both W values equal n.

No condition is imposed on intermediate times. No normalization is applied during evolution. The proof needs equal starting lengths.

## Proof of the balance

At a moving position x write a,b,c,d for u at x, x+1/4, x+1/2, x+3/4. For t=1/8 or 3/8 put λ=e(−t). The first evolved value is

    [λ(a−c) + b+d]/2.

Cycle the letters for the other three values. On odd modes the first term supplies λ and the second vanishes. On even modes the first vanishes and the second gives the required sign. This proves the operator identity on the Fourier basis and by uniqueness gives its continuous representative.

Multiply the four evolved values and divide by abcd. As x runs from 0 to 1/4 the product closes, since the endpoints differ by a cyclic permutation. Its winding is W_t−n. Each arc supplies its own phase change, and the four changes add up to the full journey.

Write σ=−1 for the first time and +1 for the other, so λ²=σi. Let

    s=|a−c|²/4,   r=|b−d|²/4,   Z=ac/(bd),
    D=1−s−r,      H=s(1−s)+r(1−r).

Unit magnitude gives (a−c)²=−4acs and (a+c)²=4ac(1−s), with the same identities for b,d. Pairing opposite outputs makes the ratio

    [(1−r)+σi s Z] [(1−s)+σi r/Z]
      = D [1−σ(s−r) Im Z] + σi H Re Z.

The square bracket multiplying D is nonnegative. If it vanishes, |s−r|=1, so D=H=0 already. Thus the two products vanish on exactly the same four-point orbits. Their individual zeros may occur at different positions.

When defined, the bracket is strictly positive. Deform it linearly to 1. This keeps each ratio closed since cycling swaps s,r and conjugates Z. It cannot hit zero since it only rescales the real part by a positive factor. The resulting two curves are complex conjugates. Their winding changes are opposites, proving the first statement.

## Why a readable quarter is stronger

At a quarter the first value is e(−1/8)(a+i c)/√2. The two opposite amplitudes squared are 1±Im(c/a). Let g=G at 1/4. If g=0 the amplitude inequality is automatic. Otherwise Re(c/a) has one strict sign around the entire circle and magnitude at least

    η = √(1−(1−g²)²).

Split the launch into its even and odd parts under translation by half a turn, E=(a+c)/2 and O=(a−c)/2. The larger part has magnitude at least √((1+η)/2), and the smaller has magnitude at most √((1−η)/2). The same part dominates everywhere. The difference between these bounds is g.

At either eighth the output is E shifted by a quarter plus λO. The two terms still obey those bounds, so the amplitude is at least g. Shrinking the smaller term to zero cannot change winding either at launch or at the eighth. Translation and multiplication by a fixed phase also preserve it. This proves the second statement.

## A wave giving 2, 5, undefined, −1

First make one loop. On a quarter interval trace the following rectangle in (h,w), with equal lengths of the parameter interval for each leg. Here the path parameter is spatial position.

    (0,0) → (0,1/4) → (1/4,1/4) → (1/4,0) → (0,0).

Give a,b,c,d the phases in turns

    w/2+h,   −w/2+h,   w/2−h,   −w/2−h.

Each sector starts and ends at the same lifted phase zero. Thus the launch is continuous with winding zero. Now s=r=sin²(2πh), Z=e(2w), and the ratio above becomes

    cos(4πh) + (σi/2) sin²(4πh) cos(4πw).

At one eighth this runs from +1 to −1 above the real axis and returns below it. At three eighths it runs the other way. The two legs with h fixed contribute nothing. The changes are +1 and −1. Fit three copies into the quarter interval to triple them. Multiply the launch by e(2x) to add two to every defined reading. Indeed completing the square gives

    T_t(e(mx)u)(x) = e(mx−tm²) (T_t u)(x−2mt)

for any integer m. This preserves zeros up to translation. The quarter must be unreadable by the preceding bound.

## Four independently selected waits

Take a fresh launch of winding zero. For odd q in {1,3,5,7} the Fourier multiplier at q/16 repeats every eight modes. Fourier inversion on those eight values gives

    T_(q/16) u(x) = Σ_j c_j u(x−j/8)
    c_j = (1/8) Σ_k e((2jk−qk²)/16),

with both indices running from 0 to 7. The program uses the equivalent doubled sum in k. This is the [finite translation rule](../../SOURCES.md#wave-clock). Check it on e(mx) by summing the geometric series in j.

Split the ring into eight equal sectors numbered from zero. As x traverses the first sector, set the eight launch values at x+j/8 to

    (a,1,a,1,b,1,b,1),   a=e(w+r),   b=e(w−r).

To write one positive turn at p/16 alone, let L=(p−5)/16 and R=(p−3)/16. Follow this path in (w,r) by straight segments of equal spatial duration, including any stationary segment.

    (0,0) → (L,0) → (L,3/16) → (R,3/16) → (R,0) → (0,0).

Every sector returns to phase zero with no net turns. To see what happens after waiting, the coefficients of a in sector order are

    c_j+c_(j−2) = (1/2, A, 1/2, 0, 1/2, −A, 1/2, 0),
    A=e(−q/16)/√2.

In the sum, k=2,6 drop out and k=0,4 give the even entries. The four odd terms give Re[(1−i)e(j/8)] e(−q/16)/2 for odd j, and cancel for even j. The b coefficients shift this list by four. A constant launch stays constant. Hence the outputs are

    four copies     e(w) cos(2πr)
    two copies      1
    remaining pair  1 ± ρ e(w−w_q),   ρ=√2 sin(2πr),   w_q=(q−4)/16.

All eight curves start and end at 1. Their windings add. The cosine stays positive and w returns to zero. In the remaining pair the displacement from 1 grows along a ray, sweeps counterclockwise, then shrinks. Only w_p is strictly between L and R among all w_q and w_q+1/2 modulo one. The radius on the sweep is √2 sin(3π/8)>1. Thus only for q=p does one curve cross the negative real ray. It goes downward once, giving +1.

Reverse the path to negate the count. Concatenate paths inside the first sector, keeping the seven matching sectors aligned. Each path contributes its own counts. An empty list gives the constant wave. This proves the four choices can be prescribed independently.

### What protects the sampled count?

The two radial legs miss cancellation by at least sin(π/8), from the angular spacing. On the sweep the pair stays at least √2 sin(3π/8)−1 > 0.3065 from zero. The four cosine outputs stay at least cos(3π/8) from zero.

The demo divides each leg into 48 steps. In one step the total variation of either changing launch phase is at most 1/(4·48) turn. At any output the sum of absolute translation weights is at most √8 by Cauchy–Schwarz and the unit Fourier multipliers. Thus every point in one step stays within √8·2π/(4·48) < 0.093 of its starting value. The entire arc and the straight chord lie in a disk missing zero. The principal phase increment therefore counts the correct change in exact arithmetic. The floating-point runs are consistency checks.
