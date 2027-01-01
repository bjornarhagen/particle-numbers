# Can an entire color history hide a sum?

**Experimental follow-up · 1 January 2027** · [Moving numbers](README.md) · [Sources](../../SOURCES.md#modular-circles) · [Checker](circles.py)

A point moves around a square grid. You see just one color at a time. Could you tell which point it was, predict the next color, or recover the ordinary number it represents?

On a grid of width **2026**, there are always two possible starting points, even if you watch forever. Both give the same number. At **2027**, three readings reveal the point. At **2028**, four points remain possible forever, and they disagree about the number. Three readings predict the entire future in all three cases.

## Try two points

Wrap both coordinates and all calculations modulo n. Label (x,y) with color q = x²+y². Use the [two-cell model's](MATH.md) number S = x+y, now modulo n. We chose the motion (x,y) → (1−y,x), a quarter turn followed by one step right. This is a separate comparison model. The original picture supplied only the coloring.

| Width | Starting point | Four readings, then repeat | S |
|---:|---|---|---:|
| 2026 | (1,0) | 1, 2, 1, 0 | 1 |
| 2026 | (1014,1013) | 1, 2, 1, 0 | 1 |
| 2028 | (1,0) | 1, 2, 1, 0 | 1 |
| 2028 | (1015,0) | 1, 2, 1, 0 | 1015 |

## What the readings determine

Write q₀ through q₃ for four successive colors. The positions after the start are (1−y,x), (1−x,1−y) and (y,1−x). Expanding the squares gives

    2y = q₀ + 1 − q₁
    2x = q₁ + 1 − q₂
    2S = q₀ + 2 − q₂
    q₃ = q₂ − q₁ + q₀.

These are exact modular identities. In general two adjacent readings do not suffice. At 2027, (1,0) and (−1,0) both give 1, 2. Their third colors are 1 and 5. Even one reading plus knowledge of the update leaves 1,015 possible successors to color 1.

**Two readings two ticks apart suffice for S whenever four does not divide n.** For odd n we divide by two modulo n. For n=2h with h odd, the equation gives S modulo h. Choose between its two lifts using S ≡ q₀ modulo 2, since each integer has the same parity as its square. A single color cannot recover S in general because negating a point preserves the color.

**What can never be seen?** If n is odd, the first two equations recover both coordinates. For n=2h any other candidate differs by adding h to one or both coordinates. Each such shift changes the initial color by h² modulo n per shifted coordinate. This is h for odd h and zero for even h. The first two equations then guarantee the remaining colors agree.

| Grid | Invisible shifts, always including (0,0) | What remains of S |
|---|---|---|
| Odd | Only (0,0) | All |
| Twice an odd number | Also (h,h) | All |
| Multiple of four | Also (h,0), (0,h), (h,h) | S modulo h |

For the last row, (h,0) changes S by h. No longer wait repairs that loss. This also proves the table for composite widths without any numerical approximation.

## Can the readings survive arithmetic?

Use coordinatewise addition. Under two-cell convolution

    (x,y) ∗ (r,s) = (xr+ys, xs+yr),

the number S adds and multiplies correctly. Each set of invisible shifts is closed under addition and under multiplication by any pair. In the middle row (h,h) times (r,s) gives either (0,0) or (h,h), according to the parity of r+s. For the last row every coordinate stays a multiple of h. So the three-color records support unambiguous addition, subtraction and multiplication of their underlying classes. The same shift argument works with a minus sign in the first coordinate, since −h=h.

There is a further distinction. One color alone multiplies under that **minus** law, complex multiplication. It fails to add. At 2027, adding (1,0) to (±1,0) gives colors 4 and 0 from identical input colors. Under the **plus** law even multiplication fails for color alone. Multiply (1,1) or (1,−1) by (1,1) to get colors 8 or 0.

If the two inputs have sums S,T and colors a,b, their convolution has color

    ab + (S²−a)(T²−b).

The correction is 4xyrs. The combined reading of sum and color therefore handles multiplication. It still loses information for addition. At 2027, add (1,0) to either (1,0) or (0,1). Both second inputs have sum and color 1, but the resulting colors are 4 and 2.

**What did we supply?** We selected a sensor, an origin, a motion and a clock. In particular, two steps reach (1,1) minus the input. The cross term points in precisely the direction that measures x+y. With no displacement every color stays constant. A different displacement (c,d) in the update (c−y,d+x) measures (c−d)x+(c+d)y after two steps, up to the same factor of two and a known constant. The sum direction was built in. This is a test of what remains observable, with no evidence of a speed advantage or of spontaneous arithmetic.

## Beyond a four-step cycle

Let z be the coordinate column, and move by z′ = Az+b, where A has rows (u,−v) and (v,u). Put m=u²+v² and B=b·b. Then for **every modulus**, even if A is singular,

    q₃ = (m+2u)q₂ − m(1+2u)q₁ + m²q₀ + (1−m)B.

Indeed wₜ = qₜ₊₁−m qₜ−B = 2 bᵀA zₜ. Substitution and A²−2uA+mI=0 give w₂−2u w₁+m w₀ = 2(u−m)B. Expanding gives the formula. The rows taking z₀ to (w₀,w₁−2uB) are 2bᵀA and 2bᵀA². Their determinant is −4mvB. If it is invertible modulo n, the point can also be recovered. This is a sufficient condition.

Change the first coordinate to 1−y+x² and keep the second x. Starting at zero on 2027 now gives 0, 1, 5, 20. The quarter-turn rule predicts 4. The sensor alone does not determine the prediction rule.

## Replay

Run `python3 -B circles.py` here with Python 3.12, NumPy 2.3.5 and assertions. The checks cover every point on four grids in blocks of 48 rows, all observation classes at widths 2 through 32 and 54,756 predictions on six affine laws at widths 2 through 14. These are internal checks of the written argument.

| Width | Points of color zero | Distinct successors of color 1 |
|---:|---:|---:|
| 2026 | 4050 | 507 |
| 2027 | 1 | 1015 |
| 2028 | 1924 | 402 |
| 2029 | 4057 | 1015 |

The count of zeroes follows a different rule from the loss of the sum. At 2027, −1 has no square root, so only the origin has color zero. At 2029 it does, giving two lines through the origin. Both grids are odd and give full recovery. A striking change in the picture need not change the arithmetic we can read.
