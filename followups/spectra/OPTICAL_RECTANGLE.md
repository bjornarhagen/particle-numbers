# A false pass from using the same measurement twice

Experimental · [Two-branch test](OPTICAL_CLOSURE.md) · Synthetic example · [Verifier](optical_rectangle.py) · [Control](optical_rectangle_check.py)

Suppose several measured wavenumbers share an unknown additive offset. A new branch F₈ for 8 → 4 supplies a test that cannot be rescued by changing the offset. We already have B₃, B₄, B₈ for transitions to 2 and P₈ for 8 → 3. The two paths from 8 down to 2 give

    P₈ + B₃ = F₈ + B₄.

Both sides contain two readings, so a common offset cancels. Both sides also omit the direct edge B₈, which is the same reading in the two triangles. Assign all wavelengths an independent fractional tolerance η. If the two sums are a,b > 0, their reciprocal-wavelength intervals meet exactly when

    η ≥ |a−b|/(a+b).

## A third view can still disagree

Use ideal spacings B₃ = 1, B₈ = 27/16, P₈ = 11/16 and B₄ = 27/20. Keep copies separate for all these transitions. Only for 8 → 4 cross the copies, adding 1/64 to the ordinary value 27/80. Every check using just the first two series still passes.

* The two paths together need **1/217 ≈ 0.461%** adjustment.
* Compare each path separately with B₈. Allow the two inferred offsets to agree while letting the single reading B₈ move independently in the two checks. This only needs |a−b|/(a+b+2B₈) = **1/433 ≈ 0.231%**.

The second calculation passes at 0.25% by assigning inconsistent values to a shared measurement. One joint fit prevents this error. The control computes the feasible intervals directly. No third series was measured in the stellar files.
