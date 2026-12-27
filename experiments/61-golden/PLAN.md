# 61 · Can a breathing cloud select the golden angle?

Set these rules before the trajectories. A compact cloud rotates many times during one expansion and contraction. Does the direction at successive maxima advance by an angle common to clouds of different charges? The question suggests the golden angle G = (3 − √5)/2 turns. We test the positive directed angle and, separately, the reverse angle 1 − G. Do not choose orientation separately for each trial.

## Alternative prediction

Use the compact profiles of [16](../16-profiles/) and the radial equations of [17](../17-radial/). For a profile with parameter w and time step d the background rotates at angular frequency Ω = 2 asin(wd/2)/d. Before evolving each cloud, calculate its weak radial vibration frequency σ by the independent linear boundary problem of [37](../37-spectrum/). Two independent frequencies predict Ω/σ **whole and fractional turns** per amplitude peak, with no fit to the trajectories. We expect this ratio to vary with the profile. The fractional part can wrap many times in a small range of charge.

Use w = 0.982, 0.984, 0.986 as reference cases. The other two equally spaced choices, 0.983 and 0.985, are held out from the earlier frequency table in 37. Judge the same rules on those new choices. Keep w fixed across grids and report the resulting charge changes. Nothing in the launches, frequency computation or peak detector uses the target angle.

## Nineteen launches

* Main grid h = 0.25, d = 0.1, radius 448. Fine grid h = 0.125, d = 0.05, same radius. Use a damping coefficient that rises from 0 at radius 240 to 0.6 at the wall as the fourth power of fractional depth. In the wide test expand to radius 704 with the same start and end damping values.
* All five profiles on both grids start with a phase push k r²/(100 + r²) as in 17, k = 0.0002. For each held-out profile on the main grid repeat with k = −0.0002, k = 0.0008, with the original push in the wider box and with a second push at time 42,000. This second push rotates both stored v layers by 0.01 r²/(100 + r²), preserving their adjacent-layer charge. Run to time 110,000. Add one main-grid unpushed control at w = 0.984 through 20,000. Require absolute error in total charge plus absorbed charge below 10⁻⁷ of launch charge.

## Detect peaks without a phase target

Measure complex v at the center by even extrapolation. Every two time units record its magnitude and unwrap the central phase by principal steps. Flag magnitude below 0.05 or a step outside (0, 0.9π). Starting from these samples, smooth the **magnitude only** with a Hann window extending 80 units on each side. Find all local maxima with a full window, refine their times by quadratic interpolation of three points and linearly interpolate the unwrapped phase. Repeat with a 48-unit half-window. Also repeat the 80-unit test using only every fourth sample, subtracting the known unit angular frequency before unwrapping and restoring it afterward. Save this coarse complex trace and all three peak series.

Use the last 144 peak intervals starting no earlier than time 20,000, and the final 36 as a stability check. For the extra-push runs use only the last 36 after time 62,000 for the late comparison. Flag a window as unresolved if too short, if any spacing is outside 250–700 or any peak-to-peak interval lacks a dip of at least 2 × 10⁻⁷ below the lower peak. Do not delete individual peaks in a window to improve regularity. Check that the unpushed record has no resolved breathing signal.

## Tests that could fail

1. Compare **mean unwrapped turns per peak**, computed from the two endpoints, with Ω/σ. Require error below 2° per cycle on both grids at all five profiles for the main push, also in the last 36 intervals. Report individual-step scatter and sensitivity to disturbance and detector. Separately require a common directed golden step within 2° in every main test, with both detector variations, for a candidate. Also compare 3/8, 5/13 and √2 − 1 turns. A single near hit is insufficient.
2. Check the actual accumulated phase at lags 1 to 144 from the start of each 144-cycle record. Report successive best returns, including whether 8, 13, 21, 34, 55, 89 and 144 set new records. Compare with G and exactly 137.5° = 55/144 turns. The latter returns after 144 cycles. Resolve these two values only if both the mean step and the accumulated phase show less than half their respective separation under grid and detector changes. Quantify the equivalent peak timing precision at Ω. Include synthetic angle sequences with known answers as a measurement control.
3. In each extra-push run compare the last 36 intervals before the second push, the first eight wholly after it and the last 36 against the same unpushed continuation. Count a displacement if the early mean differs by over 5° per cycle. Require the late mean to return within 2° of the matched control and its own pre-push value, in **unwrapped** turns. If no displacement or the peaks become unresolved, there is no recovery verdict. A change in phase origin alone is insufficient. A collision follow-up for a preferred angle requires a stable common candidate that also survives the held-out and recovery tests.

This design tests finite radial evolutions with weak disturbances. A match with a rounded number cannot establish an exact irrational constant or a relationship with electromagnetism.
