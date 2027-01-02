# Reproducing Particle Numbers

[Overview](README.md) · [Study index](EXPERIMENTS.md) · [What is included](ATTRIBUTION.md#data-omissions)

Run commands from the project root. To watch the offline replay, open [index.html](experiments/03-twist/index.html) in a local browser with [traces.js](experiments/03-twist/traces.js) in the same folder. No server or Python installation is needed for the replay.

## Two small checks

With Python 3.12, both commands below use the standard library.

```sh
python3 -B verify.py --quick
python3 -B run.py 291
```

The first reads saved data. Look for 02 and 03 in its output. It checks two reconstructed mergers, the 432 starting lengths, three mesh sizes, paired disturbances and replay endpoints. It does not re-integrate the wave equations. The second generates three tables in a new folder under `build/`. Compare its `twins.csv`, `views.csv` and `bounds.csv` with [the originals](experiments/291-eyes/). The runner prints the directory it used.

## Check the saved results

The reference environment used Python 3.12 and NumPy 2.3.5. Allow substantial time for all 671 checks. Some individual studies take several minutes on one core and may print nothing while they run. Use a Python 3.12 installation for `python3` below.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -B verify.py
```

Run without `-O` and leave `PYTHONOPTIMIZE` unset. A nonzero exit status indicates a failed check or runtime error. After the last check the program prints a summary for **671 studies**, including the model parts of 141 and 164. The runner explicitly skips 62, 64, 215, 219, 220 and 223. These have [source notes only](ATTRIBUTION.md#data-omissions). The edition also reconstructs the ordering in [80](experiments/80-pairs/), calculates its own starting heights in [105](experiments/105-spectral/#public-reproduction) and uses a rounded model mass in [235](experiments/235-sound/).

The checks can succeed when a forecast failed. They check that the records agree with calculations or assertions in the code. Some rely on summaries of earlier trajectories. See [longer replays](#longer-replays) for additional work needed to check those premises. Neither a passing check nor a formal lemma verifies an entire study.

## Regenerate a study

Use `python run.py N` with an included study number from 1 to 677. The runner stages source and required earlier inputs in a fresh directory. The files in `experiments/` are the reference copy. **Running a study driver directly inside that copy can overwrite its tables.** Different processors, compilers and resolutions can change floating-point results. Compare outcomes using the tolerances in the study. Many checkers read their own neighboring files, so the root check still tests the saved copy after you generate a new one.

Compiled examples require a C99 or C++17 compiler as applicable. On macOS the Command Line Tools provide these. For the loop example, run the following in the activated environment.

```sh
WORKERS=2 python run.py 3
```

This run starts with the supplied lengths, so it does not need to regenerate the three-dimensional boxes first. Look at the new `results.csv` and open the new `index.html` for the regenerated traces. The optional chart script uses Matplotlib. Larger studies can require substantial memory, storage and time. Where supported, set `WORKERS=1` to reduce parallelism.

## Studies 649–677

With Python 3.12 and assertions enabled, check the additional saved tables from the project root.

~~~sh
for d in experiments/649-* experiments/65[0-9]-* experiments/66[0-9]-* experiments/67[0-7]-*; do
    python3 -B "$d/check.py" || exit 1
done
~~~

Try `python3 -B run.py 677` for a fresh construction. Compare the two CSVs in the printed directory with [the saved tests](experiments/677-reach/tests.csv) and [controls](experiments/677-reach/controls.csv). Some studies use [earlier project inputs](SOURCES.md). The [follow-up replays](FOLLOWUPS.md#replaying-the-receivers) run separately from the numbered suite.

## Two related Lean checks

[Study 677](experiments/677-reach/proof/) uses four files. The [shared-measurement proof](followups/shared/) adds five and rechecks the first four. The Python scripts invoke Lean 4.28.0 with the matching Mathlib imports. See the [environment instructions](experiments/677-reach/proof/README.md#replay-from-source). With those imports available, run from the project root.

~~~sh
python3 -B experiments/677-reach/proof/check.py
python3 -B followups/shared/check.py --negative-control
~~~

The second command checks 129 declarations altogether and tests that a witness for π/2 cannot be used at π. The six earlier Lean files below use the standard library only. Neither command runs the gate simulations.

In a replay of 649–677 with Python 3.12 on Apple silicon, 54 of the 58 CSVs matched byte for byte. The test tables in 649, 651, 652 and 657 differed by one unit in the last stored digit in 31 cells altogether. The decision columns were unchanged. All four checkers passed on the regenerated files. Keep the full-precision computations and compare outcomes as well as file bytes.

## Six views from one lap

This [unnumbered follow-up](followups/six-views/) is separate from the 671 numbered checks. Use Python 3.12 with assertions enabled. From the project root, run the short example and the grid test.

~~~sh
python3 -B followups/six-views/example.py
python3 -B followups/six-views/sweep.py
~~~

The program keeps 266 records across 16 label pairs. The sum is −1 from 29 of the records. The sweep checks 11,532 target readings across two layouts. See [all five Python checks](followups/six-views/MATH.md#replay) for the decoder, fractional positions, controls and branch comparisons. They use only the standard library.

The [three additional Lean files](followups/six-views/MATH.md#replay-the-proof) use the same Lean and Mathlib versions as 677. With their imports available, run `python3 -B followups/six-views/verify.py --negative-control`. Expect 77 declaration checks and rejection of the wrong product. The 18 optional Lean files in this edition include these three, the nine for the two wave proofs and the six standard-library files below.

## Repeated launches and continuous addition

From `followups/moving-numbers`, run `python3 -B stream.py` and `python3 -B probe.py`. Check the 4,096 blocks, 20,000 seeded frames and the deliberate probe failure at tick nine. With NumPy 2.3.5, run `python3 -B repeat.py` for the longer sweep of 187,500 cases and the seven-position check. See [the continuous adder](followups/moving-numbers/STREAM.md) and [the second launch](followups/moving-numbers/REPEAT.md). Use Python 3.12 with assertions enabled.

## Driven gates and transmission

From `followups/moving-numbers`, use Python 3 with assertions enabled.

```sh
python3 -B tap.py
python3 -B bit_product.py
python3 -B table.py
python3 -B path_product.py
```

The first compares the effects of adding a reader. The second includes a complete local transition test for the bit gate. The third tests arbitrary routing. The fourth checks a passive interior and two driven ends. These follow-ups use synthetic data and the standard library.

## Free pulse checks

Run these from `followups/moving-numbers` using Python 3 with assertions enabled.

```sh
python3 -B collision.py
python3 -B one_site.py
python3 -B cascade.py
python3 -B ranks.py
python3 -B trains.py
python3 -B gaps.py
```

The first three compare direct pulses with the logic reading. The next two test the independent-coordinate solution. The last uses increments of distance. These programs use only the standard library.

## Reading the collision records

From `followups/moving-numbers` run the following Python 3 programs with assertions enabled. They use generated inputs and the standard library.

```sh
python3 -B meter.py
python3 -B meter_check.py
python3 -B polynomial.py
python3 -B contact_check.py
python3 -B marked.py
python3 -B guard.py
python3 -B guard_check.py
python3 -B digits.py
python3 -B digits_check.py
python3 -B positions.py
python3 -B compose.py
python3 -B staggered.py
python3 -B half_rate.py
python3 -B control.py
python3 -B finish.py
python3 -B finish_check.py
```

The coefficient, band, sampling and timing checks are separate. The composition script feeds the measured coefficients to a new launch. No formal proof assistant or physical apparatus is involved.

## Counting observed sites

From `followups/moving-numbers` use Python 3.9 or later with assertions enabled.

```sh
python3 -B central.py
python3 -B span.py
python3 -B cycles.py
python3 -B two_sites.py
```

These programs check a trace identity, linear span, a cycle obstruction and explicit sampling weights on the original chain.

## Reciprocal probes and motion

From the repository root with assertions enabled, run

```sh
python3 -B followups/moving-numbers/probes.py
python3 -B followups/moving-numbers/recoil.py
python3 -B followups/moving-numbers/motion.py
python3 -B followups/moving-numbers/areas.py
```

The checks cover finite recording times, a late failure, exact reversal, both wave laws, and two interpolated potentials.

## A second interaction and a physics control

From the root, use Python 3 with assertions enabled.

```sh
python3 -B followups/moving-numbers/string_memory.py
python3 -B followups/moving-numbers/modes.py
python3 -B followups/moving-numbers/handoff.py
python3 -B followups/moving-numbers/flat_graph.py
python3 -B followups/moving-numbers/bands.py
python3 -B followups/moving-numbers/spacing.py
python3 -B followups/moving-numbers/mechanics.py
```

The mechanics run has a [recorded example](followups/moving-numbers/mechanics.txt). Low-order floating-point digits may depend on the platform. The other checks include exact integer evolution and a separate cosine-mode comparison.

## Repeated use of position records

From the root with Python 3 and assertions enabled, run

```sh
python3 -B followups/moving-numbers/records.py
python3 -B followups/moving-numbers/contrast.py
python3 -B followups/moving-numbers/reuse.py
python3 -B followups/moving-numbers/tails.py
python3 -B followups/moving-numbers/force_choice.py
python3 -B followups/moving-numbers/force_rank.py
```

These scripts check coefficient transfer, alternate spellings, integer scale bounds in the tested cases, superposition of earlier impulses and freedom in the spring law.

## Wave profiles, grouping and energy

From the root with Python 3 and assertions enabled, run

```sh
python3 -B followups/moving-numbers/overlap.py
python3 -B followups/moving-numbers/windows.py
python3 -B followups/moving-numbers/grouping.py
python3 -B followups/moving-numbers/grouping_check.py
python3 -B followups/moving-numbers/spread.py
python3 -B followups/moving-numbers/blind_spot.py
python3 -B followups/moving-numbers/aperture_bounds.py
python3 -B followups/moving-numbers/budget_check.py
python3 -B followups/moving-numbers/sampled_string.py
python3 -B followups/moving-numbers/recorder.py
```

Only recorder.py in this section requires NumPy. Compare [string samples](followups/moving-numbers/sampled_string.txt) and [two detector simulations](followups/moving-numbers/recorder.txt). Floating-point diagnostics may vary slightly.

## Traveling and rotating states

From the root, run with assertions enabled. The three traveling-wave solvers and calibrated.py require NumPy. All other scripts in this group use the standard library.

```sh
python3 -B followups/moving-numbers/travelling.py
python3 -B followups/moving-numbers/travelling_check.py
python3 -B followups/moving-numbers/precision.py
python3 -B followups/moving-numbers/rays.py
python3 -B followups/moving-numbers/polarization.py
python3 -B followups/moving-numbers/diamond.py
python3 -B followups/moving-numbers/zero_span.py
python3 -B followups/moving-numbers/permutations.py
python3 -B followups/moving-numbers/ratio.py
python3 -B followups/moving-numbers/ratio_check.py
python3 -B followups/moving-numbers/shear.py
python3 -B followups/moving-numbers/gram.py
python3 -B followups/moving-numbers/units.py
python3 -B followups/moving-numbers/corners.py
python3 -B followups/moving-numbers/angles.py
python3 -B followups/moving-numbers/noise.py
python3 -B followups/moving-numbers/schedule.py
python3 -B followups/moving-numbers/zero_test.py
python3 -B followups/moving-numbers/displacement.py
python3 -B followups/moving-numbers/calibrated.py
python3 -B followups/moving-numbers/wedge_check.py
```

Compare normalized wave readings across resolutions. Floating-point diagnostics are separate from the exact algebraic checks and error bounds.

## Balanced inputs and spin interactions

Use Python 3.12 with NumPy 2 and assertions enabled. The first two commands compare weak-coupling coefficients with finite evolution. The others check a reciprocal field equation and a discrete spin interaction.

```sh
python3 -B followups/moving-numbers/balanced.py
python3 -B followups/moving-numbers/balanced_grid.py
python3 -B followups/moving-numbers/currents.py
python3 -B followups/moving-numbers/current_grid.py
python3 -B followups/moving-numbers/spins.py
python3 -B followups/moving-numbers/spin_check.py
python3 -B followups/moving-numbers/loops.py
python3 -B followups/moving-numbers/loop_grid.py
```

The exact tests include 961 pairs of words and 300 comparisons with the published two-spin map. Grid tests use numerical tolerances.

## Reading three coefficients

Use Python 3.12 and NumPy 2 with assertions enabled. From the root run

```sh
python3 -B followups/moving-numbers/moments.py
python3 -B followups/moving-numbers/field_series.py
python3 -B followups/moving-numbers/triples.py
python3 -B followups/moving-numbers/triple_check.py
python3 -B followups/moving-numbers/tail.py
python3 -B followups/moving-numbers/weight_budget.py
python3 -B followups/moving-numbers/integral.py
python3 -B followups/moving-numbers/sweep.py
python3 -B followups/moving-numbers/sixth.py
python3 -B followups/moving-numbers/sixth_check.py
```

The [derivation](followups/moving-numbers/MOMENTS.md) and [receiver](followups/moving-numbers/TRIPLES.md) include rational checks. The [tail estimate](followups/moving-numbers/MARGIN.md) uses integer bounds. The [sharper estimate](followups/moving-numbers/SIXTH.md) keeps the sixth power exactly. In the [floating-point sweep](followups/moving-numbers/INTEGRAL.md), large inverse couplings deliberately stress precision. Their values can vary with platform.

## Fewer sensors and uncertain positions

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/position_error.py
python3 -B followups/moving-numbers/position_check.py
python3 -B followups/moving-numbers/handoff_shape.py
python3 -B followups/moving-numbers/copy_check.py
python3 -B followups/moving-numbers/sensor_rank.py
python3 -B followups/moving-numbers/rank_check.py
python3 -B followups/moving-numbers/forget_triples.py
python3 -B followups/moving-numbers/observer_triples.py
python3 -B followups/moving-numbers/plateau.py
python3 -B followups/moving-numbers/plateau_check.py
python3 -B followups/moving-numbers/flat_error.py
python3 -B followups/moving-numbers/plateau_tail.py
python3 -B followups/moving-numbers/aperture_bias.py
python3 -B followups/moving-numbers/panel_grid.py
python3 -B followups/moving-numbers/four.py
python3 -B followups/moving-numbers/four_check.py
```

The position and width checks include intentional wrong readings. The exact arithmetic covers prescribed spatial averages. The full evolution check is numerical.

## Motion and relative measurements

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/deformation.py
python3 -B followups/moving-numbers/deformation_check.py
python3 -B followups/moving-numbers/restoration.py
python3 -B followups/moving-numbers/restoration_check.py
python3 -B followups/moving-numbers/comparison.py
python3 -B followups/moving-numbers/comparison_check.py
python3 -B followups/moving-numbers/alignment.py
python3 -B followups/moving-numbers/cubic_shift.py
python3 -B followups/moving-numbers/origin.py
python3 -B followups/moving-numbers/origin_check.py
python3 -B followups/moving-numbers/nested_windows.py
python3 -B followups/moving-numbers/window_polynomials.py
python3 -B followups/moving-numbers/sender_gap.py
python3 -B followups/moving-numbers/gap_check.py
```

The characteristic envelope uses integer upper bounds. The rotation and interpolation tests include floating point checks. The proofs of the error estimates are in the accompanying notes.

## Mixed response and ordinary gain

The [finite-width test](followups/moving-numbers/CROSSING_WINDOW.md) uses the same code and carrier. Run `python3 -B followups/moving-numbers/crossing_window.py` and `python3 -B followups/moving-numbers/crossing_check.py` to check the bound and the sample positions.

Run these checks with Python 3.12 and NumPy 2. Keep assertions enabled.

```sh
python3 -B followups/moving-numbers/relative_series.py
python3 -B followups/moving-numbers/series_check.py
python3 -B followups/moving-numbers/five_words.py
python3 -B followups/moving-numbers/five_check.py
python3 -B followups/moving-numbers/ordinary_gain.py
python3 -B followups/moving-numbers/edge_bound.py
python3 -B followups/moving-numbers/full_reading.py
python3 -B followups/moving-numbers/reflection_check.py
python3 -B followups/moving-numbers/simple_zero.py
python3 -B followups/moving-numbers/simple_zero_check.py
```

The algebra checks include a direct iteration through coupling power fourteen. The infinite-series identities and gain obstruction are proved in the notes. Numerical examples alone would not establish them.

## Ordinary gain and alternate views

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/carrier_error.py
python3 -B followups/moving-numbers/carrier_error_check.py
python3 -B followups/moving-numbers/carrier_pairs.py
python3 -B followups/moving-numbers/level_selector.py
python3 -B followups/moving-numbers/median_view.py
python3 -B followups/moving-numbers/median_cells.py
python3 -B followups/moving-numbers/median_window.py
python3 -B followups/moving-numbers/median_field.py
python3 -B followups/moving-numbers/aperture_limit.py
python3 -B followups/moving-numbers/aperture_moments.py
python3 -B followups/moving-numbers/stable_choice.py
python3 -B followups/moving-numbers/choice_check.py
python3 -B followups/moving-numbers/quiet_views.py
python3 -B followups/moving-numbers/quiet_views_check.py
python3 -B followups/moving-numbers/view_rate.py
python3 -B followups/moving-numbers/view_rate_check.py
python3 -B followups/moving-numbers/view_samples.py
python3 -B followups/moving-numbers/view_noise.py
python3 -B followups/moving-numbers/aperture_null.py
python3 -B followups/moving-numbers/null_bracket.py
```

The proofs use the normalized mixed velocity unless the note states that it treats the full system. The field programs include deliberate failures. The power-series programs bound measured errors and test finite coefficient identities.

## Moving packet checks

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/generator_bound.py
python3 -B followups/moving-numbers/rotation_control.py
python3 -B followups/moving-numbers/packet_shear.py
python3 -B followups/moving-numbers/packet_maps.py
python3 -B followups/moving-numbers/packet_chain.py
python3 -B followups/moving-numbers/packet_crossings.py
python3 -B followups/moving-numbers/grid_packet.py
python3 -B followups/moving-numbers/deposit_check.py
python3 -B followups/moving-numbers/packet_views.py
python3 -B followups/moving-numbers/packet_tilt.py
python3 -B followups/moving-numbers/packet_program.py
python3 -B followups/moving-numbers/packet_scale.py
python3 -B followups/moving-numbers/packet_tiles.py
python3 -B followups/moving-numbers/tile_period.py
```

These programs check moment identities, crossing order, hidden tilt, propagation through generated programs, finite-resolution failures and exact finite-board permutations. A fixed interval bound applies only to the stated rotation model.

## Two channel checks

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/twin_views.py
python3 -B followups/moving-numbers/twin_matrix.py
python3 -B followups/moving-numbers/twin_slope.py
python3 -B followups/moving-numbers/slope_check.py
```

These tests compare packet transport with multiplication matrices, polynomial coefficients and nearby evaluations on the same arithmetic program.

## Wavefront checks

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/point_pair.py
python3 -B followups/moving-numbers/point_pair_check.py
python3 -B followups/moving-numbers/moving_zero.py
python3 -B followups/moving-numbers/history_check.py
python3 -B followups/moving-numbers/edge_pair.py
python3 -B followups/moving-numbers/edge_field.py
python3 -B followups/moving-numbers/edge_minimum.py
python3 -B followups/moving-numbers/edge_rotations.py
python3 -B followups/moving-numbers/edge_gain.py
python3 -B followups/moving-numbers/edge_metric.py
python3 -B followups/moving-numbers/front_tuning.py
python3 -B followups/moving-numbers/tuning_grid.py
python3 -B followups/moving-numbers/full_front.py
python3 -B followups/moving-numbers/hidden_axis.py
python3 -B followups/moving-numbers/front_strip.py
python3 -B followups/moving-numbers/strip_checks.py
python3 -B followups/moving-numbers/strip_field.py
python3 -B followups/moving-numbers/strip_clock.py
python3 -B followups/moving-numbers/front_order.py
python3 -B followups/moving-numbers/order_field.py
python3 -B followups/moving-numbers/quarter_gain.py
python3 -B followups/moving-numbers/quarter_gradient.py
python3 -B followups/moving-numbers/best_sensor.py
python3 -B followups/moving-numbers/setting_interval.py
```

These checks cover the ideal one-sided trace, continuous measurements and the full nonlinear equations. The two independent field schemes use different coupling regimes. A first arrival is an idealized measurement.

## Testing the motion laws

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/motion_laws.py
python3 -B followups/moving-numbers/law_checks.py
python3 -B followups/moving-numbers/driver_recoil.py
python3 -B followups/moving-numbers/recoil_form.py
python3 -B followups/moving-numbers/reuse_limit.py
python3 -B followups/moving-numbers/register_check.py
python3 -B followups/moving-numbers/blank_test.py
python3 -B followups/moving-numbers/blank_grid.py
```

The proofs cover the stated classes of smooth motion. The tests include a nonlinear change of number coordinates, a bounded rotation, hidden recoil, reversible updates, unseen blank shapes and a finite grid certificate.

## Clean copy checks

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/clean_copy.py
python3 -B followups/moving-numbers/copy_controls.py
```

These programs test the internal maps and inverse order. They do not simulate physical return tracks.

## Return orbits

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/return_orbit.py
python3 -B followups/moving-numbers/orbit_roots.py
python3 -B followups/moving-numbers/copy_views.py
python3 -B followups/moving-numbers/probe_order.py
python3 -B followups/moving-numbers/return_margin.py
python3 -B followups/moving-numbers/margin_roots.py
python3 -B followups/moving-numbers/return_energy.py
python3 -B followups/moving-numbers/contact_bracket.py
python3 -B followups/moving-numbers/return_dynamics.py
python3 -B followups/moving-numbers/orbit_force.py
```

The tests compare signed crossings against their opposite orientation and direct integration against a separate force calculation. Finite contact range alone does not establish finite transmission speed.

## Moving input stream

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/return_clock.py
python3 -B followups/moving-numbers/clock_margin.py
python3 -B followups/moving-numbers/return_stream.py
python3 -B followups/moving-numbers/stream_bands.py
python3 -B followups/moving-numbers/stream_mark.py
python3 -B followups/moving-numbers/mark_controls.py
python3 -B followups/moving-numbers/partial_mark.py
python3 -B followups/moving-numbers/partial_controls.py
```

Expect 121 products from the same restored blank, 21 valid zeros in the timing sweep and 39 distinct marks from 720 orders. Deliberate faults include an old six with a valid mark and a reversal that hides an ordinary zero.

## Direct input readings

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/role_limit.py
python3 -B followups/moving-numbers/mixed_copy.py
python3 -B followups/moving-numbers/shear_readers.py
python3 -B followups/moving-numbers/shear_errors.py
python3 -B followups/moving-numbers/lobe_imbalance.py
python3 -B followups/moving-numbers/imbalance_check.py
python3 -B followups/moving-numbers/tilt_driver.py
python3 -B followups/moving-numbers/tilt_controls.py
```

Check 625 complete returns and 300 exact feasibility calculations. In the last contact the ordinary product is zero, the additional output seven and the later result fourteen. Doubling the frequency incorrectly gives fourteen at the additional output itself.

## Motion and hidden shifts

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/one_stock.py
python3 -B followups/moving-numbers/stock_rank.py
python3 -B followups/moving-numbers/bounded_motion.py
python3 -B followups/moving-numbers/motion_interval.py
python3 -B followups/moving-numbers/speed_limit.py
python3 -B followups/moving-numbers/speed_shifts.py
python3 -B followups/moving-numbers/speed_reader.py
python3 -B followups/moving-numbers/speed_errors.py
python3 -B followups/moving-numbers/offset_range.py
python3 -B followups/moving-numbers/offset_rank.py
python3 -B followups/moving-numbers/finite_stock.py
python3 -B followups/moving-numbers/stock_noise.py
python3 -B followups/moving-numbers/centered_range.py
python3 -B followups/moving-numbers/centered_collision.py
python3 -B followups/moving-numbers/finite_speed_test.py
python3 -B followups/moving-numbers/speed_rank.py
```

Check that all 1,089 ordinary products agree while 1,056 hidden readings change. Look for 6,120 error corners, a pair of identical clouds with different factors and a weighted contradiction using 54 requests.

## Local transmission and phase

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/local_signal.py
python3 -B followups/moving-numbers/line_depth.py
python3 -B followups/moving-numbers/string_return.py
python3 -B followups/moving-numbers/string_modes.py
python3 -B followups/moving-numbers/local_reading.py
python3 -B followups/moving-numbers/local_faults.py
python3 -B followups/moving-numbers/linked_stream.py
python3 -B followups/moving-numbers/link_bands.py
python3 -B followups/moving-numbers/energy_signal.py
python3 -B followups/moving-numbers/energy_angles.py
python3 -B followups/moving-numbers/phase_writer.py
python3 -B followups/moving-numbers/phase_bias.py
```

Check 98 initially vibrating string contacts, the residual from a late echo and the restored string carrying zero then seven. On the separate moving device look for 343 two-stage tests, 1,000 rotations and the failed quarter-turned blank.

## Measurement limits on a grid

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/speed_cost.py
python3 -B followups/moving-numbers/cost_checks.py
python3 -B followups/moving-numbers/binomial_range.py
python3 -B followups/moving-numbers/binomial_collision.py
python3 -B followups/moving-numbers/grid_range.py
python3 -B followups/moving-numbers/grid_constraints.py
python3 -B followups/moving-numbers/bin_reader.py
python3 -B followups/moving-numbers/bin_checks.py
python3 -B followups/moving-numbers/bin_noise.py
python3 -B followups/moving-numbers/cloud_noise.py
python3 -B followups/moving-numbers/cloud_samples.py
python3 -B followups/moving-numbers/sample_fit.py
```

Look for 240 exact coefficient signs, 3,156 linear systems, 350 bin tests and a cubic signal gap. The last two checks compare an analytic separation bound with a small random sampling illustration. The illustration alone does not establish a rate.

## Smooth clouds and a shared scale

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/smooth_phase.py
python3 -B followups/moving-numbers/phase_uniform.py
python3 -B followups/moving-numbers/pair_contact.py
python3 -B followups/moving-numbers/phase_nesting.py
python3 -B followups/moving-numbers/fixed_width.py
python3 -B followups/moving-numbers/width_samples.py
python3 -B followups/moving-numbers/scale_pair.py
python3 -B followups/moving-numbers/scale_coefficients.py
```

The smooth-stock test checks 20 correlated cases. Look for 75 verified comparisons, a wrong nested reading and a unit value whose two components fall to 2 to the power −64 after six squares.

## One local reading

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/uniform_window.py
python3 -B followups/moving-numbers/window_check.py
python3 -B followups/moving-numbers/flat_stock.py
python3 -B followups/moving-numbers/flat_grid.py
python3 -B followups/moving-numbers/window_noise.py
python3 -B followups/moving-numbers/window_samples.py
python3 -B followups/moving-numbers/gain_errors.py
python3 -B followups/moving-numbers/gain_bins.py
```

Check exact interval moments, smooth convolution, reference variances, independent sampling and a centered change of density. The optimality statements apply to the stated observer classes.

## Correcting a shared scale

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/scale_gold.py
python3 -B followups/moving-numbers/scale_alternatives.py
python3 -B followups/moving-numbers/best_correction.py
python3 -B followups/moving-numbers/correction_bounds.py
python3 -B followups/moving-numbers/noisy_scale.py
python3 -B followups/moving-numbers/scale_faults.py
python3 -B followups/moving-numbers/reversible_scale.py
python3 -B followups/moving-numbers/scale_symmetry.py
```

Check the exact recurrences, polynomial certificates, error margins and full canonical Jacobian. A stable scale does not guarantee a stable value.

## Gaussian input and bounded drift

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/gaussian_stock.py
python3 -B followups/moving-numbers/gaussian_integrals.py
python3 -B followups/moving-numbers/gaussian_cost.py
python3 -B followups/moving-numbers/gaussian_overlap.py
python3 -B followups/moving-numbers/tail_reading.py
python3 -B followups/moving-numbers/gaussian_score.py
python3 -B followups/moving-numbers/blur_stock.py
python3 -B followups/moving-numbers/blur_integrals.py
```

Check the two-hypothesis overlap, signs and conditional score bounds. The estimator uses rescaled numerical bisection. The worst-case bounds are analytic.

## Proposed Gaussian constant

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/moment_matrix.py
python3 -B followups/moving-numbers/spectral_check.py
python3 -B followups/moving-numbers/gaussian_constant.py
python3 -B followups/moving-numbers/cancel_check.py
```

Separate finite spectral and characteristic-function checks from the proof of the limit. The program uses small examples well outside the conservative asymptotic guarantee.

## Compact stock width and sampling

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/width_test.py
python3 -B followups/moving-numbers/width_copies.py
python3 -B followups/moving-numbers/tilted_probes.py
python3 -B followups/moving-numbers/probe_count.py
python3 -B followups/moving-numbers/cloud_rates.py
python3 -B followups/moving-numbers/rate_polynomials.py
python3 -B followups/moving-numbers/matching_pairs.py
python3 -B followups/moving-numbers/positive_clouds.py
python3 -B followups/moving-numbers/tilted_window.py
python3 -B followups/moving-numbers/tilted_continuous.py
python3 -B followups/moving-numbers/any_probes.py
python3 -B followups/moving-numbers/probe_signs.py
```

Check exact joint laws, complex calibrations, moment cancellations and trigonometric sign tests. The matrix programs use rational arithmetic for the repeated-stock identities.

## Physical detector and sensitivity

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/local_divider.py
python3 -B followups/moving-numbers/divider_return.py
python3 -B followups/moving-numbers/probe_recoil.py
python3 -B followups/moving-numbers/recoil_trajectories.py
python3 -B followups/moving-numbers/rational_scale.py
python3 -B followups/moving-numbers/scale_clock.py
python3 -B followups/moving-numbers/minimal_recoil.py
python3 -B followups/moving-numbers/gain_corners.py
python3 -B followups/moving-numbers/mixed_stock.py
python3 -B followups/moving-numbers/mixed_pairs.py
python3 -B followups/moving-numbers/fixed_detector.py
python3 -B followups/moving-numbers/detector_range.py
```

Check two coupled oscillators, a finite observation aperture, the full orbit and a clocked rational flow. Two further programs test Gaussian blur on a uniform interval. These are controlled models.

## Testing an arithmetic perspective

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/one_ratio.py
python3 -B followups/moving-numbers/rotation_bounds.py
python3 -B followups/moving-numbers/near_readers.py
python3 -B followups/moving-numbers/cube_readers.py
python3 -B followups/moving-numbers/split_readers.py
python3 -B followups/moving-numbers/feedback_check.py
python3 -B followups/moving-numbers/chain_test.py
python3 -B followups/moving-numbers/chain_bounds.py
python3 -B followups/moving-numbers/blind_readers.py
python3 -B followups/moving-numbers/blind_tests.py
python3 -B followups/moving-numbers/common_reader.py
python3 -B followups/moving-numbers/scaled_change.py
python3 -B followups/moving-numbers/hidden_plane.py
python3 -B followups/moving-numbers/plane_noise.py
python3 -B followups/moving-numbers/witness_depth.py
python3 -B followups/moving-numbers/support_scan.py
```

Check finite grids against the uniform proofs, then run the bounded disagreement test. The prefix and support calculations use exact arithmetic. The two-table search selects rows numerically before checking both multiplication tables exactly.

## Relative frame control

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/frame_shift.py
python3 -B followups/moving-numbers/frame_change.py
```

Check the shifted product directly and by translating inputs and outputs. A common change of coordinates preserves the number of shared exact readings. A relative change need not.

## Counting from collision laws

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/blind_tables.py
python3 -B followups/moving-numbers/tables_matrix.py
python3 -B followups/moving-numbers/positive_view.py
python3 -B followups/moving-numbers/positive_controls.py
python3 -B followups/moving-numbers/table_changes.py
python3 -B followups/moving-numbers/tables_ternary.py
python3 -B followups/moving-numbers/mixing_reader.py
python3 -B followups/moving-numbers/mixing_bounds.py
```

The second census ranges over 531,441 tables in small batches. Exact integer span tests decide shared weights. Independent numerical iteration checks the decisions. The last two scripts aggregate exact populations.

## Order and population readings

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/reader_gap.py
python3 -B followups/moving-numbers/gap_controls.py
python3 -B followups/moving-numbers/growth_noise.py
python3 -B followups/moving-numbers/shared_loss.py
python3 -B followups/moving-numbers/drop_associativity.py
python3 -B followups/moving-numbers/right_bath.py
python3 -B followups/moving-numbers/switching_bath.py
python3 -B followups/moving-numbers/switching_controls.py
python3 -B followups/moving-numbers/single_change.py
python3 -B followups/moving-numbers/change_counts.py
python3 -B followups/moving-numbers/hidden_order.py
python3 -B followups/moving-numbers/literal_hits.py
python3 -B followups/moving-numbers/fibonacci_memory.py
python3 -B followups/moving-numbers/literal_memory.py
```

The table census runs twice using different methods. Expect 18 and 439 successful tables at the respective caps. The writer visits 2,599 targets and the independent emission replay counts 145 distinct states at length twelve.

## Grouping and hidden counts

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/grouping_memory.py
python3 -B followups/moving-numbers/parse_grouping.py
python3 -B followups/moving-numbers/model_forgetting.py
python3 -B followups/moving-numbers/erase_controls.py
python3 -B followups/moving-numbers/fibonacci_noise.py
python3 -B followups/moving-numbers/exact_sampling.py
python3 -B followups/moving-numbers/reading_order.py
python3 -B followups/moving-numbers/same_view.py
python3 -B followups/moving-numbers/integer_memory.py
python3 -B followups/moving-numbers/integer_emission.py
python3 -B followups/moving-numbers/constant_family.py
python3 -B followups/moving-numbers/fixed_trees.py
```

Check 56 all-A states and 1,366 integer-rule packets at length twelve. The independent sensor test certifies 34,054 looks to separate two central counts at 90% mean accuracy.

## Calibration and retained order

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/finding_weights.py
python3 -B followups/moving-numbers/bath_twins.py
python3 -B followups/moving-numbers/shape_control.py
python3 -B followups/moving-numbers/ratio_reuse.py
python3 -B followups/moving-numbers/square_test.py
python3 -B followups/moving-numbers/square_compare.py
python3 -B followups/moving-numbers/order_obstruction.py
python3 -B followups/moving-numbers/four_species.py
python3 -B followups/moving-numbers/fresh_test.py
python3 -B followups/moving-numbers/mask_controls.py
python3 -B followups/moving-numbers/capped_growth.py
python3 -B followups/moving-numbers/thinning_paths.py
```

The identical bath experiment leaves ten ambiguous records. The square calculation checks exact agreement of the labeled successes, and the four-species census includes six noncommutative examples among 118 associative tables.

## Complete words and contact motion

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/three_readings.py
python3 -B followups/moving-numbers/trace_readings.py
python3 -B followups/moving-numbers/whole_word.py
python3 -B followups/moving-numbers/literal_words.py
python3 -B followups/moving-numbers/pair_coverage.py
python3 -B followups/moving-numbers/pulse_views.py
python3 -B followups/moving-numbers/reused_phase.py
python3 -B followups/moving-numbers/phase_packets.py
python3 -B followups/moving-numbers/contact_cure.py
python3 -B followups/moving-numbers/pulse_control.py
python3 -B followups/moving-numbers/ring_cost.py
python3 -B followups/moving-numbers/three_launches.py
```

Expect 4,096 distinct length-twelve packets, 174 schedule profiles in the repeated launch experiment and 65,536 offset tuples for the four-gate controller. These are exact finite tests of the respective formulas.

## Population minima and observation

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/weight_cost.py
python3 -B followups/moving-numbers/small_weights.py
python3 -B followups/moving-numbers/readout_cost.py
python3 -B followups/moving-numbers/split_errors.py
python3 -B followups/moving-numbers/integer_trees.py
python3 -B followups/moving-numbers/grouping_writer.py
python3 -B followups/moving-numbers/research_checks.py
python3 -B followups/moving-numbers/order_mutation.py
python3 -B followups/moving-numbers/exact_cost.py
python3 -B followups/moving-numbers/cost_control.py
python3 -B followups/moving-numbers/matched_pairs.py
python3 -B followups/moving-numbers/reaction_times.py
python3 -B followups/moving-numbers/observer_limit.py
python3 -B followups/moving-numbers/label_channel.py
python3 -B followups/moving-numbers/subtraction_view.py
python3 -B followups/moving-numbers/signed_controls.py
```

Expect minimum letter weight six, 310,970,271 final particles for twelve single-species letters and a change that passes all three arithmetic readings but fails thirteen grouping tests. The computations support model-specific results.

## Prepared letters and delivery

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/composite_inputs.py
python3 -B followups/moving-numbers/packet_letters.py
python3 -B followups/moving-numbers/order_test.py
python3 -B followups/moving-numbers/primitive_words.py
python3 -B followups/moving-numbers/one_shot_motion.py
python3 -B followups/moving-numbers/pulse_words.py
python3 -B followups/moving-numbers/budgeted_words.py
python3 -B followups/moving-numbers/budget_controls.py
```

The twelve-letter prepared packet contains 11,184,811 particles. Directly reversing the two operands tests all 15,876 ordered pairs per writer through length six. At sixteen sites the moving pulse example records 480 empty runs among the 512 trials.

## Criteria for complete words

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/word_criterion.py
python3 -B followups/moving-numbers/all_letters.py
python3 -B followups/moving-numbers/identity_sweep.py
python3 -B followups/moving-numbers/letter_gaps.py
```

Expect 92 length-six successes in the 224 eligible pairs. For zero and one added identities there are two length-ten packets. For each of two through five added identities, all 1,024 packets are distinct.

## Unordered packet completion

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/completion_order.py
python3 -B followups/moving-numbers/prefix_sequences.py
python3 -B followups/moving-numbers/length_overlap.py
python3 -B followups/moving-numbers/prefix_chains.py
python3 -B followups/moving-numbers/order_capacity.py
python3 -B followups/moving-numbers/capacity_brute.py
python3 -B followups/moving-numbers/prepare_length.py
python3 -B followups/moving-numbers/relabel_control.py
python3 -B followups/moving-numbers/product_conflict.py
python3 -B followups/moving-numbers/monotone_control.py
python3 -B followups/moving-numbers/receipt_price.py
python3 -B followups/moving-numbers/tag_lists.py
```

Check 511 small code families and 480 messages at lengths five through eight. No deletion creates another valid packet in the prepared set. A single B-to-A substitution produces a valid alias in 476 cases.

## Arrival and flash tests

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/counted_compare.py
python3 -B followups/moving-numbers/compare_prefixes.py
python3 -B followups/moving-numbers/compare_memory.py
python3 -B followups/moving-numbers/suffix_checks.py
python3 -B followups/moving-numbers/fresh_reference.py
python3 -B followups/moving-numbers/fresh_chains.py
python3 -B followups/moving-numbers/marked_delivery.py
python3 -B followups/moving-numbers/marked_suffixes.py
python3 -B followups/moving-numbers/flash_limit.py
python3 -B followups/moving-numbers/flash_integrals.py
```

The checks cover prefix distinctions, whole delivery with an explicit zero, a conventional unordered sender and exact small-case integrations of the timing error.

## Selective contacts

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/blind_comparison.py
python3 -B followups/moving-numbers/comparison_gate.py
python3 -B followups/moving-numbers/contact_reduction.py
python3 -B followups/moving-numbers/contact_paths.py
python3 -B followups/moving-numbers/contact_errors.py
python3 -B followups/moving-numbers/contact_races.py
python3 -B followups/moving-numbers/stock_minimum.py
python3 -B followups/moving-numbers/stock_collisions.py
```

Replay the direct comparisons, all reduction orders from small seeds, exact orientation races and restricted single-use calibration bound.

## Observation and spacing controls

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/observation_stop.py
python3 -B followups/moving-numbers/observation_prefixes.py
python3 -B followups/moving-numbers/two_directions.py
python3 -B followups/moving-numbers/direction_traces.py
python3 -B followups/moving-numbers/no_orientation.py
python3 -B followups/moving-numbers/mask_checks.py
python3 -B followups/moving-numbers/noisy_receipt.py
python3 -B followups/moving-numbers/clipped_splits.py
python3 -B followups/moving-numbers/spaced_writer.py
python3 -B followups/moving-numbers/spaced_letters.py
```

The controls test whole event histories, asynchronous chambers, every unordered contact selection, clipped error intervals and two ways to widen the transmission gaps.

## One weight across four experiments

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/twin_exposures.py
python3 -B followups/moving-numbers/doubled_samples.py
python3 -B followups/moving-numbers/one_view.py
python3 -B followups/moving-numbers/one_view_states.py
python3 -B followups/moving-numbers/one_view_bounds.py
python3 -B followups/moving-numbers/one_cell_histories.py
python3 -B followups/moving-numbers/one_view_search.py
python3 -B followups/moving-numbers/one_view_controls.py
python3 -B followups/moving-numbers/one_view_damage.py
python3 -B followups/moving-numbers/damage_witness.py
python3 -B followups/moving-numbers/one_view_time.py
python3 -B followups/moving-numbers/pair_time_checks.py
```

The controls explore every reachable weight tuple on small inputs. They also enumerate two-contact choices, test a lower bound, construct ambiguous noisy readings and check exact kinetic recurrences.

## Reading and direction controls

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/event_pulses.py
python3 -B followups/moving-numbers/single_pulse.py
python3 -B followups/moving-numbers/six_receiver.py
python3 -B followups/moving-numbers/six_progress.py
python3 -B followups/moving-numbers/unordered_six.py
python3 -B followups/moving-numbers/six_cycles.py
python3 -B followups/moving-numbers/balanced_experiments.py
python3 -B followups/moving-numbers/balance_examples.py
python3 -B followups/moving-numbers/history_readback.py
python3 -B followups/moving-numbers/word_counterexample.py
python3 -B followups/moving-numbers/observer_scope.py
python3 -B followups/moving-numbers/counter_budget.py
python3 -B followups/moving-numbers/random_orientation.py
python3 -B followups/moving-numbers/orientation_paths.py
python3 -B followups/moving-numbers/scalar_identification.py
python3 -B followups/moving-numbers/scalar_box.py
python3 -B followups/moving-numbers/quadrant_check.py
python3 -B followups/moving-numbers/quadrant_bounds.py
```

The controls include all unordered masks in each table, explicit failures of invertible experiments, word and setting recovery, arithmetic characters, direct encodings and two independent survival calculations.

## Preparation visibility and cost

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/preparation_pulses.py
python3 -B followups/moving-numbers/pulses_only.py
python3 -B followups/moving-numbers/sample_cost.py
python3 -B followups/moving-numbers/sample_states.py
```

The controls include pulse-only reconstruction and all intermediate weight combinations on small samples.

## Completion controls

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/finish_contract.py
python3 -B followups/moving-numbers/finish_prefix.py
python3 -B followups/moving-numbers/reference_order.py
python3 -B followups/moving-numbers/reference_oracle.py
python3 -B followups/moving-numbers/blank_stock.py
python3 -B followups/moving-numbers/blank_prefixes.py
python3 -B followups/moving-numbers/merge_detector.py
python3 -B followups/moving-numbers/merge_schedules.py
python3 -B followups/moving-numbers/signal_cost.py
python3 -B followups/moving-numbers/signal_orders.py
```

The programs check prefix inclusion, references, two choices of slot credits, carry orders, missing inputs and a unary threshold construction.

## Arbitrary merge order and an internal finish signal

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/unscheduled_sums.py
python3 -B followups/moving-numbers/sum_schedules.py
python3 -B followups/moving-numbers/even_targets.py
python3 -B followups/moving-numbers/merge_forests.py
python3 -B followups/moving-numbers/heavy_light.py
python3 -B followups/moving-numbers/sample_lower_bound.py
python3 -B followups/moving-numbers/stop_inside.py
python3 -B followups/moving-numbers/literal_stations.py
```

Compare the exact type lower bound with small exhaustive searches and test two implementations of the identity collector.

## Eventual decisions and the two-copy reader

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/steady_decision.py
python3 -B followups/moving-numbers/early_race.py
python3 -B followups/moving-numbers/same_weight_flag.py
python3 -B followups/moving-numbers/forward_thresholds.py
python3 -B followups/moving-numbers/source_generation.py
python3 -B followups/moving-numbers/source_potential.py
python3 -B followups/moving-numbers/two_copies.py
python3 -B followups/moving-numbers/two_rooms.py
```

Check competing exponential races, backwards and forwards reachability, the potential and the spatial two-copy construction.

## A sample as its own reference

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/single_observer.py
python3 -B followups/moving-numbers/blind_pivot.py
python3 -B followups/moving-numbers/late_matter.py
python3 -B followups/moving-numbers/missing_members.py
python3 -B followups/moving-numbers/common_reference.py
python3 -B followups/moving-numbers/common_schedule.py
python3 -B followups/moving-numbers/relative_arithmetic.py
python3 -B followups/moving-numbers/expression_signs.py
python3 -B followups/moving-numbers/reference_cost.py
python3 -B followups/moving-numbers/pool_orbits.py
python3 -B followups/moving-numbers/pivot_time.py
python3 -B followups/moving-numbers/rare_orders.py
```

Test reference choices and the protection against late arrivals. Compare shared and separate arithmetic predictions, recover signs and check rare delays by rational recursion.

## The effect of layout on completion

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/collector_time.py
python3 -B followups/moving-numbers/gate_geometry.py
python3 -B followups/moving-numbers/order_time.py
python3 -B followups/moving-numbers/direct_tree.py
python3 -B followups/moving-numbers/time_signature.py
python3 -B followups/moving-numbers/series_control.py
```

Compare the pooled model to square trees, test the distribution recurrence against gate races, and verify the small-time coefficients with rational arithmetic.

## A single ordinary weight over time

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/unforced_weight.py
python3 -B followups/moving-numbers/equal_rate_lumping.py
python3 -B followups/moving-numbers/second_drop.py
python3 -B followups/moving-numbers/square_drift.py
python3 -B followups/moving-numbers/well_mixed_view.py
python3 -B followups/moving-numbers/contrast_stock.py
python3 -B followups/moving-numbers/finitely_timed.py
python3 -B followups/moving-numbers/chamber_race.py
python3 -B followups/moving-numbers/rare_control.py
python3 -B followups/moving-numbers/timeout_control.py
python3 -B followups/moving-numbers/parallel_reference.py
python3 -B followups/moving-numbers/mobile_race.py
```

Check all-contact generators, the exceptional drift, symmetric preparation costs, finite-sample errors, the timeout transform and mobile references.

## One average and the cost of resolution

Use Python 3.12 and NumPy 2 with assertions enabled.

```sh
python3 -B followups/moving-numbers/mean_weight.py
python3 -B followups/moving-numbers/mean_forward.py
python3 -B followups/moving-numbers/one_exposure.py
python3 -B followups/moving-numbers/exposure_forward.py
python3 -B followups/moving-numbers/exposure_resolution.py
python3 -B followups/moving-numbers/affinity_bounds.py
python3 -B followups/moving-numbers/change_stock.py
python3 -B followups/moving-numbers/stock_replay.py
```

Replay the mean derivative checks, rational stopping law, exact catalogue gaps and interval bounds for the sample costs.

## Fresh comparisons and passive readings

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/fresh_splits.py
python3 -B followups/moving-numbers/split_forward.py
python3 -B followups/moving-numbers/probe_cost.py
python3 -B followups/moving-numbers/probe_envelope.py
python3 -B followups/moving-numbers/probe_timing.py
python3 -B followups/moving-numbers/forget_probe.py
```

Replay the fixed material comparisons, probability envelopes and marginal law checks.

## Contact clocks and anonymous references

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/outcome_clock.py
python3 -B followups/moving-numbers/channel_counts.py
python3 -B followups/moving-numbers/coarse_reader.py
python3 -B followups/moving-numbers/compare_table.py
python3 -B followups/moving-numbers/third_reading.py
python3 -B followups/moving-numbers/check_drift.py
python3 -B followups/moving-numbers/solve_rates.py
python3 -B followups/moving-numbers/contrast_check.py
python3 -B followups/moving-numbers/anonymous_probe.py
python3 -B followups/moving-numbers/probe_mixture.py
python3 -B followups/moving-numbers/shared_randomness.py
python3 -B followups/moving-numbers/paired_responses.py
```

Check the aggregate waiting law against literal contacts, scan derivative collisions and compare fixed, shared and independent probes.

## The clock and the mechanism

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/rooms_and_speeds.py
python3 -B followups/moving-numbers/rate_identities.py
python3 -B followups/moving-numbers/mixing_birth.py
python3 -B followups/moving-numbers/two_state_race.py
python3 -B followups/moving-numbers/clock_mimic.py
python3 -B followups/moving-numbers/clock_covariance.py
python3 -B followups/moving-numbers/second_setting.py
python3 -B followups/moving-numbers/conditional_tail.py
python3 -B followups/moving-numbers/reference_switch.py
python3 -B followups/moving-numbers/switch_states.py
```

Replay the feasibility checks, finite refresh model, observational equivalence tests and randomized comparisons.

## Motion on a ring

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_walk.py
python3 -B followups/moving-numbers/ring_linear.py
python3 -B followups/moving-numbers/ring_deadline.py
python3 -B followups/moving-numbers/ring_orders.py
python3 -B followups/moving-numbers/ring_sample.py
python3 -B followups/moving-numbers/ring_exclusion.py
python3 -B followups/moving-numbers/ring_start.py
python3 -B followups/moving-numbers/ring_return.py
python3 -B followups/moving-numbers/ring_bias.py
python3 -B followups/moving-numbers/ring_individual.py
python3 -B followups/moving-numbers/ring_order.py
python3 -B followups/moving-numbers/ring_transfer.py
```

Reproduce exact return, comparison and sampling calculations. Check how launch correlations change the sign.

## Whole-packet measurements

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_packet.py
python3 -B followups/moving-numbers/ring_triples.py
python3 -B followups/moving-numbers/ring_calibrate.py
python3 -B followups/moving-numbers/ring_calibration_check.py
python3 -B followups/moving-numbers/ring_prepare.py
python3 -B followups/moving-numbers/ring_parity.py
python3 -B followups/moving-numbers/ring_six.py
python3 -B followups/moving-numbers/ring_six_literal.py
```

Reproduce spatial derivatives, clock calibration, the preparation checks and two polynomial identities. The sixth-order calculation uses an independent representation of relative positions.

## Experimental observation protocols

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_stop.py
python3 -B followups/moving-numbers/ring_stop_check.py
python3 -B followups/moving-numbers/ring_thin.py
python3 -B followups/moving-numbers/ring_masks.py
python3 -B followups/moving-numbers/ring_price.py
python3 -B followups/moving-numbers/ring_spacing.py
python3 -B followups/moving-numbers/ring_fixed.py
python3 -B followups/moving-numbers/ring_fixed_check.py
python3 -B followups/moving-numbers/ring_relaunch.py
python3 -B followups/moving-numbers/ring_relaunch_check.py
python3 -B followups/moving-numbers/ring_bias_scale.py
python3 -B followups/moving-numbers/ring_scale_check.py
python3 -B followups/moving-numbers/ring_stock.py
python3 -B followups/moving-numbers/ring_reflection.py
```

Check exact finite probabilities, retention masks, sample bounds, calibration and common-reference arithmetic.

## Costs of changing the launch

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_place.py
python3 -B followups/moving-numbers/ring_place_check.py
python3 -B followups/moving-numbers/ring_gain.py
python3 -B followups/moving-numbers/ring_gain_paths.py
```

Check placement comparisons, trial bounds and an independent sum over spatial paths.

## One-site placement errors

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_jitter.py
python3 -B followups/moving-numbers/ring_jitter_check.py
```

Check both placements and all five specified error probabilities.

## Placement uncertainty

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_cubic.py
python3 -B followups/moving-numbers/ring_cubic_check.py
python3 -B followups/moving-numbers/ring_mixture.py
python3 -B followups/moving-numbers/ring_mixture_check.py
python3 -B followups/moving-numbers/ring_threshold.py
python3 -B followups/moving-numbers/ring_threshold_check.py
```

Reproduce the cubic responses, exact collision, separating scores and threshold brackets. The two clock rates have distinct ambiguity thresholds.

## Timing and copy costs

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_affinity.py
python3 -B followups/moving-numbers/ring_affinity_check.py
python3 -B followups/moving-numbers/ring_two_clocks.py
python3 -B followups/moving-numbers/ring_two_check.py
python3 -B followups/moving-numbers/ring_scores.py
python3 -B followups/moving-numbers/ring_scores_check.py
python3 -B followups/moving-numbers/ring_xor.py
python3 -B followups/moving-numbers/ring_xor_check.py
python3 -B followups/moving-numbers/ring_trigger.py
python3 -B followups/moving-numbers/ring_trigger_events.py
python3 -B followups/moving-numbers/ring_six_copies.py
python3 -B followups/moving-numbers/ring_toggle.py
python3 -B followups/moving-numbers/ring_merge.py
python3 -B followups/moving-numbers/ring_merge_check.py
python3 -B followups/moving-numbers/ring_unit.py
python3 -B followups/moving-numbers/ring_unit_check.py
python3 -B followups/moving-numbers/ring_compress.py
python3 -B followups/moving-numbers/ring_compress_check.py
python3 -B followups/moving-numbers/ring_serial.py
python3 -B followups/moving-numbers/ring_serial_check.py
```

Check the statistical certificates, generator comparisons, rational tail bounds and small event simulations. The very large rings occur only in estimates.

## Fair headings and survivor memory

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_headings.py
python3 -B followups/moving-numbers/ring_heading_control.py
python3 -B followups/moving-numbers/ring_memory.py
python3 -B followups/moving-numbers/ring_memory_history.py
python3 -B followups/moving-numbers/ring_probes.py
python3 -B followups/moving-numbers/ring_probe_check.py
python3 -B followups/moving-numbers/ring_refresh.py
python3 -B followups/moving-numbers/ring_refresh_check.py
python3 -B followups/moving-numbers/ring_triple_stock.py
python3 -B followups/moving-numbers/ring_stock_minimum.py
python3 -B followups/moving-numbers/ring_finite_memory.py
python3 -B followups/moving-numbers/ring_labelled_memory.py
python3 -B followups/moving-numbers/ring_light_only.py
python3 -B followups/moving-numbers/ring_light_parity.py
```

Check the projected motion, fifth derivatives, inverse formulas, collision families, finite readout and joint arithmetic. The labelled calculation independently checks the exponential deadline at unit refresh rate.

## Randomized placement

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_swap.py
python3 -B followups/moving-numbers/ring_swap_noise.py
python3 -B followups/moving-numbers/ring_grid.py
python3 -B followups/moving-numbers/ring_grid_controls.py
python3 -B followups/moving-numbers/ring_blend.py
python3 -B followups/moving-numbers/ring_blend_controls.py
python3 -B followups/moving-numbers/ring_fourier.py
python3 -B followups/moving-numbers/ring_fourier_shift.py
```

Check the randomized controls, score certificates, independent displacement and endpoint comparisons. Rates, noise models and observed data differ across tests.

## Parity controls and count thresholds

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_delayed.py
python3 -B followups/moving-numbers/ring_group_contacts.py
python3 -B followups/moving-numbers/ring_steering.py
python3 -B followups/moving-numbers/ring_steering_control.py
python3 -B followups/moving-numbers/ring_counts.py
python3 -B followups/moving-numbers/ring_count_check.py
```

Check the delayed aggregation cost, steering controls and recovery of binomial tails by convolution.

## Three copies without reference particles

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_no_stock.py
python3 -B followups/moving-numbers/ring_no_stock_check.py
python3 -B followups/moving-numbers/ring_shared_light.py
python3 -B followups/moving-numbers/ring_shared_control.py
python3 -B followups/moving-numbers/ring_delay_gap.py
python3 -B followups/moving-numbers/ring_delay_geometry.py
python3 -B followups/moving-numbers/ring_sign_change.py
python3 -B followups/moving-numbers/ring_sign_change_check.py
python3 -B followups/moving-numbers/ring_small_light.py
python3 -B followups/moving-numbers/ring_small_tails.py
python3 -B followups/moving-numbers/ring_pooled.py
python3 -B followups/moving-numbers/ring_pooled_check.py
```

Check the reconstruction, three-light protocols, conditional geometry, limiting regimes, forward and backward probability calculations, finite-rate margins and pooled comparisons.

## Equal-rate observation windows

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_waits.py
python3 -B followups/moving-numbers/ring_waits_check.py
```

Compare a conditional probability recurrence with labelled transitions and check continuum interpolation over three time windows.

## Three lights with unknown stopping rules

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_clock_laws.py
python3 -B followups/moving-numbers/ring_clock_laws_check.py
python3 -B followups/moving-numbers/ring_independent_clock.py
python3 -B followups/moving-numbers/ring_independent_tails.py
python3 -B followups/moving-numbers/ring_histogram_clock.py
python3 -B followups/moving-numbers/ring_untouched_check.py
python3 -B followups/moving-numbers/ring_stopping.py
python3 -B followups/moving-numbers/ring_stopping_control.py
```

Check the two absolute probability laws, count thresholds, control scores and an exact matching mixture. Start from the repository root. The sample bounds are sufficient counts.

## Hidden order and regrouping

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_hidden_order.py
python3 -B followups/moving-numbers/ring_hidden_order_check.py
python3 -B followups/moving-numbers/ring_order_probe.py
python3 -B followups/moving-numbers/ring_order_probe_check.py
```

Check all eight tables, then recover the three reversals independently from controlled contacts and check the two associative candidates on three rings.

## Limits, finite rings and initial directions

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_first_meeting.py
python3 -B followups/moving-numbers/ring_first_meeting_check.py
python3 -B followups/moving-numbers/ring_late_limit.py
python3 -B followups/moving-numbers/ring_late_limit_check.py
python3 -B followups/moving-numbers/ring_large_certificate.py
python3 -B followups/moving-numbers/ring_large_certificate_check.py
python3 -B followups/moving-numbers/ring_alignment.py
python3 -B followups/moving-numbers/ring_alignment_check.py
python3 -B followups/moving-numbers/ring_correlation_test.py
python3 -B followups/moving-numbers/ring_correlation_test_check.py
python3 -B followups/moving-numbers/ring_triangle.py
python3 -B followups/moving-numbers/ring_triangle_check.py
```

Check the two survival expansions, tag identities, rational probability enclosures, binomial tails, direction orbits and separated geometry estimates. The large ring never needs to be simulated.

## Inferring a light contact rule

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_merger_tree.py
python3 -B followups/moving-numbers/ring_merger_tree_check.py
python3 -B followups/moving-numbers/ring_five_rules.py
python3 -B followups/moving-numbers/ring_five_rules_check.py
python3 -B followups/moving-numbers/ring_random_rule.py
python3 -B followups/moving-numbers/ring_random_rule_check.py
python3 -B followups/moving-numbers/ring_placed_rules.py
python3 -B followups/moving-numbers/ring_placed_rules_check.py
```

Compare ranked histories against full spatial derivatives, check exchangeable donor choices and polynomial identities, and recover parameters from four controlled triples.

## Fixed times and decision cost

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_finite_rules.py
python3 -B followups/moving-numbers/ring_finite_rules_check.py
python3 -B followups/moving-numbers/ring_rule_price.py
python3 -B followups/moving-numbers/ring_rule_price_check.py
```

Enclose all six-site response coefficients. Check the lower bound on the two-preparation design and the upper bound on the three-preparation design.

## Hidden and recoverable products

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_four_signatures.py
python3 -B followups/moving-numbers/ring_four_signatures_check.py
python3 -B followups/moving-numbers/ring_hidden_family.py
python3 -B followups/moving-numbers/ring_hidden_family_check.py
python3 -B followups/moving-numbers/ring_unit_return.py
python3 -B followups/moving-numbers/ring_unit_return_check.py
python3 -B followups/moving-numbers/ring_two_clocks_table.py
python3 -B followups/moving-numbers/ring_two_clocks_table_check.py
python3 -B followups/moving-numbers/ring_ordered_stack.py
python3 -B followups/moving-numbers/ring_ordered_stack_check.py
```

Check shortest paths, associativity and the shared observation process. Recover named tables, compare the two clocks, and repeat the inversion on a nonassociative example.

## Other readings of the hidden family

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_split_parameters.py
python3 -B followups/moving-numbers/ring_split_parameters_check.py
python3 -B followups/moving-numbers/ring_scalar_views.py
python3 -B followups/moving-numbers/ring_scalar_views_check.py
python3 -B followups/moving-numbers/ring_equality.py
python3 -B followups/moving-numbers/ring_equality_check.py
```

Vary the construction, check the multiplication in both coordinate systems, and verify the comparison and frequency bounds.

## Finite observation grids and controlled products

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_finite_grid.py
python3 -B followups/moving-numbers/ring_finite_grid_check.py
python3 -B followups/moving-numbers/ring_middle_stack.py
python3 -B followups/moving-numbers/ring_middle_stack_check.py
python3 -B followups/moving-numbers/ring_replacement.py
python3 -B followups/moving-numbers/ring_replacement_check.py
python3 -B followups/moving-numbers/ring_uniform_probe.py
python3 -B followups/moving-numbers/ring_uniform_probe_check.py
```

Check the common recurrence and ordered stack counts. Compare fresh replacement against replacement before matching, then recover unknown tables in two settings.

## Necessary trials for the hidden split

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_donation_cost.py
python3 -B followups/moving-numbers/ring_donation_cost_check.py
```

Check the rational donor probabilities and enumerate all first and second choices of contact pairs.

## Spectra in two bands

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/spectra/optical_ratios.py
python3 -B followups/spectra/optical_ratios_check.py
python3 -B followups/spectra/optical_calibration.py
python3 -B followups/spectra/optical_calibration_check.py
python3 -B followups/spectra/optical_prediction.py
python3 -B followups/spectra/optical_prediction_check.py
python3 -B followups/spectra/optical_flanks.py
python3 -B followups/spectra/optical_flanks_check.py
python3 -B followups/spectra/optical_conditioning.py
python3 -B followups/spectra/optical_conditioning_check.py
python3 -B followups/spectra/optical_closure.py
python3 -B followups/spectra/optical_closure_check.py
python3 -B followups/spectra/optical_infrared.py
python3 -B followups/spectra/optical_infrared_check.py
python3 -B followups/spectra/optical_splits.py
python3 -B followups/spectra/optical_splits_check.py
```

These commands use synthetic examples. To repeat the observations, obtain the exact CALSPEC inputs in [the visible study](followups/spectra/OPTICAL_PREDICTION.md). Supply one file at a time on standard input with `--fits` to optical_prediction, optical_flanks, optical_conditioning, optical_infrared and optical_splits. The prediction and infrared controls also accept the files. The programs make no network requests.

## Every nonunit pair has full support

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_positive.py
python3 -B followups/moving-numbers/ring_positive_check.py
python3 -B followups/moving-numbers/ring_positive_five.py
python3 -B followups/moving-numbers/ring_positive_five_check.py
python3 -B followups/moving-numbers/ring_positive_six.py
python3 -B followups/moving-numbers/ring_positive_six_check.py
```

The first two programs verify the ten-name tables and every projected heading branch. The others illustrate the algebraic exclusions and check stack coefficients. The universal arguments are in the reports.

## Directed and anonymous probes

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_all_preparations.py
python3 -B followups/moving-numbers/ring_all_preparations_check.py
python3 -B followups/moving-numbers/ring_named_probe.py
python3 -B followups/moving-numbers/ring_named_probe_check.py
python3 -B followups/moving-numbers/ring_anonymous_probe.py
python3 -B followups/moving-numbers/ring_anonymous_probe_check.py
```

These check the four-particle lower bounds, the two sides of the fixed launch count, the motion error bound and the anonymous comparison. All are model calculations.

## Joint fits and response controls

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/spectra/optical_response.py
python3 -B followups/spectra/optical_response_check.py
python3 -B followups/spectra/optical_limits.py
python3 -B followups/spectra/optical_limits_check.py
python3 -B followups/spectra/optical_joint.py
python3 -B followups/spectra/optical_joint_check.py
python3 -B followups/spectra/optical_rectangle.py
python3 -B followups/spectra/optical_rectangle_check.py
python3 -B followups/spectra/optical_network.py
python3 -B followups/spectra/optical_network_check.py
```

The joint calibration pair also accepts the two [observational files](followups/spectra/OPTICAL_PREDICTION.md) separately with `--fits` on binary standard input. The response and network checks are artificial examples.

## Fixed readings of the ten-name table

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_eight_readings.py
python3 -B followups/moving-numbers/ring_eight_readings_check.py
python3 -B followups/moving-numbers/ring_quadratic_view.py
python3 -B followups/moving-numbers/ring_quadratic_view_check.py
python3 -B followups/moving-numbers/ring_fixed_view.py
python3 -B followups/moving-numbers/ring_fixed_view_check.py
python3 -B followups/moving-numbers/ring_finite_mixtures.py
python3 -B followups/moving-numbers/ring_finite_mixtures_check.py
```

The checks include exact rank and reconstruction, shortest histories, arithmetic in the common quotient and finite decision bounds. These results apply to formal mixtures and the stated preparation rules.

## Finite tests for all launch sizes

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_interval_words.py
python3 -B followups/moving-numbers/ring_interval_words_check.py
python3 -B followups/moving-numbers/ring_observable_ideal.py
python3 -B followups/moving-numbers/ring_observable_ideal_check.py
python3 -B followups/moving-numbers/ring_table_equivalence.py
python3 -B followups/moving-numbers/ring_table_equivalence_check.py
python3 -B followups/moving-numbers/ring_common_gap.py
python3 -B followups/moving-numbers/ring_common_gap_check.py
python3 -B followups/moving-numbers/ring_unique_count.py
python3 -B followups/moving-numbers/ring_unique_count_check.py
python3 -B followups/moving-numbers/ring_late_moments.py
python3 -B followups/moving-numbers/ring_late_moments_check.py
python3 -B followups/moving-numbers/ring_timing_check.py
python3 -B followups/moving-numbers/ring_timing_check_control.py
```

These check the timing coefficients against explicit histories, close the observable space in two ways, compare finite tables and test the sizes at which a distinction first appears. The general claims rely on the accompanying proofs. All inputs are synthetic.

## Approximate count

Use Python 3.12 with assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_count_stability.py
python3 -B followups/moving-numbers/ring_count_stability_check.py
```

These programs check the two return floors, a small-residual counterexample and the number of independent trials for a 99% chance of seeing a specified rare return.

## Eight names and the visible arithmetic

Run these from the project root with Python 3.12 and assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_invisible_powers.py
python3 -B followups/moving-numbers/ring_invisible_powers_check.py
python3 -B followups/moving-numbers/ring_positive_seven.py
python3 -B followups/moving-numbers/ring_positive_seven_check.py
python3 -B followups/moving-numbers/ring_positive_eight.py
python3 -B followups/moving-numbers/ring_positive_eight_check.py
python3 -B followups/moving-numbers/ring_positive_range.py
python3 -B followups/moving-numbers/ring_positive_range_check.py
python3 -B followups/moving-numbers/ring_six_readings.py
python3 -B followups/moving-numbers/ring_six_readings_check.py
python3 -B followups/moving-numbers/ring_paired_readings.py
python3 -B followups/moving-numbers/ring_paired_readings_check.py
```

## One deadline and repeated launch costs

Run these from the project root with Python 3.12 and assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_one_time.py
python3 -B followups/moving-numbers/ring_one_time_check.py
python3 -B followups/moving-numbers/ring_blind_deadline.py
python3 -B followups/moving-numbers/ring_blind_deadline_check.py
python3 -B followups/moving-numbers/ring_deadline_design.py
python3 -B followups/moving-numbers/ring_deadline_design_check.py
python3 -B followups/moving-numbers/ring_direction_word.py
python3 -B followups/moving-numbers/ring_direction_word_check.py
python3 -B followups/moving-numbers/ring_turn_windows.py
python3 -B followups/moving-numbers/ring_turn_windows_check.py
```

## Determining nonnegative readings

Run these from the project root with Python 3.12 and assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_count_components.py
python3 -B followups/moving-numbers/ring_count_components_check.py
python3 -B followups/moving-numbers/ring_count_measure.py
python3 -B followups/moving-numbers/ring_count_measure_check.py
python3 -B followups/moving-numbers/ring_support_test.py
python3 -B followups/moving-numbers/ring_support_test_check.py
python3 -B followups/moving-numbers/ring_five_needed.py
python3 -B followups/moving-numbers/ring_five_needed_check.py
python3 -B followups/moving-numbers/ring_count_tuning.py
python3 -B followups/moving-numbers/ring_count_tuning_check.py
```

## Clocks, lattice prediction and the timing plot

Run these from the project root with Python 3.12 and assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_lattice_state.py
python3 -B followups/moving-numbers/ring_lattice_state_check.py
python3 -B followups/moving-numbers/ring_input_clock.py
python3 -B followups/moving-numbers/ring_input_clock_check.py
python3 -B followups/moving-numbers/ring_input_deadline.py
python3 -B followups/moving-numbers/ring_input_deadline_check.py
python3 -B followups/moving-numbers/ring_lattice_axes.py
python3 -B followups/moving-numbers/ring_lattice_axes_check.py
python3 -B followups/moving-numbers/ring_deadline_plot.py
python3 -B followups/moving-numbers/ring_deadline_plot_check.py
```

## Reconstruct the readings from controlled placements

Run these from the project root with Python 3.12 and assertions enabled.

```sh
python3 -B followups/moving-numbers/ring_count_decoder.py
python3 -B followups/moving-numbers/ring_count_decoder_check.py
python3 -B followups/moving-numbers/ring_count_blind.py
python3 -B followups/moving-numbers/ring_count_blind_check.py
```

## Timing references

Use Python 3.12 and NumPy 2.3.5. Run `python3 -B followups/moving-numbers/arrival.py` and `python3 -B followups/moving-numbers/phase.py`. Expect 64 four-site choices that can detect and identify every first arrival on the original box. The separate grid test checks 14,336 failed three-reading schedules and four large grids. See [arrival assumptions](followups/moving-numbers/ARRIVAL.md) and [phase assumptions](followups/moving-numbers/PHASE.md).

## Paired measurements and modular circles

Run `python3 -B followups/moving-numbers/twins.py` and `python3 -B followups/moving-numbers/circles.py` with NumPy 2.3.5. Expect 15,625 correct two-tick recoveries per known limit from 17 to 40 and 54,756 affine predictions. The deliberate failures are described in [the paired sensor study](followups/moving-numbers/TWINS.md) and [the circle experiment](followups/moving-numbers/CIRCLES.md). These checks run separately.

## Observing the first multiplication

See the [four experimental commands](followups/moving-numbers/OBSERVERS.md#replay) for the observation, transfer, unit and reuse studies. The observer should print 3,240 excluded pairs of columns and a maximum independent integer error of 281. The transfer test reports both recognized and rejected observations. The unit and reuse scripts deliberately include failures. These are separate from the numbered checks.

## Moving numbers

The [experimental follow-up](followups/moving-numbers/) uses the Python standard library. With assertions enabled, run

```sh
python3 -B followups/moving-numbers/verify.py
python3 -B followups/moving-numbers/audit.py
python3 -B followups/moving-numbers/bounded.py
```

Check for the final pair (6, 4), 61 cases on unchanged wiring and 40 complete integer runs. The failed controls are expected. These programs do not write files. The six-tick guarantee depends on range, timing and the explicit input encoding.

## Wave clock

From the public root with Python 3.12 and assertions enabled, run

```sh
python3 -B followups/wave-clock/demo.py --test
python3 -B followups/wave-clock/check_demo.py
```

The standard-library demo checks 625 combinations by adding readings of eight signed blocks and measures four complete examples. The second command uses NumPy 2.3.5 to check 625 full inputs at five times each. Look for `[2, 5, None, -1]` on a separate input and a final `PASS`. The [written arguments](followups/wave-clock/MATH.md) cover continuous curves. Neither program writes output files.

## Examples by topic

The commands below are a menu. Use the [index](EXPERIMENTS.md) for the full list.


### Angles and turning

Try `python run.py 291` to find a prime and a composite that can give the same arrow readings. Then use `python run.py 292` to see how a prepared interference pattern can distinguish primes from composites. Both use the Python standard library. For the [turn forecast](experiments/293-forecast/), `python run.py 293` uses bounds from two earlier waves. Their full checks are listed below under 156 and 167.

Run `python run.py 297` for the [square detector](experiments/297-square/). To see what can happen [between reliable winding readings](experiments/299-transient/), use `python run.py 299` and `python -B experiments/299-transient/check.py --details`. The incoming waves use estimates from 156 and 168.

Try `python run.py 302` for the [Fibonacci camera](experiments/302-scales/) or `python run.py 304` for a [square test with uneven turning](experiments/304-spectrum/). Run `python run.py 306` to see [which turn counts are possible](experiments/306-pair/) using the saved bounds from 299.

Run `python run.py 307` to compare [two launches of the same arrows](experiments/307-forcing/). Then try `python run.py 310` for the [bounds on their final directions](experiments/310-settled/). For the [midpoint between reliable readings](experiments/309-clock/), `python run.py 309` uses the same bounds from 299 as 306.

Run `python run.py 312` for the [full timing map](experiments/312-regions/) using the saved trajectories of 156 and 168. Try `python run.py 313` for the [correction to 307](experiments/313-correction/) or `python run.py 314` to [check a sum with three waves](experiments/314-add/).

Try `python run.py 315` for the [push that sends the final arrow up](experiments/315-tipping/) or `python run.py 317` for a [sum check in one release](experiments/317-single/). Run `python run.py 316` for the [four boundaries of the timing map](experiments/316-boundary/). The full verification of 316 includes the replays of 156, 168 and 316 below.

Run `python run.py 318` to see [how a simple prime test scores 92.50%](experiments/318-screen/) on one population and 50% on another. Use `python run.py 319` to [catch turns repeatedly disappearing and returning](experiments/319-switches/) or `python run.py 320` to [find a new range of answers by changing the time of observation](experiments/320-moving/). The last calculation uses the verified trajectories through 316.

Try `python run.py 321` to see [when one noisy angle reveals a count](experiments/321-noise/) or `python run.py 324` to [test cameras with finite precision](experiments/324-bins/). Both use the Python standard library. Run `python run.py 322` to [measure why turns change early](experiments/322-drift/) using NumPy and the speed bounds of 315. Use `python run.py 323` to [check the exact instants of change](experiments/323-transition/) using the trajectories and root bounds of 320.

Use `python run.py 325` to [compare two opposite changes in launch speed](experiments/325-asymmetry/) with NumPy and the bounds of 315. Run `python run.py 326` to [check which cycles have a guaranteed timing map](experiments/326-uniform/) at selected offsets using 312, 316 and 323. Run `python run.py 327` to [choose a time that stores a list of answers](experiments/327-retune/). Both 326 and 327 use standard Python. Try `python run.py 328` to [read a count by separating alternate bits](experiments/328-packing/) with NumPy.

Run `python run.py 329` to [compare readings at an unknown radius](experiments/329-radius/) or `python run.py 331` to [test long waits on the screened prime problem](experiments/331-waits/). Try `python run.py 330` to [bound how long an extra turn can remain possible](experiments/330-energy/) or `python run.py 332` to [tell which of two steady waves makes more turns](experiments/332-order/). All four use standard Python.

Run `python run.py 333` to [choose the radius by tossing coins](experiments/333-coins/) or `python run.py 335` to [read the count from one spot](experiments/335-precision/). Try `python run.py 334` to [bound the advantage over guessing on screened primes](experiments/334-rate/) or `python run.py 336` to [compare two waves that turn unevenly](experiments/336-current/). All four use standard Python.

Run `python run.py 337` to [choose the second reading after seeing the first](experiments/337-second/) or `python run.py 338` to [check a proposed product in a wave movie](experiments/338-product/). Try `python run.py 339` to [measure the extra cost of changing the count near a tick](experiments/339-neartick/) or `python run.py 340` to [aim a binary detector at both ends of an interval](experiments/340-aim/). All four use standard Python.

Run `python run.py 341` to [compare fixed and adaptive reading budgets](experiments/341-budget/), `python run.py 342` to [speed up a product check with several waves](experiments/342-layers/) or `python run.py 343` to [price several changes in winding near a tick](experiments/343-loops/). All three use standard Python.

Run `python run.py 344` to [check a product at radius one](experiments/344-carriers/), `python run.py 345` to [store a list of answers in the clock setting](experiments/345-unitclock/) or `python run.py 346` to [bound the fastest check with two pairs of waves](experiments/346-shifts/). All three use standard Python.

Try `python run.py 347` to [write a list of answers into short movies](experiments/347-wiring/) or `python run.py 348` to [recognize Fibonacci numbers from two directions](experiments/348-golden/). Both use standard Python.

Run `python run.py 349` to [track the sharp launches of 171 along their traveling edges](experiments/349-diamonds/). This needs a C++17 compiler with signed 128-bit integers such as GCC or Clang. The default check uses standard Python. For a full rerun and comparison use `python -B check.py --replay` in the printed build folder.

Try `python run.py 350` for the [screened prime test with perfect brightness comparisons](experiments/350-signs/). It uses standard Python.

Run `python run.py 351` for the [continuum check on both 72-block launches](experiments/351-pulses/). The default check relies on saved error maxima and terminal traces. A full comparison needs a C++17 compiler as in 349. Run `python -B check.py --replay --details` from the new build folder, or follow the [instructions to check the saved tables](experiments/351-pulses/#how-to-check-the-result).

Use `python run.py 352` for the [challenge of recognizing all squares](experiments/352-powers/). Try `python run.py 353` to [find powers in a known block](experiments/353-root/) and `python run.py 354` to [cover wider blocks](experiments/354-quadrature/). All three use standard Python.

Run `python run.py 355` to [bound the energy needed to escape a turn](experiments/355-dip/) or `python run.py 356` to [measure the value of a block hint](experiments/356-blocks/). Try `python run.py 357` to [count turns from brightness](experiments/357-bright/) and `python run.py 358` to [compare two local movies with three readings](experiments/358-pairs/). All four use standard Python.

### Counting with limited readings

Try `python run.py 359` for [opposite kicks at the same dip](experiments/359-kicks/) or `python run.py 361` to [count turns in one photograph](experiments/361-disks/). Run `python run.py 360` to [compare block and mark readings](experiments/360-marks/) and `python run.py 362` to [optimize one look over all positions](experiments/362-arcs/). All four use standard Python.

Try `python run.py 363` to [recognize every second Fibonacci term](experiments/363-oneangle/) or `python run.py 365` to [choose where to look after the first answer](experiments/365-looks/). Run `python run.py 364` to [compare photon budgets for three and four turns](experiments/364-photons/) or `python run.py 366` to [bound the wait for a turn to disappear](experiments/366-escape/). All four use standard Python.

Run `python run.py 367` to [bound the photon cost for a cloud of known size](experiments/367-extent/) or `python run.py 368` to [test a perfect fit on new lists](experiments/368-transfer/). Try `python run.py 369` to [predict the fate of a turn from a local reading](experiments/369-mode/) or `python run.py 370` to [find the closest false counts](experiments/370-records/). All four use standard Python.

Try `python run.py 371` to [choose a frame of a moving wave](experiments/371-frames/) or `python run.py 374` to [find one grid for two lists](experiments/374-frontier/). Run `python run.py 372` to [test a kick with no initial motion in the growing direction](experiments/372-tangent/) or `python run.py 373` to [find exactly what a local camera misses](experiments/373-span/). All four use standard Python.

Use standard Python for `python run.py 375` to [estimate the photon cost of a larger cloud](experiments/375-sharp/), `python run.py 376` to [compare growing motions on repeated dips](experiments/376-periods/) or `python run.py 377` to [try a perfect movie frame on new counts](experiments/377-clockfit/). Run `python run.py 378` to [search for a turn hidden from two cameras](experiments/378-screenwaves/). This search needs a C++17 compiler. Its independent check uses NumPy.

Use standard Python for `python run.py 379` to [compare the fastest motions on longer rings](experiments/379-fastest/) or `python run.py 380` to [combine launch grids into one noisy reading](experiments/380-grids/).

Run `python run.py 381` for a [continuum check of the permanent counts hidden from two cameras](experiments/381-twomovies/). This needs a C++17 compiler as in 351. The default check uses saved error maxima and final traces. For a full comparison run `python -B check.py --replay --details` in the new build folder or [replay against the originals](experiments/381-twomovies/#how-to-check).

Try `python run.py 382` to [find when alternation loses](experiments/382-transition/) or `python run.py 383` to [blur the launch grids](experiments/383-blur/). Run `python run.py 384` to [measure the effect of a misplaced rotation axis](experiments/384-rotate/) or `python run.py 385` to [divide the same photons among more readings](experiments/385-counts/). All four use standard Python.

With standard Python, use `python run.py 386` to [locate the critical dip](experiments/386-crossing/) or `python run.py 389` to [compare different ring sizes](experiments/389-switches/). Run `python run.py 388` to [find the six-view rule](experiments/388-cameras/). Try `python run.py 387` to [choose where to read three signs](experiments/387-arrows/) and `python run.py 390` to [check the comparison of complete answer sequences](experiments/390-projections/).

With standard Python, try `python run.py 391` for [what 137° of angle uncertainty hides](experiments/391-jitter/), `python run.py 392` for [when one of two dips reverses](experiments/392-crossover/) or `python run.py 393` for [the number of sites needed to sort primes](experiments/393-gaps/).

Run `python run.py 394` to [read a sign from two individually fair answers](experiments/394-shared/). A third answer added nothing with four phase directions. After scoring, the [unrestricted calculation](experiments/394-shared/README.md#best-possible-with-three-looks) showed that 45° directions chosen from earlier answers can raise the score from 75% to about 85.36%. Try `python run.py 396` for [the cost of recovering every bit of a count](experiments/396-capacity/).

Run `python run.py 395` for [two unequal dips that leave one turn](experiments/395-oneleft/). The default check uses saved bounds and endpoints. **Full verification requires** `python -B experiments/395-oneleft/check.py --details` to audit the launch, every join and all 160 polynomials. These three studies use standard Python.

With standard Python, try `python run.py 397` for [the cost of a perfect prime label](experiments/397-splits/) or `python run.py 398` for [why adding 257 costs sixteen extra sites](experiments/398-sorter/).

Run `python run.py 399` to [count every crossing in 395](experiments/399-singlezero/). Exactly one occurs, near time 1.25196921683222. The default check assumes the recorded center values and derivative data. **Full verification requires both** `python -B experiments/395-oneleft/check.py --details` and `python -B experiments/399-singlezero/check.py --details`. These use standard Python.

Run `python run.py 400` to see how [a sorter can score 47/48](experiments/400-ports/) while always getting 257 wrong. Use `python run.py 401` for [how far the sites can move](experiments/401-unique/) when every allowed count must have a small chance of error. Both use standard Python.

Run `python run.py 402` to [follow the growth of an imbalance](experiments/402-branch/) between two dips. Then use `python run.py 405` for [the crossing that leaves one turn](experiments/405-slip/). This uses the saved starting data of 402. **Full verification requires** the check of 402 in `python verify.py` and `python -B experiments/405-slip/check.py --details` to audit the steps, errors and crossing.

Use `python run.py 403` to check [how groups of sites interact](experiments/403-walks/), `python run.py 404` to [read a sign with 90% accuracy](experiments/404-four/) or `python run.py 406` to [test the lamp on 19 and 49](experiments/406-shells/). All five studies use standard Python.

Run `python run.py 407` to see why [a fifth reading changes the best strategy](experiments/407-blind/). Try `python run.py 408` for [how one lost turn can hide extra crossings](experiments/408-peaks/), using [the verified bounds of 405](experiments/405-slip/README.md#reproduce). Run `python run.py 409` for [the limits of the four-square lamp](experiments/409-steady/). All three use standard Python.

Run `python run.py 410` for [what lies between one and two surviving turns](experiments/410-boundaries/), `python run.py 411` for [the cost of a lamp that tolerates uneven turning](experiments/411-filter/) or `python run.py 412` for [how two running totals improve a sign test](experiments/412-exponent/). All three use standard Python.

Run `python run.py 413` to [test whether a number is a sum of three squares](experiments/413-shellgame/), `python run.py 414` to [measure the extra wait near a change of winding](experiments/414-delays/) or `python run.py 415` to [compare fixed and adaptive angle readings](experiments/415-lifts/). All three use standard Python.

Run `python run.py 416` to [time a certain prime decision](experiments/416-timing/), `python run.py 417` to [follow a two-turn dip inward](experiments/417-inbound/) or `python run.py 418` to [reduce the number of sweeps in a prime lamp](experiments/418-polynomial/). All three use standard Python.

Run `python run.py 419` to see [why one turn survives](experiments/419-oneturn/). The default check uses saved bounds. **Full verification requires** the check of 417 in `python verify.py` and `python -B experiments/419-oneturn/check.py --details`. Try `python run.py 420` to [compare two ways out of a standing wave](experiments/420-exits/) or `python run.py 421` for [a single light without separate channels](experiments/421-power/). All three use standard Python.

Run `python run.py 422` to [bound the number of switches](experiments/422-counting/), `python run.py 423` to [read parity from opposite arrows](experiments/423-diameters/) or `python run.py 424` to [find the speed limit for one light](experiments/424-threshold/). All three use standard Python.

Run `python run.py 425` to [prepare a reusable filter](experiments/425-doubling/), `python run.py 426` to [read a remainder](experiments/426-residues/) or `python run.py 427` to [track the shift of a simple switch](experiments/427-drift/). All three use standard Python. Run 427 uses the saved modes and solver of 402.

Run `python run.py 428` for the [average step](experiments/428-neighbors/), `python run.py 429` to [compare two competing pushes](experiments/429-weights/) or `python run.py 430` to [bracket a switch from two turns to one](experiments/430-bracket/). All three use standard Python. Run 429 uses 402 and 427. Run 430 uses 395 and 429. Its default check uses saved residuals and endpoints. **Full verification requires** the checks through 429 in `python verify.py` and `python -B experiments/430-bracket/check.py --details` to replay all 384 steps.

Run `python run.py 431` to [compare interleaved triangles](experiments/431-oddcycles/), `python run.py 432` for [two step averages](experiments/432-harmonics/) or `python run.py 433` for [a ring with a dim half](experiments/433-amplitudes/). Each uses standard Python and needs no prior tables.

Run `python run.py 434` for the [finite preparation bounds](experiments/434-finite/), `python run.py 435` to [compare useful harmonics](experiments/435-staircase/) or `python run.py 436` to [test errors at dim sites](experiments/436-noisy/). Each uses standard Python and needs no prior tables. The wave conclusions in 434 also rely on 429 and the full replay of 430 above.

Run `python run.py 437` for the [cost of changing the outcome](experiments/437-distance/), `python run.py 438` for [four averages at 400 sites](experiments/438-bandwidth/) or `python run.py 439` to [follow the bright stretch](experiments/439-together/). Each uses standard Python. Run 437 reads the coefficients from 427. Its wave conclusions also use 434 and the full replay of 430.

### Timing and precision

Run `python run.py 440` for the [half-weight motion](experiments/440-midpoint/), `python run.py 441` to [allow a full turn in one step](experiments/441-seam/) or `python run.py 442` to [compare speed limits near half](experiments/442-halfstep/). Each uses standard Python. Run 440 uses the tables from 402 and 427 and code from 402 and 429.

Run `python run.py 443` for the [outcome at equal weights](experiments/443-equal/), `python run.py 444` for [three averages on 400 sites](experiments/444-sines/) or `python run.py 445` to [choose directions by length](experiments/445-sparse/). Each uses standard Python. Run 443 reads the state from 440 and uses code from 395 and 430. For the full check of its 352 steps use `python -B experiments/443-equal/check.py --details`.

Run `python run.py 446` for the [early maximum](experiments/446-maximum/), `python run.py 447` to [move the sites](experiments/447-sites/), `python run.py 448` for the [three-direction rule](experiments/448-fourpoints/) or `python run.py 449` for the [single late crossing](experiments/449-latezero/). All four use standard Python. Run 446 reads tables from 427 and 443. Run 447 uses code from 444. Run 449 uses code from 395 and 399 and tables from 440 and 443. Its full check requires `python -B experiments/449-latezero/check.py --details` and the earlier full checks of 440 and 443.

Run `python run.py 450` for [one returning pulse](experiments/450-evolution/) and `python run.py 453` for [two powers of its signal](experiments/453-twoorders/). Compare the [Fibonacci clock](experiments/451-fibclock/) in `python run.py 451` with the [Pell clock](experiments/454-pelltime/) in `python run.py 454`. Try `python run.py 452` for [one brightness](experiments/452-native/), `python run.py 455` for [which times work](experiments/455-onlytime/) and `python run.py 456` for the [phase ripple](experiments/456-ripple/). All seven use standard Python.

With standard Python, run `python run.py 457` for [where the flash survives](experiments/457-nodes/), `python run.py 458` for [how to locate the pair](experiments/458-compass/) or `python run.py 459` to [recover the count from neighboring peaks](experiments/459-spectrum/).

Try `python run.py 460` for [both ends of a diameter](experiments/460-opposites/), `python run.py 461` for [six fixed brightness readings](experiments/461-sixsites/), `python run.py 462` for [five arrows at a time](experiments/462-sparse/) and `python run.py 463` for [two counts that look alike](experiments/463-masking/). All four use standard Python.

With standard Python, try `python run.py 464` for [the height difference](experiments/464-heights/), `python run.py 465` for [two almost identical pictures](experiments/465-twins/), `python run.py 466` for [ripples with a frequency limit](experiments/466-bands/) and `python run.py 467` for [when the larger count is Fibonacci](experiments/467-third/).

Run `python run.py 468` for [five cameras on a ring](experiments/468-grid/), `python run.py 469` for [three frames](experiments/469-movie/), `python run.py 470` for [prime and even counts](experiments/470-turns/) and `python run.py 471` for [one early frame](experiments/471-early/). All four use standard Python.

Try `python run.py 472` for [one turn to a million](experiments/472-ceiling/), `python run.py 473` for [first drop times](experiments/473-trigger/), `python run.py 474` for [a limit on noisy snapshots](experiments/474-aliases/) and `python run.py 475` for [zero versus one](experiments/475-zero/).

Compare `python run.py 476` for [halving the time](experiments/476-triangle/), `python run.py 477` for [waiting for drift](experiments/477-strobe/) and `python run.py 478` for [searching for a peak](experiments/478-peaks/). For weighted exposures use `python run.py 479` to [estimate the range](experiments/479-exposure/) and `python run.py 480` to [read the count](experiments/480-shutter/). Experiments 472 through 480 use standard Python.

Try `python run.py 481` for [two timed drops](experiments/481-ratio/) or `python run.py 482` for [the first peak](experiments/482-height/). Use `python run.py 483` to [compare clocks](experiments/483-drift/), `python run.py 484` for [fading peaks](experiments/484-pace/) and `python run.py 485` for [one camera](experiments/485-lap/).

Run `python run.py 486` for [unknown damping](experiments/486-gain/), `python run.py 487` for [small counts](experiments/487-small/), `python run.py 488` for [the Fibonacci test](experiments/488-marker/) or `python run.py 489` for [remapping brightness](experiments/489-order/). Experiments 481 through 489 use standard Python.

Try `python run.py 490` for [one mark with ripples](experiments/490-ripples/) or `python run.py 491` for [marker errors](experiments/491-tolerance/). Use `python run.py 492` to [search for failures](experiments/492-break/) and `python run.py 493` to [check the five-turn example](experiments/493-witness/).

Use `python run.py 494` for [three calibrated levels](experiments/494-gates/) or `python run.py 495` for [opposite cameras and Fibonacci](experiments/495-opposite/). Try `python run.py 496` for [subtracting the spatial mean](experiments/496-subtract/) and `python run.py 497` for [rechecking the five-turn case](experiments/497-repair/). Experiments 492 and 496 use NumPy. The other six in 490–497 use standard Python.

Run `python run.py 498` for [different ripple frequencies](experiments/498-sidebands/) with NumPy, or `python run.py 501` for the [continuous wave check](experiments/501-slow/). Use `python run.py 499` for [three derivative probes](experiments/499-array/) and `python run.py 500` for [four peak heights](experiments/500-placement/).

Try `python run.py 502` for [arbitrary pairs of sites](experiments/502-pairs/), `python run.py 503` for [one wide sensor](experiments/503-aperture/) and `python run.py 504` for [two frames](experiments/504-frames/). Experiments 499–504 use standard Python.

Run `python run.py 505` for [a shared set of four heights](experiments/505-overlap/), `python run.py 506` for [the phase estimate](experiments/506-separation/) or `python run.py 507` for [how the spacing helps twice](experiments/507-spacing/).

Use `python run.py 508` for [a third height](experiments/508-reflect/), `python run.py 509` for [one peak per marker](experiments/509-singletons/), `python run.py 510` for [the quarter lap](experiments/510-quarter/) and `python run.py 511` for [closer cameras](experiments/511-margin/). Experiments 505–511 use standard Python.

Try `python run.py 512` for [moving the brightness mark](experiments/512-window/), `python run.py 513` for [indistinguishable reports](experiments/513-mimic/) and `python run.py 514` for [the quarter-lap error limit](experiments/514-tolerance/).

Run `python run.py 515` for [two peaks farther apart](experiments/515-stride/), `python run.py 516` for [a block of peaks](experiments/516-block/), `python run.py 517` for [noise at an earlier mark](experiments/517-detune/) or `python run.py 518` for [a continuous range of marks](experiments/518-band/). Experiments 512–518 use standard Python.

Run `python run.py 519` for [one counting error](experiments/519-split/), `python run.py 520` for [two identical heights](experiments/520-slip/) or `python run.py 521` for [different fractions of the wait](experiments/521-alias/).

Use `python run.py 522` for [many counting errors](experiments/522-many/), `python run.py 523` for [a limit on correction](experiments/523-ceiling/), `python run.py 524` for [a short label](experiments/524-label/), `python run.py 525` for [the golden angle](experiments/525-golden/) or `python run.py 526` for [the limit near ten million turns](experiments/526-boundary/). Experiments 519–526 use standard Python.

Use `python run.py 527` for [a start one peak off](experiments/527-anchor/), `python run.py 528` for [a fixed gain error](experiments/528-gain/), `python run.py 529` for [a false stored height](experiments/529-false/) or `python run.py 530` for [calibration at launch](experiments/530-affine/).

Use `python run.py 531` for [an unknown starting peak](experiments/531-pilot/), `python run.py 532` for [a false reading before the countdown](experiments/532-trigger/) or `python run.py 533` for [the damped wave through successive swings](experiments/533-swings/).

Use `python run.py 534` for [a longer wait](experiments/534-timing/), `python run.py 535` for [the limits of choosing the final height](experiments/535-limits/), `python run.py 536` for [the last visible peak](experiments/536-visibility/) or `python run.py 537` for [choosing among three pairs](experiments/537-choice/).

Use `python run.py 538` for [the full train of peaks](experiments/538-horizon/), `python run.py 539` for [two adjacent starts](experiments/539-adjacent/), `python run.py 540` for [late returns](experiments/540-tail/), `python run.py 541` for [an independent numerical test of the wave response](experiments/541-response/) or `python run.py 542` for [rounding during delivery](experiments/542-rounding/).

Use `python run.py 543` for [a causal camera](experiments/543-causal/), `python run.py 544` for [a quantum eraser](experiments/544-eraser/), `python run.py 545` for [classical detector waves](experiments/545-detector/), `python run.py 546` for [storage in winding modes](experiments/546-density/) or `python run.py 547` for [the CHSH comparison](experiments/547-settings/).

Use `python run.py 548` for [the pilot limit](experiments/548-pilot/), `python run.py 549` for [convolution](experiments/549-mixing/), `python run.py 550` for [the oscillator decision](experiments/550-latch/), `python run.py 551` for [a traveling detector](experiments/551-packets/) or `python run.py 552` for [interacting pairs and storage costs](experiments/552-bonds/).

Use `python run.py 553` for [an eraser in spatial modes](experiments/553-coherent/), `python run.py 554` for [finite camera precision](experiments/554-precision/), `python run.py 555` for [traveling convolution inputs](experiments/555-transport/), `python run.py 556` for [the sign of two pulses](experiments/556-parity/) or `python run.py 557` for [joint output powers](experiments/557-ports/).

### Interacting waves and memory

Use `python run.py 558` for [a stream of discrete frames](experiments/558-frames/), `python run.py 559` for [recovery from sparse samples](experiments/559-inverse/), `python run.py 560` for [the calibrated detector](experiments/560-reference/), `python run.py 561` for [multiple quantum records](experiments/561-records/) or `python run.py 562` for [the halfway decision](experiments/562-early/).

Use `python run.py 563` for [separate and joint erasers](experiments/563-access/), `python run.py 564` for [three detector readings](experiments/564-curvature/), `python run.py 565` for [release and reversal](experiments/565-release/) or `python run.py 566` for [the detector’s conserved quantities](experiments/566-invariants/).

Use `python run.py 567` for [the traveling detector](experiments/567-relay/), `python run.py 568` for [one release clock](experiments/568-shared/) or `python run.py 569` for [the two-time crossing](experiments/569-certificate/).

Use `python run.py 570` for [two separated interactions](experiments/570-corridor/), `python run.py 571` for [detector strength](experiments/571-joint/), `python run.py 572` for [a third input sign](experiments/572-parity/) or `python run.py 573` for [the energy distribution](experiments/573-centroid/).

Use `python run.py 574` for [a shared crossing](experiments/574-coincidence/), `python run.py 575` for [the common-time proof](experiments/575-enclosure/) or `python run.py 576` for [a new receiver](experiments/576-receiver/).

Use `python run.py 577` for [two threshold tests](experiments/577-threshold/), `python run.py 578` for [six exclusions](experiments/578-exclusion/) or `python run.py 579` for [the precision of the extra bit](experiments/579-moment/).

Use `python run.py 580` for [changing the launch](experiments/580-origins/), `python run.py 581` for [receiver energy and momentum](experiments/581-output/), `python run.py 582` for [the energy of a short interaction](experiments/582-quartic/) or `python run.py 583` for [calibration by charge](experiments/583-offset/).

Use `python run.py 584` for [the effect of a longer flight](experiments/584-delay/) or `python run.py 585` for [bounds on a reversal](experiments/585-reversal/).

Use `python run.py 586` for [the energy change](experiments/586-changes/), `python run.py 587` for [a traveling record](experiments/587-cascade/), `python run.py 588` for [hidden angles](experiments/588-identity/) or `python run.py 589` for [three distinct ties](experiments/589-slope/).

Use `python run.py 590` for [a returning signal](experiments/590-echo/), `python run.py 591` for [intensity derivatives](experiments/591-phases/), `python run.py 592` for [quantum phase references](experiments/592-references/) or `python run.py 593` for [a six-link chain](experiments/593-stages/).

Use `python run.py 594` for [a clock that pays for contact](experiments/594-clockwork/), `python run.py 595` for [weak receivers](experiments/595-kernel/), `python run.py 596` for [loss of synchrony](experiments/596-rhythm/) or `python run.py 597` for [a quarter-lap wait](experiments/597-horizon/).

Use `python run.py 598` for [localized oscillations](experiments/598-trapped/), `python run.py 599` for [one real receiver](experiments/599-fronts/), `python run.py 600` for [two rhythms](experiments/600-beats/) or `python run.py 601` for [scattered pulses](experiments/601-scatter/).

Use `python run.py 602` for [a linear mirror](experiments/602-mirror/), `python run.py 603` for [uncertain timing](experiments/603-trigger/), `python run.py 604` for [finite resolution](experiments/604-resolution/) or `python run.py 605` for [the 512-peak bound](experiments/605-counter/).

Use `python run.py 606` for [a phase reference](experiments/606-compass/), `python run.py 607` for [one patterned profile](experiments/607-pattern/), `python run.py 608` for [a majority vote](experiments/608-majority/) or `python run.py 609` for [a product of two signs](experiments/609-product/).

Use `python run.py 610` for [resonant growth](experiments/610-resonance/), `python run.py 611` for [equal input energies](experiments/611-star/), `python run.py 612` for [fewer sensor sites](experiments/612-edge/) or `python run.py 613` for [the time to reversal](experiments/613-escape/).

Use `python run.py 614` for [a fourth wave](experiments/614-relay/), `python run.py 615` for [a tuned launch](experiments/615-tuning/) or `python run.py 616` for [timing and noise margins](experiments/616-margin/).

Use `python run.py 617` for [the cost of a longer path](experiments/617-distance/), `python run.py 618` for [the direction of the returning wave](experiments/618-turn/), `python run.py 619` for [a single intensity movie](experiments/619-movie/) or `python run.py 620` for [the limits of permanent memory](experiments/620-latch/).

Use `python run.py 621` to see [which receivers can miss the rotation](experiments/621-offset/).

Use `python run.py 622` to [calibrate the counter](experiments/622-calibration/) and `python run.py 625` to [compare eight rhythms](experiments/625-ratios/).
Try `python run.py 630` for the [exact repeat](experiments/630-return/). Its independent check can take several minutes.
Use `python run.py 632` to [compare an unfamiliar intensity to a fresh signal](experiments/632-contrast/). See [the calibration guide](CALIBRATION.md) for the timing controls and the fixed spatial experiment.

Use `python run.py 637` to [audit the old decisions](experiments/637-audit/), `python run.py 639` to [try a weaker third pulse](experiments/639-copy/) and `python run.py 641` to [replace it with a reflection](experiments/641-echoes/). See [what the observer computes](OBSERVER_AUDIT.md) for the controls that expose broken models.

### Other starting points

Use `python run.py 97` to compare exact and rounded ring readings or `python run.py 100` to follow the memory step by step. To check the saved projection measurements without repeating the long simulation, run `python -B experiments/93-shadows/check.py --details`. The larger 3D boxes need several gigabytes of memory. Regenerating all the timing, collision and long-time radiation studies can take hours.

Try `python run.py 272` for the [adaptive spin measurements](experiments/272-adaptive/) or `python run.py 275` for the [movie of a ring](experiments/275-movie/). Both use the Python standard library. To check the saved examples, run `python -B experiments/272-adaptive/check.py --details` or `python -B experiments/275-movie/check.py --details`.

Try `python run.py 285` for the [two-photon example](experiments/285-cascade/). Its [independent check](experiments/285-cascade/check.py) compares the polarization readings with the turn of the original wave. The [head-on collision](experiments/281-centre/) in `python run.py 281` uses NumPy. To repeat the calculation with a second solver, use the separate replay listed below.

## Longer replays

<details>
<summary>Additional replays for exact bounds and numerical comparisons</summary>

To reconstruct the exact grid launches and continuum residuals from the first step, also run the independent checks below. These take longer.

```sh
python -B experiments/119-launch/check.py --replay
python -B experiments/120-exact/check.py --replay
python -B experiments/121-decks/check.py --replay
python -B experiments/124-triples/check.py --replay
python -B experiments/128-seven/check.py --replay
python -B experiments/133-mesh/check.py --replay
python -B experiments/136-approach/check.py --replay
python -B experiments/139-contact/check.py --replay
python -B experiments/142-hidden/check.py --replay
python -B experiments/146-rebound/check.py --replay
python -B experiments/148-mixed/check.py --replay
python -B experiments/150-chains/check.py --replay
python -B experiments/153-odd/check.py --replay
python -B experiments/154-patterns/check.py --replay
python -B experiments/155-stencil/check.py --replay
python -B experiments/156-persist/check.py --replay
python -B experiments/158-phase/check.py --replay
python -B experiments/166-secant/check.py --replay
python -B experiments/167-power/check.py --replay
python -B experiments/168-scale/check.py --replay
python -B experiments/176-edge/check.py --replay
python -B experiments/183-slips/check.py --replay
python -B experiments/184-longer/check.py --replay
python -B experiments/185-disputed/check.py --replay
python -B experiments/189-perturb/check.py --replay
python -B experiments/191-midpoint/check.py --replay
python -B experiments/199-imaginary/check.py --replay
python -B experiments/203-packet/check.py --replay
python -B experiments/206-clockwave/check.py --replay
python -B experiments/213-symmetry/check.py --replay
python -B experiments/246-critical/check.py --replay
python -B experiments/248-global/check.py --replay
python -B experiments/253-span/check.py --replay
python -B experiments/257-correction/check.py --replay
python -B experiments/269-asymmetric/check.py --replay
```

Several additional comparisons use floating-point arithmetic. Recompute their trajectories or measurements separately.

```sh
python -B experiments/138-refine/check.py --replay
python -B experiments/144-mirror/check.py --replay
python -B experiments/160-binary/check.py --replay
python -B experiments/165-fold/check.py --replay
python -B experiments/171-split/check.py --replay
python -B experiments/175-modes/check.py --replay
python -B experiments/177-ramps/check.py --replay
python -B experiments/179-gain/check.py --replay
python -B experiments/182-saddle/check.py --replay
python -B experiments/187-transfer/check.py --replay
python -B experiments/190-return/check.py --replay
python -B experiments/241-branch/check.py --replay
python -B experiments/244-cusp/check.py --replay
python -B experiments/281-centre/check.py --replay --details
python -B experiments/287-passage/check.py --replay --details
python -B experiments/316-boundary/check.py --replay --details
```

</details>

<details>
<summary>Optional Lean proofs</summary>

Six optional proof files use Lean 4.28.0 and its standard library. They check the [seven-slot example](experiments/102-windows/Seven.lean), [how endpoint changes reach a local rule](experiments/108-fronts/Fronts.lean), [the energy induction](experiments/115-protect/Protection.lean), [the force bound](experiments/166-secant/Secant.lean), [the algebra of comparing two energies](experiments/168-scale/Force.lean) and [the integer separation argument](experiments/348-golden/Gap.lean). The energy proofs assume the relevant local identities or inequalities. The spatial estimates and rounding checks are separate.

```sh
lean experiments/102-windows/Seven.lean
lean experiments/108-fronts/Fronts.lean
lean experiments/115-protect/Protection.lean
lean experiments/166-secant/Secant.lean
lean experiments/168-scale/Force.lean
lean experiments/348-golden/Gap.lean
```

</details>

<details>
<summary>Reference runs on Linux and macOS</summary>

The first three experiments were also rerun on Apple silicon with Python 3.12.15, NumPy 2.3.5 and Apple Clang 17. The classifications, both reconstructed mergers and all 432 harvested lengths agreed with the Linux runs. Some floating-point values differed. The largest absolute difference in the ring tables was about 0.0000016 in a minimum vector length. The replay samples agreed numerically. Experiments 04 through 137 use the Mac results. The original runs from 138 through 648 used offline Linux containers. These are notes on the original runs. Checks here are internal to the project.

</details>
