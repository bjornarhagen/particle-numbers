# Experiment 02  ·  Can a wave make its own loop?

Imagine a box of tiny arrows. Every arrow starts with the same length and direction. Each gets one sideways push with a random strength and sign that vary smoothly through the box. The arrows interact with their neighbors, stretch, shrink and turn. No loop or vortex is placed in the box. A vortex core appears along a curve where both components of the arrow vanish.

There are two kinds of circles in this experiment. A **spatial loop** is a closed curve formed by those zeros. A **circle of preferred directions** means an arrow at rest is equally comfortable facing any direction in its own plane. The second model removes that preference for a circle of states. Both models still use two real components, so wherever the arrow has nonzero length it has a direction angle.

## What happened

Each entry counts trials with at least one closed loop passing the size, clearance and winding checks at a sampled time. The 32 random patterns were reused across settings. The finer grid repeats the first eight patterns. All units are dimensionless.

| Preferred directions | Kick RMS | 64³ grid | 128³ grid |
| --- | ---: | ---: | ---: |
| Any | 0.6 | 1 / 32 | 1 / 8 |
| Any | 0.8 | 32 / 32 | 8 / 8 |
| Any | 1.0 | 32 / 32 | 8 / 8 |
| One | 1.0 | 0 / 32 | 0 / 8 |
| One | 1.8 | 31 / 32 | 7 / 8 |

The clearest comparison holds the kick at 1.0. Choosing a single preferred direction greatly reduced the formation of large, verified loops. Two of those 32 runs still contained a small or near-wall closed curve. Increasing the kick to 1.8 brought large loops back. On the fine grid, one of the eight matched trials at 1.8 changed from a pass to a miss. These are exploratory counts, with strengths chosen after pilot runs on seed 42. They do not establish a universal threshold.

At t = 20, 24, 32, 48 and 64 the main 64³ runs had no detected closed curves, even when the size check was removed. Some open strands lasted longer. Energy is deliberately dissipated and there is no ongoing drive. The continuous model loses energy at a rate equal to 0.10 times the volume integral of the squared field speed. That precludes a perpetually repeating, moving state with constant total energy.

## How to read the two events

Both examples are selected close-ups. The paths include tiny closed curves that the main counting rule would omit. The field evolves over the entire 32-unit box before cropping. The displayed tube thickness is only for visibility. Times are model units and the two replays use different playback speeds.

- **Any direction** uses trial 5 at 0.6. On the 256³ grid the first loop is visible at 2.90 and the second at 3.65. The two contours at 3.80 connect to one at 3.85. The last contour is gone by 5.65. All three grids show this merger. The coarsest also shows a brief extra loop around 4.4 that the finer two miss.
- **One direction** uses trial 1 at 1.8. On the 256³ grid the first loop is visible at 1.75 and the second at 1.90. Two contours at 1.95 connect to one at 2.00. The loop is gone by 2.25. The 128³ grid also resolves the merger, while the coarsest misses the two-loop stage.

The two cases have different initial kicks. Use the matched rows in the table for a controlled comparison.

The **winding** counts the turns of the arrow along a small circle surrounding one strand, like a bracelet around a piece of wire. Each probe has to return to its starting direction, so the net turn is a whole number if the arrow stays continuous and nonzero on that circle. At 3.75 and 3.85 in the first example, all five probes per contour measured one turn in magnitude. The same happened at 1.95 and 2.00 in the second. The sign depends on how the tracer happens to order a curve. The probes move with the curves. These local readings cannot be added as if they were conserved particle labels. Nothing here demonstrates the emergence of arithmetic or stable number species.

## Reproduce the runs

Use Python 3 with NumPy and a C++17 compiler on Linux or macOS. The original runs used Python 3.12.16, NumPy 2.3.5 and GCC 14.2. The scripts compile a shared library locally. Run the commands in order in a fresh copy, as the simulations replace the included tables. Use WORKERS=1 to reduce parallel memory use if necessary. The 256³ replays need about 1 GB of free memory plus Python overhead and temporary disk space for the cropped fields.

    python3 -m pip install numpy==2.3.5
    python3 study.py
    python3 overview.py
    python3 one_minimum.py
    python3 overview.py one_minimum.csv
    python3 focus.py
    python3 tracking.py
    python3 probes.py

## Equations and numerical choices

The arrow u has two components at each point of three-dimensional space. Time is the evolution variable. With e = (1,0), the equation is

    u_tt + 0.10 u_t = Laplacian(u) + (1 - |u|²) u + b (e - u)
    u(0) = e
    u_t(0) = (0, speed × f)

The local energy is (|u|² − 1)² / 4 + b |u − e|² / 2. At b = 0 all unit directions minimize it. At b = 1 it reduces to |u|⁴ / 4 − u₁ plus a constant, with a unique minimum at e. The field can pass through zero in both cases.

- **Box and kick.** The cube has side length 32 and reflecting walls with zero normal derivative. No faces are identified. A cell-centered second-order finite difference solver uses step length h = 32/N and time step 0.4 h. The scalar f is a zero-mean, unit-RMS random cosine series with indices 0 through 16 on each axis. Independent normal coefficients are filtered by exp(−1.15² |k|² / 2) before normalization. Seeds run from 20261221 to 20261252. The same coefficients are evaluated on each grid.
- **Detection.** Each cube between sample points is split into six tetrahedra. Piecewise linear interpolation gives zero segments, which are connected across matching triangular faces. A candidate must close, stay at least 1 unit from every wall and span at least 2 units along some axis. Five transverse probes of radius 0.55 sample the field by trilinear interpolation at 48 points apiece. A pass requires five consistent windings of +1 or five of −1 and no phase jump of 0.9π or more. This filter explicitly selects unit winding. It cannot establish that higher windings are impossible. The artificial ring, line and uniform states in study.py are detector tests only.
- **Time sampling.** The 64³ trials sample times 1 through 16, then 20, 24, 32, 48 and 64. The 128³ repeats end at 24 for any direction and 12 for one direction. Short events can fall between samples. The event replays use every solver step in the time window.
- **Tracking.** Each four-dimensional space-time cell is divided into 24 simplices. Within each simplex the two simultaneous zeros form a polygon when the intersection is nondegenerate. Shared edges connect the polygons into surfaces. The code checks for escape through the crop and compares both time boundaries with the independent 3D tracer. A connected sheet with two incoming loops, one outgoing loop and Euler characteristic −1 supports a merger in this interpolation. Grid comparisons test its sensitivity. This reconstruction does not prove the exact continuum history.
- **Local probes.** For the close-ups, probes.py records all signed windings without applying the pass filter. It uses radius 0.16, 96 samples and five positions on each contour. On some very small contours a fixed-radius probe can catch another part of the curve or fail to resolve the turn. In particular, use caution at 3.65 in the first event and at 1.75 and 2.20 in the second.

## Files

- study.csv and one_minimum.csv give one row per trial and observation time. The optional flipped_interior column repeats the geometric test with the tetrahedra reflected along one axis. Counts at different times can include the same loop.
- event.csv and strict_event.csv give topology between successive snapshots for each grid. A time interval can contain a whole event whose endpoints miss it.
- paths.json and strict_paths.json hold the 256³ close-ups. Each entry in frames lists all closed curves at the matching entry in times. A curve is an ordered list of [x,y,z] coordinates rounded to five decimals. The last vertex repeats the first.
- probes.csv gives the local turn measurements in the two 256³ events. Rank 1 is the longest curve in that frame. Rank is reassigned every frame.

## Related research

These papers cover related models and methods. The runs and counts above come from the supplied code.

- [Kobayashi and Cugliandolo, 2016](https://arxiv.org/abs/1609.02431) study vortex tangles in a three-dimensional complex field after a thermal quench.
- [Guo and colleagues](https://www.mcs.anl.gov/papers/P5324-0315.pdf) describe tracking vortices through space and time in superconductor simulations.
