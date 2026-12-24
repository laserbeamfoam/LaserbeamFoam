# Mesh study of the 1.2 m/s track

The track at 195 W and 1.2 m/s (the calibration case of the
[validation](../README.md)) was run on three uniform meshes of cubic cells,
5, 3.33 and 2.5 µm, in a box larger than that of the tutorial cases. This
page says what was run, how it was measured and what it cost.

Only the three meshes that were run are reported. No value is extrapolated
to zero cell size.

![Width against depth on the three meshes](meshStudy.png)

*The arrows go from each mesh to the next finer one. The bars are the
standard deviation along the measurement window. The shaded box is ±10 % of
the experimental values and is drawn only as a guide.*

---

## What was run

| Case | Cell (µm) | Cells x × y × z | Cells | Cores |
|------|-----------|-----------------|-------|-------|
| `wide_5um`    | 5    | 100 × 100 × 360 | 3 600 000  | 128  |
| `wide_3.33um` | 3.33 | 150 × 150 × 540 | 12 150 000 | 512  |
| `wide_2.5um`  | 2.5  | 200 × 200 × 720 | 28 800 000 | 1024 |

The three cases are the same except for the mesh, the domain decomposition
and the time step of the cooling (see below).

- **Box:** 500 × 500 × 1800 µm (`x` across the track, `y` vertical, `z`
  along the scan), against 300 × 380 × 1400 µm in `v1200_5um` and
  `v1200_3.33um`.
- **Track:** 1200 µm long, from `z = 300` to `z = 1500 µm`, on the axis
  `x = 250 µm`. There are 300 µm between each end of the track and the end
  walls, and 250 µm between the axis and each side wall.
- **Plate and gas:** the plate is 150 µm thick, as in the tutorial cases,
  with 350 µm above it.
- **Powder:** 2718 particles ([`location`](location)) cut from the same
  discrete element bed as the tutorial cases, with the same rule (the
  particles whose centre lay more than 30 µm above the plate were removed).
- **Everything else** is as in `v1200_5um` and `v1200_3.33um`: laser
  (195 W, 1.2 m/s, radius 50 µm), material properties with the calibrated
  resistivity, numerical schemes, 1 ms of cooling after the laser is
  switched off, and the solver of "Solver version" of the
  [validation](../README.md).
- **Output:** the fields were written every 20 µs instead of every
  1 ms, so that an interrupted run could be resumed.
- **Time step:** `maxDeltaT` is 1e-8 s while the laser is on, on the three
  meshes. During the cooling it is 1e-7, 5.44e-8 and 3.54e-8 s on the 5,
  3.33 and 2.5 µm meshes (the values of the tutorial cases, scaled with the
  cell size to the power 1.5).

### Why the box is larger

A first run with 2.5 µm cells in the box of `v1200_5um` lost metal through
the top. In a second one, in a box 500 µm high and 300 µm wide, liquid metal
from the start of the track reached a side wall. Both were discarded. As the mesh is
refined, the mound of metal behind the start of the track grows and the
liquid spreads further sideways, so the three meshes were run again in a
box that is wider, taller and longer at both ends.

### Building the cases

The case files are not stored in this folder. Each case is a copy of
`../cases/v1200_3.33um` with these changes:

| File | Change |
|------|--------|
| `system/blockMeshDict` | box of 500 × 500 × 1800 µm and the number of cells of the table above |
| `system/bedPlateDict` | `xmax 0.0005`, `zmax 0.0018` |
| `system/setFieldsDict` | plate box up to `(500e-6 150e-6 1800e-6)` |
| `constant/location` | the file [`location`](location) of this folder |
| `constant/timeVsLaserPosition` | from `(0.00025 2e-05 0.0003)` at `t = 0` to `(0.00025 2e-05 0.0015)` at `t = 0.001` |
| `system/controlDict` | `writeInterval 2e-05` |
| `system/controlDict.cooling` | `maxDeltaT` of the mesh (see above) |
| `system/decomposeParDict` | `(4 4 8)`, `(4 8 16)` and `(8 8 16)` subdomains |

---

## How the melt pool was measured

With the metallographic mode of SimToPC and the same settings as the
validation (see "How the melt pool is measured" of the
[validation](../README.md)): width of the fusion zone in the row of cells
just below the plate top, depth from the plate top to the lowest melted
cell that is metal at the final time, one cross-section per cell along the
track, and the mean over a 400 µm window. The only setting that changes is
the lateral range searched, which is the 500 µm of this box.

### How the measurement window was found

By the rule of the validation, applied to the three cases together so that
they are measured over the same part of the track:

1. The width and the depth are measured in every cross-section along the
   track and smoothed with a running median of 50 µm.
2. The steady stretch of a case is the longest stretch in which the
   smoothed width and the smoothed depth both stay within ±5 µm of their
   median over that stretch.
3. The window starts 50 µm after the latest start of the three steady
   stretches, rounded up to a multiple of 50 µm, and is 400 µm long.
4. The window must end inside the steady stretch of every case.

In µm from the start of the laser:

| Case | Steady stretch | Window | Cross-sections in the window |
|------|----------------|--------|------------------------------|
| `wide_5um`    | 252.5–1157.5 | 350–750 | 80  |
| `wide_3.33um` | 215.0–1131.7 | 350–750 | 120 |
| `wide_2.5um`  | 286.3–1131.3 | 350–750 | 160 |

The latest start is 286.3 µm; 50 µm later is 336.3 µm, rounded up to
350 µm. The window, 350–750 µm from the start of the laser, is
`z = 650` to `1050 µm` in the box, and it ends before 1131.3 µm, the
earliest end of the steady stretches.

The window is not the same as that of `v1200_5um` and `v1200_3.33um`
(450–850 µm), because the rule gives each set of cases its own window: in
this box the steady stretches start earlier.

---

## Results

| Case | Width (µm) | Depth (µm) | Fill (%) | Experiment (µm) | Difference, width / depth |
|------|------------|------------|----------|-----------------|---------------------------|
| `wide_5um`    | 137.5 ± 3.2 | 60.0 ± 0.0 | 96.7 | 122 / 65 | +12.7 % / −7.7 % |
| `wide_3.33um` | 133.4 ± 2.5 | 63.3 ± 0.0 | 94.7 | 122 / 65 | +9.3 % / −2.6 % |
| `wide_2.5um`  | 130.7 ± 1.8 | 64.9 ± 1.4 | 92.9 | 122 / 65 | +7.1 % / −0.1 % |

Mean ± standard deviation over the cross-sections of the window. The width
was taken one row lower in 8 cross-sections of `wide_3.33um` and in 1 of
`wide_2.5um`.

From one mesh to the next:

| Refinement | Cell size | Width | Depth |
|------------|-----------|-------|-------|
| 5 → 3.33 µm   | −33 % | −4.1 µm (−3.0 %) | +3.3 µm (+5.6 %) |
| 3.33 → 2.5 µm | −25 % | −2.7 µm (−2.0 %) | +1.6 µm (+2.5 %) |

- Both quantities change in the same direction at each refinement, towards
  the experiment, and by less at the second refinement than at the first.
- The change of the depth roughly halves from the first refinement to the
  second. That of the width falls by about a third. The difference between
  the two widths of the last refinement (2.7 µm) is of the size of the
  scatter of the width along the window (1.8 to 3.2 µm).
- The results still depend on the mesh at 2.5 µm: the last refinement
  changed the width by 2.0 % and the depth by 2.5 %. Mesh independence is
  not claimed.
- A depth is a whole number of cells: 12 cells on the 5 µm mesh, 19 on the
  3.33 µm mesh and, on the 2.5 µm mesh, 26 in 113 of the 160 cross-sections,
  25 in 26 and 27 in 21. Each depth is therefore known to within one cell.

### The two boxes

The 5 and 3.33 µm meshes were run in both boxes:

| Cell (µm) | Box 300 × 380 × 1400 µm, window 450–850 µm | Box 500 × 500 × 1800 µm, window 350–750 µm |
|-----------|-------------|-------------|
| 5    | 138.4 ± 2.9 / 60.0 ± 0.0 | 137.5 ± 3.2 / 60.0 ± 0.0 |
| 3.33 | 132.6 ± 1.9 / 63.3 ± 0.0 | 133.4 ± 2.5 / 63.3 ± 0.0 |

Width / depth in µm. The depths are the same and the widths differ by less
than 1 µm, which is less than their scatter along the window. The powder
under the track and the window are not the same in the two boxes, so this
is a comparison of two tracks under the same conditions and not of the box
alone.

---

## Checks made on the runs

- **Metal conservation.** The volume of metal printed by the solver fell by
  156, 72 and 102 µm³ (5, 3.33 and 2.5 µm meshes) between the first and the
  last time step: 0.00010 %, 0.00005 % and 0.00007 % of the metal in the
  box. It fell in several hundred to two thousand small steps, the largest
  of 6 µm³, and not at once. Through which boundary it left was not
  measured.
- **Track and walls.** The metal of the track that melted and is metal at
  the final time stays at least 117 µm from the side walls and 200 µm from
  the end walls, and reaches at most 293 µm above the bottom of the box,
  207 µm below its top.
- **Spatter.** The cells next to the walls and the top were searched for
  cells that melted at some time (`meltHistory > 0`):
  - `wide_3.33um`: none.
  - `wide_5um`: one cell of the top row was liquid for 9 time steps and
    holds no metal at the end.
  - `wide_2.5um`: one cell of the top row was liquid for 28 time steps and
    holds no metal at the end; and a spatter droplet of one cell stuck to
    a side wall, 51 µm above the plate and 314 µm from the start of the
    laser, before the start of the measurement window.

---

## Cost

The runs were made on nodes of 128 cores, one MPI rank per core.

| Case | Cells | Cores | Nodes | Wall time (h) | Node-hours | Core-hours |
|------|-------|-------|-------|---------------|------------|------------|
| `wide_5um`    | 3 600 000  | 128  | 1 | 17.3 | 17  | 2 220  |
| `wide_3.33um` | 12 150 000 | 512  | 4 | 23.3 | 93  | 11 930 |
| `wide_2.5um`  | 28 800 000 | 1024 | 8 | 36.0 | 288 | 36 885 |
| Total | | | | | 398 | 51 035 |

Each run is 2 ms of physical time (1 ms with the laser on and 1 ms of
cooling) in about 110 000 to 120 000 time steps. Halving the cell size,
from 5 to 2.5 µm, multiplied the number of cells by 8 and the cost by 17.

---

## Files

- [`results/simtopcSummary.csv`](results/simtopcSummary.csv): the summary
  written by SimToPC for the three cases.
- `results/<case>/metallographic_profile.csv`: the width and the depth of
  every cross-section along the track.
- [`runs.csv`](runs.csv): cores, wall time, cost and change of the volume
  of metal of each run.
- [`location`](location): the particles of the powder bed.
- [`plotMeshStudy.py`](plotMeshStudy.py): prints the tables of "Results"
  and draws the figure from the files above.

The fields of the runs (about 50 GB) are not stored here.
