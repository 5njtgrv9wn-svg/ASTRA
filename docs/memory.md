# ASTRA memory on Apple silicon

The CRM wing–body–tail display grid has **14,254,224 physical cells** and **16,452,384 padded cells**. Its production Metal buffers total **8.812 GiB**, or **0.618 GiB per million physical cells**. The original startup sequence briefly holds about **11.258 GiB** of major arrays at once. A staged transfer of geometry and state reduces this startup estimate to **8.905 GiB**. These are allocation estimates. Budget separately for runtime overhead, wall sampling, output and other processes on a unified-memory machine.

## Estimate an existing grid

Run [the estimator](../tools/memory.py) from the project root with Python 3.9 or newer. It uses the standard library and runs offline. Supply an existing native grid directory or its NMF file. A standalone NMF file is enough to plan a run before generating coordinates.

```sh
python3 tools/memory.py grids/crm_wbt_display/display
python3 tools/memory.py --grid grids/onera_m6/coarse/grid.nmf --json
python3 tools/test_memory.py
```

Read each line independently. **Metal buffers** gives the single-precision buffer payload. For a staged transfer, compare **host setup**, **staged transfer**, **staged iteration** and **staged output** to find the largest modeled stage. The original rows show the earlier allocation sequence. The CPU rows give capacity after the implicit matrices have been allocated. The final column always uses one million physical cells at the given mesh proportions. Recalculate after changing the number or shape of blocks.

Use `--json` for integer byte counts under `stage_bytes`, individual allocations under `metal_buffer_bytes` and `host_metadata_bytes`, and normalized values under `gib_per_million_cells`. The `checked` list identifies the inputs used. Invalid input produces a nonzero exit status and a message on standard error.

The reader checks block dimensions, face ranges, complete coverage without overlaps, join sizes after the swap flag, and symmetry conditions on thin sides. Reversed ranges and self-joins are supported. When matching files exist, it also checks the little-endian PLOT3D header and length and the JSON mesh counts and wall names. It skips coordinate data. Use `solver/bin/cfd --check-grid DIR` for coordinate agreement across joins, actual symmetry planes, cell volumes and mesh metrics.

The following examples use generated native grids. The middle two rows show the increase in padding when the same airfoil mesh is split.

| Grid | Physical cells | Padded cells | Metal buffer bytes |
|---|---:|---:|---:|
| Flat plate, medium | 13,056 | 70,000 | 40,139,204 |
| RAE 2822, coarse, one block | 36,864 | 194,000 | 111,215,204 |
| RAE 2822, coarse, eight blocks | 36,864 | 208,000 | 119,267,924 |
| ONERA M6, coarse | 1,497,600 | 1,730,736 | 996,508,612 |
| CRM wing–body–tail, display | 14,254,224 | 16,452,384 | 9,462,007,204 |

## Reconstruct the buffer count

Use the point counts in `grid.x` or `grid.nmf`. Subtract one in each direction to get each block's cell dimensions `i, j, k`. The two ghost layers on each face belong to each block individually. A block with one cell through its thickness still stores five layers.

| Quantity | Definition | CRM display |
|---|---|---:|
| C | Sum of i × j × k | 14,254,224 |
| N | Sum of (i + 4)(j + 4)(k + 4) | 16,452,384 |
| P | Sum of (i + 1)(j + 1)(k + 1) | 14,786,742 |
| B | Block count | 18 |
| J | Directed ghost copies, four per joined face cell | 1,414,848 |
| F | Physical boundary faces, omitting the two thin sides in 2D | 346,408 |
| L | Sum of i × k, the number of j-lines | 275,880 |
| R | Sum of j × k, the number of i-rows | 91,552 |

For a map row, multiply the absolute differences of the two pairs of point indices to count face cells. Count the first side of each join once and multiply by four for both directions and both layers. For the remaining rows count the physical faces once. The 18-block padding overhead is 15.42%. The cost per physical cell changes when a mesh is repartitioned.

The production allocation in `solver/metal/gpu.mm` uses 143 floats and one byte per padded cell. The 143 floats comprise 26 geometry values, 14 current and saved state values, 75 entries in three 5 × 5 implicit matrices, seven residuals, five turbulence values, three mass fluxes, one time-step value and 12 update and work values. Gradients and face fluxes occupy the diagonal matrix storage in a different phase. The scalar solver reuses another matrix. The diagnostic option to keep gradients separately adds 72N bytes.

Let `m(x) = max(16, x)` in bytes. The exact production sum of requested buffer lengths, including minimum allocations, is

```text
573 N
+ 2 m(4 J) + 2 m(28 F)
+ m(8 L) + m(8 (floor(L / 64) + 1))
+ 20 + 2 m(4 (6 B + 9)) + 16 + m(20 R)
= 9,462,007,204 bytes for CRM display.
```

The extra terms are the join lists, boundary records and outside states, line and partial reductions, sweep control, two indirect dispatch tables, counters and row norms. The largest single buffer is geometry at 1,711,047,936 bytes. The GPU uses single precision. Shared Metal storage counts once even when the CPU reads the same addresses.

## Overlapping allocations

The following stage estimates use 2³⁰ bytes per GiB. For the host vectors, `cap(x)` is the next power of two at least as large as a positive count, with `cap(0) = 0`. This models libc++ growth from repeated appends on this Mac. With `Y = Σj` and `Z = Σk`, the main host flags, join lists, face data, outside states, row and line vectors occupy approximately

```text
A = N + 8 cap(J) + 84 cap(F) + 28 F
    + 12 [2 cap(R) + cap(R + Y) + cap(R + Z) + cap(L)]
  = 99,552,128 bytes for CRM display.
```

| Stage | Main arrays held at once | GiB |
|---|---|---:|
| Host setup | A, point coordinates (24P), double metrics (208N), float geometry and initial state (132N) | 5.633 |
| Original Metal construction | A, coordinates, float geometry and state, all Metal buffers | 11.258 |
| Staged Metal construction, after transfer | A and all Metal buffers | 8.905 |
| Staged iteration with wall sampling | Previous row plus estimated wall pages | 8.956 |
| Staged field output | Previous row plus one float field (4C), excluding surface text | 9.009 |

The original constructor allocates all Metal work arrays before releasing the host geometry and state. Clearing the mesh vectors with an empty initializer list also retains their capacity on this libc++ build. Swapping them with empty vectors releases 24P bytes of storage. Copying each geometry or state array and releasing it before allocating the implicit workspace removes another 132N bytes of overlap. Together those changes save about 2.353 GiB at that stage. Both sequences release the double metrics before Metal construction.

The host maps zero-filled work arrays lazily. Their virtual address ranges can be much larger than the pages touched in a Metal run. After sharing the state, geometry and eddy viscosity and dropping the old state, the remaining host work mappings span 220N bytes. Wall sampling writes gradients and turbulence data for each wall-adjacent cell and its first ghost. For the 150,992 display wall faces, the 301,420 distinct cell indices touch approximately 3,322 pages of 16 KiB across those three arrays. This adds 54,427,648 bytes assuming page-aligned mappings. Full diagnostic downloads would touch many more pages.

The field writer reuses a 4C-byte buffer across variables, then uses a separate buffer of that size for the sensor. The surface CSV string can still be live during the write. A restart reads the existing eight-field file (32C bytes) into a string before Metal construction and may temporarily copy it. The estimates omit text buffers, small control structures, memory allocator rounding, libraries, thread stacks and Metal runtime overhead. They are unsuitable as a hard physical-memory limit.

## CPU comparison

A CPU solve retains the mesh points and double metrics. It also forms the directional Jacobians and factored line matrices. After the first implicit update the dominant array capacity in bytes is approximately

```text
24 P + A + (208 + 8 + s (96 + 50 d + 50)) N + 7 (s − 4) F
```

Here `s` is 4 bytes for single or 8 for double and `d` is 2 or 3 active flux directions. The 96 solver reals include state, work arrays and geometry. Each direction adds two matrices. The two line factors add 50 reals and two integers. The last term adjusts the outside states already counted as single in `A`. The display grid gives **21.875 GiB in single** or **40.026 GiB in double** of array capacity, respectively 1.535 and 2.808 GiB per million physical cells. These figures include virtual allocations and exclude temporary reductions and thread-local line work.

## Small verification on Apple M6

On the 136 × 96 × 1 flat-plate grid, 13,056 physical cells occupy 70,000 padded slots. The formula gives 40,139,204 bytes, exactly the value reported by `GpuSolver::bytes()`. A capacity check retained all 637,872 coordinate bytes after empty-list assignment and zero after swap.

An original and a staged-transfer build each ran with `--device gpu --precision single --max-iter 3` on that mesh. Both reached the requested iteration cap, returning status 3. The history, fields, field metadata, forces, sensor and surface files were byte-identical. With `/usr/bin/time -l` the original and staged builds reported 62.70 and 55.03 MiB maximum resident set size, and 75.97 and 74.77 MiB peak memory footprint. These short measurements check the handoff and output. They establish neither convergence nor the peak process footprint of the full CRM run.

## Full aircraft measurement

The [display calculation](validation.md#independent-checks-of-the-display-run) on an Apple M6 with 16 GiB of unified memory used the staged transfer, a fresh start and the standard output settings. The mesh and solver were built in a clean checkout. To reproduce the measurements, use the [display instructions](reproduce.md#check-the-full-sstm-calculation) and time the solver alone.

| Quantity | Bytes | GiB |
|---|---:|---:|
| Metal buffers, summed allocations | 9,462,007,204 | 8.812 |
| Estimated staged startup arrays | 9,561,559,332 | 8.905 |
| Estimated staged output arrays | 9,673,003,876 | 9.009 |
| Maximum resident set size, macOS | 6,370,557,952 | 5.933 |
| Peak memory footprint, macOS | 9,699,303,872 | 9.033 |

The solver reported 8,565.2 s. External timing gave 8,575.6 s including startup and mesh reading. The largest estimated array total occurs during output. The measured peak footprint exceeded that estimate by 25.1 MiB. The process counters aggregate the whole run and do not identify the time of peak usage. Resident set size and footprint measure different aspects of the same process. Adding the two would double count memory. A measured footprint on this machine also leaves system memory pressure, swap and other applications to consider when planning a new run.

## Matched transfer measurements on the ONERA M6

For a direct comparison, the [original build](https://github.com/5njtgrv9wn-svg/ASTRA/commit/6ace4e62507f32b7fa691dde4c486837f04a796b) and [staged build](https://github.com/5njtgrv9wn-svg/ASTRA/commit/0d0c4a0276c0663a3b62215e834563f06e9becea) used the same three 3.06° grids on the same Mac. Each run stopped at the preset limit of three iterations. The goal was to exercise initialization, iteration and export. All six returned status 3 as expected. See the [six process records and output checksums](results/transfer.csv).

| Cells | Original RSS (MiB) | Staged RSS (MiB) | Original footprint (MiB) | Staged footprint (MiB) | Footprint reduction |
|---:|---:|---:|---:|---:|---:|
| 1,497,600 | 1,231.91 | 994.53 | 1,215.61 | 1,004.50 | 17.37% |
| 2,573,824 | 2,060.42 | 1,658.58 | 2,046.80 | 1,667.64 | 18.52% |
| 4,966,272 | 3,876.23 | 3,105.70 | 3,862.03 | 3,114.47 | 19.36% |

On the largest wing grid the measured peak footprint fell by 747.56 MiB. On each grid the forces, fields, field description, sensors, surface and history agreed byte for byte. The status records agreed apart from commit and timing. The measurements cover one pair of runs per grid. The full aircraft run above used the staged build alone.

To repeat, build both revisions in separate directories and prepare the standard levels once with `tools/grids.sh 3`. From the checkout with the prepared grids, set `exe` to the absolute path of the chosen solver, `level` to the resolution and `dest` to a new directory for this run. Repeat with the other executable, keeping the case and grid fixed.

```sh
/usr/bin/time -l "$exe" --case cases/onera_m6.json --grid "grids/onera_m6/$level" \
  --device gpu --precision single --max-iter 3 --flux roe --limiter van_albada \
  --sst-a1 0.31 --out "$dest"
```
