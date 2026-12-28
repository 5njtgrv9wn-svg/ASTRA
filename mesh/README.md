# Structured mesh generators

Generators are C++ (Apple clang only), not Python with numpy as PLAN.md section 6.4 first said:
nothing has to be downloaded, and 4.8 M point smoothing runs quickly. Everything else follows PLAN.md sections 5 and 6.

`make -C mesh` builds every `src/<name>.cpp` into `bin/<name>`.

| File | Purpose | Owner |
|---|---|---|
| `src/grid.hpp` | block, patch, PLOT3D and map-file writer | checks |
| `src/spacing.hpp` | geometric and Vinokur spacing | 2-D |
| `src/cmesh2d.hpp` | C-mesh method: conformal map, near-orthogonal lines, points placed by arc length | 2-D |
| `src/gen2d.cpp` | airfoil C-meshes: `bin/gen2d <case> <level> <grids root>` | 2-D |
| `src/gen3d.cpp` | wing and airplane meshes, same arguments | 3-D |
| `src/check.cpp` | independent reader, quality gate, writes `grid.json`: `bin/check <grid folder>` | checks |
| `src/plot.cpp` | mesh figures | checks |

2-D C-mesh index order: i starts at the outflow end of the **upper** wake, goes along the upper surface to the
leading edge, back along the lower surface, and out along the lower wake. With j away from the wall and k along +y
this is right-handed.

`make -C mesh test` runs the checker on good and deliberately damaged grids.
`bin/check` writes `grid.json`, or `check.json` when another tool made `grid.json`.
A generator may write `exceptions.txt` into a grid folder: `block imin imax jmin jmax kmin kmax reason` per line, in cells.
It excuses small angles only, and every entry must be reviewed by a person or the team lead.

Run from the project root. Prefix the `bin/` commands below with `mesh/`. The [grid driver](../tools/grids.sh) prepares all levels.

- `bin/gen2d <case> <level> <root> [--shape F.bsp] [--shock X0 X1 DS | --no-shock]`: `naca0012` (formula) and `rae2822` (`model/shapes/rae2822.bsp`).
- `bin/adapt2d <grid> <sensor.bin> <out> [--ds D] [--shape F.bsp]`: moves lines toward high sensor values. Single-block meshes only.
- `bin/split2d <grid> <out> [--i N1,..] [--j M1,..]`: cuts a C-mesh into blocks; the default is 8. Adapt first, then split.
- `bin/oc2d <grid> <out>`: turns a C-mesh into a truly different three-block layout, an inner C region inside an O-mesh. Used for `grids/rae2822_oc` (stage 2b).

Run `mesh/bin/check` on every output; it writes the new `grid.json`.

3-D, real ONERA M6 with its round tip: `bin/gen3d onera_m6 <level> grids`, from `model/shapes/onera_m6.bsp`, code in `src/roundtip3d.hpp`.
Cells per level, including the layers leaving the wing (`nj`) and the cap (`kout`), are one table at its top. All three levels pass the gate;
`exceptions.txt` lists one cell. Level `trial` (under 1 million cells) is for development only. Schedule larger levels one at a time.
`bin/gen3d onera_m6_shock <level> grids` gives the same blocks with the streamwise cells gathered at both shocks; their places are the
tables `kRear` and `kFront`. `page_shock.py` builds its page.

3-D: `bin/gen3d m6_standin <level> grids` (wing) and `bin/genwb3d wb_standin <level> grids` (wing and body) build trial shapes, not the M6 or CRM. `bin/genwb3d crm_wb <level> grids` builds the real CRM wing and body (`crm_layout.md`). `bin/gentail3d crm_wbt <level> grids grids/crm_wb_v2/<level>` adds the tail; for fine, the last folder is `grids/crm_wb_v2/fine_tail`, made with `bin/genwb3d crm_wb fine_tail <root>`. The largest airplane mesh, for display, takes the level `display`: `bin/genwb3d crm_wb display <root>`, then `bin/gentail3d crm_wbt display grids <root>/crm_wb/display`, which writes `grids/crm_wbt_display/display` (14.25 million cells, about 4 minutes, 2.2 GB); its page comes from `page_display.py`.
Run large jobs one at a time. Use the generated quality report for each mesh level. The early coarse and medium growth issue was addressed by increasing the number of wall-normal layers.
`page_stage1.py`, `page_stage2.py`, `page_stage3.py`, `page_stage4.py`, `page_stage4b.py` and `page_standin.py` build the figure pages.
