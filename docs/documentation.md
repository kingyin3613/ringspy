# Documentation

[Home](../README.md) · [Getting Started](getting-started.md) · **Documentation** · [3D Reconstruction](reconstruction.md) · [Gallery](gallery.md)

Complete reference for RingsPy mesh generation (`ringspy run`, `ringspy batch`, `ringspy outline`, and the Python API). For reconstructing lattices from 3D voxel images / CT scans, see [3D Reconstruction](reconstruction.md).

## Contents

- [CLI and Python API](#cli-and-python-api)
- [Input Parameters (TOML / `Config`)](#input-parameters-toml--config)
  - [Reference TOML Template](#reference-toml-template)
  - [Cell Placement & Radial Growth](#cell-placement--radial-growth)
  - [Growth Ring Shape Parameters](#growth-ring-shape-parameters)
  - [Hardwood Parameters (Vessels and Rays)](#hardwood-parameters-vessels-and-rays)
  - [Clipping Box & SVG/DXF Outlines](#clipping-box--svgdxf-outlines)
  - [Longitudinal Extrusion, Taper, Spiral Grain & Fibers](#longitudinal-extrusion-taper-spiral-grain--fibers)
  - [Material, Mesh Operations & Outputs](#material-mesh-operations--outputs)
- [Feature Guides](#feature-guides)
  - [Radial Growth Rules & Lloyd's Relaxation](#radial-growth-rules--lloyds-relaxation)
  - [Hardwood Features: Vessels and Rays](#hardwood-features-vessels-and-rays)
  - [Growth Ring Shape](#growth-ring-shape)
  - [Taper and Spiral Grain](#taper-and-spiral-grain)
  - [Clipping Outline from SVG or DXF](#clipping-outline-from-svg-or-dxf)
  - [Fibers of Various Lengths & Tapered Ends](#fibers-of-various-lengths--tapered-ends)
- [Quick 2D Preview, Plotting & Colour Palette](#quick-2d-preview-plotting--colour-palette)
- [Output Files](#output-files)
- [Abaqus Element Sets & Per-Ring Materials](#abaqus-element-sets--per-ring-materials)
- [Batch Generation](#batch-generation)
- [Graph Export (PyTorch Geometric)](#graph-export-pytorch-geometric)
- [Cell, Wall and Ring Statistics](#cell-wall-and-ring-statistics)

---

## CLI and Python API

### Command-line interface

```bash
ringspy run <config.toml> [--seed INT] [--path DIR] [--geoName NAME] [--preview]
ringspy batch <config.toml> [--seeds SPEC] [--set NAME=V1,V2,...] [--jobs N] [--path DIR] [--geoName NAME] [--preview]
ringspy outline <file.svg|file.dxf> [--tolerance MM] [--scale FACTOR] [--center X Y]
ringspy reconstruct <config.toml> [--volume FILE] [--path DIR] [--geoName NAME]
```

`python -m ringspy ...` is equivalent to `ringspy ...`.

### Python API

```python
import ringspy

# Load, modify, and run
config = ringspy.load_config("examples/wood_cube.toml").replace(seed=7, stlFlag=False)
result = ringspy.generate(config)

# Or pass a TOML path or dict directly with keyword overrides
result = ringspy.generate("examples/wood_cube.toml", seed=7, geoName="wood_cube_7")

# Quick 2D preview (equivalent to generate(..., previewFlag=True))
prev = ringspy.preview("examples/wood_cube.toml", cellsize_sparse=0.03)
```

`ringspy.generate()` returns a `Result` object containing:
- **Paths & scalar properties:** `output_dir`, `nParticles`, `nvertex`, `nridge`, `nbeamElem`, `mass`, `bulk_volume`, `bulk_density`, `porosity`, `preview` (`True` for preview runs, where 3D properties are `None`).
- **Clipped 2D mesh & labels:** `vertices` (one beam per vertex), `ridges` (cell walls as pairs of vertex indices), `boundary_points`, `ring_shape`, `radii`, `site_type` (`0` fiber, `1` vessel, `2` ray), `vertex_ring` (`0` for the heart, then `1, 2, ...`), `vertex_dense`, `vertex_boundary`, `vertex_thickness`, `vertex_vessel`, `vertex_ray`, and `ridge_ring`, `ridge_dense`, `ridge_boundary`, `ridge_vessel`, `ridge_ray`.
- **Statistics & graph:** `cell_stats`, `ring_stats`, `wall_stats`, `summary()`, `plot(...)`, and `graph` (when `graphFlag = true`).

> **Legacy template scripts:** Scripts written for RingsPy <= 1.1 that call `ringspy.MeshGenTools` functions step by step still work. Their placement functions (`CellPlacement_Binary`, `CellPlacement_Binary_Lloyd`, `CellPlacement_Honeycomb`) accept an optional `rng` argument (an integer seed or `numpy.random.Generator`) for reproducible placement.

---

## Input Parameters (TOML / `Config`)

All lengths are in **millimeters (mm)**, angles in **radians**, and density in **tonne/mm³** (for compatibility with Abaqus mm-tonne-s units). Any parameter omitted from a TOML file or `ringspy.Config(...)` takes its default value (the values in [`examples/wood_cube.toml`](../examples/wood_cube.toml)). Unknown or misspelled parameter names raise an error with a suggestion. Boolean flags accept `true`/`false` (as well as legacy `'on'`/`'off'` strings).

### Reference TOML Template

```toml
geoName = "wood_cube"
path = "meshes"                 # output folder: files go to meshes/wood_cube/

# Cell placement
radial_growth_rule = "binary"   # binary, binary_lloyd, regular_hexagonal, or a saved *_sites.npy file
iter_max = 500                  # increase for a more regular geometry
print_interval = 500            # progress printing interval
seed = 2023                     # random seed; omit for a different geometry on every run

# Radial cell growth
r_min = 0                       # inner radius of generation domain
r_max = 4                       # outer radius of generation domain
nrings = 4                      # number of rings
width_heart = 0.3               # default: 0.3 * (r_max - r_min) / nrings
width_sparse = 0.7              # default: 0.7 * (r_max - r_min) / nrings
width_dense = 0.3               # default: 0.3 * (r_max - r_min) / nrings
generation_center = [0, 0]

cellsize_sparse = 0.02          # a number, or one value per ring: [0.024, 0.020, 0.022, 0.018]
cellsize_dense = 0.01
cellwallthickness_sparse = 0.006
cellwallthickness_dense = 0.010
transition = "abrupt"           # abrupt, linear, or sigmoid
transition_width = 1.0          # fraction of the sparse part over which transition occurs

# Shape of the growth rings (circles by default; see examples/wood_eccentric.toml)
ring_ellipticity = 1.0
ring_ellipse_angle = 0.0
ring_eccentricity = 0.0
ring_eccentricity_angle = 0.0
ring_waviness = 0.0
ring_wave_order = 3
ring_wave_phase = 0.0

# Hardwood features (see examples/hardwood_ring_porous.toml)
vessel_fraction = 0.0           # 0: softwood (no vessels)
vessel_size = 0.05
vessel_arrangement = "diffuse"  # diffuse or ring
vessel_zone = 0.5
# ray_spacing = 0.3             # omit for no rays
ray_width = 0.02
ray_cell_length = 0.1

# Clipping box
boundaryFlag = true
box_shape = "square"            # square, triangle, hexagon, or polygon
box_center = [0, 0]
box_size = 4.0

# Longitudinal direction
nsegments = 2                   # increase for smoother longitudinal transition if theta is large
theta_min = 0                   # radian
theta_max = 0.05                # radian
z_min = 0
z_max = 4.0                     # default: box_size (or polygon's largest width)
long_connector_ratio = 0.02     # longitudinal joint length = ratio * segment_length
stem_taper = 0.0
# grain_angle = [0.02, 0.06, 0.08, 0.05]

# Material
skeleton_density = 1.5e-9       # tonne/mm3

# Mesh operations
merge_operation = true          # merge cell walls shorter than merge_tol
merge_tol = 0.01
precrackFlag = false
precrack_widths = 0.1

# Output files
stlFlag = true                  # binary STL of the connector volumes
inpFlag = true                  # Abaqus input file
inpType = "Abaqus"
save_sites = false              # save *_sites.npy, *_radii.npy (and *_types.npy for hardwoods)
graphFlag = false               # save *-graph.npz (PyTorch Geometric layout)
statsFlag = false               # save *-cells.csv, *-rings.csv, *-walls.csv
previewFlag = false             # stop after 2D tessellation and clipping, save <geoName>.png
```

### Cell Placement & Radial Growth

| Parameter | Default | Description |
|---|---|---|
| `geoName` | `"wood_cube"` | Geometry name; files are written to `<path>/<geoName>/`. |
| `path` | `"meshes"` | Output root directory (relative to the working directory of `ringspy run`). |
| `radial_growth_rule` | `"binary"` | `"binary"`, `"binary_lloyd"`, `"regular_hexagonal"`, or a saved `*_sites.npy` file name. |
| `iter_max` | `500` | Maximum placement iterations per ring for non-overlapping particles. Larger values yield more centroidal Voronoi cells ([CVT](https://en.wikipedia.org/wiki/Centroidal_Voronoi_tessellation/)). |
| `print_interval` | `500` | Print placement progress every *n* placed cell particles. |
| `seed` | `None` | Non-negative integer for reproducible placement (written to the report log). If omitted, uses NumPy's global random state. |
| `sites_dir` | `None` | Search directory (and its parents) for a `*_sites.npy` growth rule; defaults to the TOML file's folder. |
| `r_min`, `r_max` | `0`, `4` | Inner and outer radii of the toroidal cell placement domain. |
| `nrings` | `4` | Total number of growth rings. |
| `width_heart`, `width_sparse`, `width_dense` | `0.3`, `0.7`, `0.3` × `(r_max - r_min) / nrings` | Widths of the innermost heart ring, sparse (earlywood) bands, and dense (latewood) bands. |
| `generation_center` | `[0, 0]` | `[x, y]` coordinates of the growth domain center (pith). |
| `cellsize_sparse`, `cellsize_dense` | `0.02`, `0.01` | Cell sizes for sparse and dense bands. Accepts a single number or a list of length `nrings` (innermost first; heart takes the dense value of the first ring). |
| `cellwallthickness_sparse`, `cellwallthickness_dense` | `0.006`, `0.010` | Wall thicknesses for sparse and dense bands. Also accepts a single number or a list of length `nrings`. |
| `transition` | `"abrupt"` | Change from sparse to dense within a ring: `"abrupt"` (step), `"linear"`, or `"sigmoid"` (S-curve). |
| `transition_width` | `1.0` | Outer fraction `(0, 1]` of the sparse band over which `"linear"` or `"sigmoid"` transitions occur (see [`examples/wood_gradual.toml`](../examples/wood_gradual.toml)). |

### Growth Ring Shape Parameters

| Parameter | Default | Description |
|---|---|---|
| `ring_ellipticity` | `1.0` | Ratio of long to short axis (`>= 1`; `1.0` = circles). |
| `ring_ellipse_angle` | `0.0` | Direction of the long axis (radians from the x-axis). |
| `ring_eccentricity` | `0.0` | Rings are `(1 + e)` times wider towards `ring_eccentricity_angle` and `(1 - e)` times opposite (`e + waviness < 1`). |
| `ring_eccentricity_angle` | `0.0` | Direction (radians) of the wider side. |
| `ring_waviness` | `0.0` | Amplitude of wavy ring outline as a fraction of the radius (`>= 0`). |
| `ring_wave_order` | `3` | Number of wave crests around the circumference (`>= 1`). |
| `ring_wave_phase` | `0.0` | Angle (radians) of the first crest. |

### Hardwood Parameters (Vessels and Rays)

*(Requires `radial_growth_rule = "binary"`.)*

| Parameter | Default | Description |
|---|---|---|
| `vessel_fraction` | `0.0` | Area fraction covered by vessels in their zone (`[0, 1)`; `0` = softwood). |
| `vessel_size` | `0.05` | Width of vessel cells (mm). |
| `vessel_arrangement` | `"diffuse"` | `"diffuse"` (even over all rings, e.g. maple) or `"ring"` (ring-porous earlywood only, e.g. oak). |
| `vessel_zone` | `0.5` | Inner fraction `(0, 1]` of the sparse band holding vessels when `vessel_arrangement = "ring"`. |
| `ray_spacing` | `None` | Circumferential spacing of rays (mm); omit for no rays. |
| `ray_width` | `0.02` | Width of ray cells across the ray (mm). |
| `ray_cell_length` | `0.1` | Radial spacing between ray cells along a file (mm). |

### Clipping Box & SVG/DXF Outlines

| Parameter | Default | Description |
|---|---|---|
| `boundaryFlag` | `true` | Generate neat cell-wall boundaries along the clipping box perimeter. |
| `box_shape` | `"square"` | `"square"`, `"triangle"`, `"hexagon"`, or `"polygon"`. |
| `box_center` | `[0, 0]` | `[x, y]` center of the clipping box (or bounding-box center for an SVG/DXF outline). |
| `box_size` | `4.0` | Side length for `square`, `triangle`, and `hexagon`. |
| `box_polygon` | `None` | For `box_shape = "polygon"`: vertex list `[[x1, y1], ...]` of any simple polygon (convex or non-convex, either winding order) or the path to an `.svg`/`.dxf` file (relative to the TOML file). |
| `box_polygon_tolerance` | `None` | Douglas-Peucker simplification tolerance (mm) for SVG/DXF outlines (recommended: set to `merge_tol`). |
| `box_polygon_scale` | `1.0` | Scale factor applied to SVG/DXF coordinates after unit conversion to mm. |

### Longitudinal Extrusion, Taper, Spiral Grain & Fibers

| Parameter | Default | Description |
|---|---|---|
| `nsegments` | `2` | Number of longitudinal segments (`segment_length = (z_max - z_min) / nsegments`). Increase for smoother twist or finer fiber-end grids. |
| `theta_min`, `theta_max` | `0`, `0.05` | Twist angles (radians) of the 2D mesh around `generation_center` at `z_min` and `z_max`. |
| `z_min`, `z_max` | `0`, `box_size` | Longitudinal bounds. If `z_max` is omitted for a polygon box, defaults to `z_min +` polygon's largest width. |
| `long_connector_ratio` | `0.02` | Longitudinal joint length as a fraction of `segment_length`. |
| `stem_taper` | `0.0` | Scales top cross-section linearly to `(1 + stem_taper)` times bottom cross-section (`> -1`). |
| `grain_angle` | `None` | Spiral grain angle (radians) of fibers to the stem axis: single value or list of length `nrings`. |
| `fiber_length` | `None` | Mean fiber length (mm) for variable-length fibers (lognormal). If omitted, all grains are cut into `nsegments` uniform segments. |
| `fiber_length_cov` | `0.3` | Coefficient of variation of the lognormal fiber length distribution. |
| `taper_length` | `0.15 * fiber_length` | Length (mm) over which a cell tapers toward its end. |
| `taper_ratio` | `0.15` | Relative cross-section size at a tapered cell end (`0` to `1`; `1` = blunt ends). |

### Material, Mesh Operations & Outputs

| Parameter | Default | Description |
|---|---|---|
| `skeleton_density` | `1.5e-9` | Substance (cell-wall) density in tonne/mm³. |
| `merge_operation` | `true` | Delete 2D cell walls shorter than `merge_tol` and merge their vertices to avoid sub-resolution walls or tiny FEM stable time increments. |
| `merge_tol` | `0.01` | Minimum cell-wall length threshold (mm) when `merge_operation = true`. |
| `precrackFlag` | `false` | Insert pre-cracks for notched specimens. |
| `precrack_nodes` | `None` | List of crack line segments `[[x1, y1, x2, y2], ...]`. Required for `box_shape = "polygon"`; otherwise defaults to a horizontal crack of length `0.1 * box_size` through `box_center` starting `0.12 * box_size` from the left edge. |
| `precrack_widths` | `0.1` | Width of the pre-cracks (mm). |
| `stlFlag` | `true` | Export binary STL surface of connector volumes. |
| `inpFlag` | `true` | Export simulation input file. |
| `inpType` | `"Abaqus"` | Target simulation solver format (`"Abaqus"`). |
| `save_sites` | `false` | Save `<geoName>_sites.npy`, `<geoName>_radii.npy` (and `<geoName>_types.npy` for hardwoods) for reuse via a `.npy` growth rule. |
| `graphFlag` | `false` | Export 2D cell mesh as `<geoName>-graph.npz` (PyTorch Geometric layout). |
| `statsFlag` | `false` | Export cell, ring, and wall statistics CSVs. |
| `previewFlag` | `false` | Stop after 2D tessellation and clipping, saving `<geoName>.png` without 3D extrusion. |

---

## Feature Guides

### Radial Growth Rules & Lloyd's Relaxation

![Binary radial growth rule diagram showing heart, sparse, and dense rings](../contents/growth_rule_binary.png)

RingsPy supports four options for `radial_growth_rule`:
- **`"binary"`:** Packs non-overlapping circular particles ring by ring with alternating sparse (earlywood) and dense (latewood) cell sizes around a dense central heart. With `transition = "linear"` or `"sigmoid"`, both cell placement and vertex wall thickness vary smoothly over the outer `transition_width` fraction of each sparse band, while keeping the sharp step back to earlywood at each ring boundary (see [`examples/wood_gradual.toml`](../examples/wood_gradual.toml)).
- **`"binary_lloyd"`:** Applies [Lloyd's algorithm](https://en.wikipedia.org/wiki/Lloyd's_algorithm) radially from `generation_center` to produce more regular centroidal Voronoi cells rapidly (see [`examples/wood_cube_lloyd.toml`](../examples/wood_cube_lloyd.toml) and the animation in the [Gallery](gallery.md#radial-growth-and-lloyds-relaxation)).
- **`"regular_hexagonal"`:** Generates a regular hexagonal lattice (honeycomb) using `hexalattice` (install `pip install "ringspy[hex]"`; see [`examples/honeycomb_hex.toml`](../examples/honeycomb_hex.toml) and [`examples/honeycomb_tri.toml`](../examples/honeycomb_tri.toml)).
- **`"<name>_sites.npy"`:** Reloads saved cell positions (together with its `_radii.npy` and optional `_types.npy` partners created by `save_sites = true`) so you can remesh the exact same cells with different clipping boxes, wall thicknesses, or extrusion settings (see [`examples/saved_sites.toml`](../examples/saved_sites.toml)).

### Hardwood Features: Vessels and Rays

With `radial_growth_rule = "binary"`, hardwood vessels and rays are placed *before* the fibers are packed around them, so the fibers keep clear and vessel/ray Voronoi cells emerge at their target sizes:

- **Vessels (`vessel_fraction`, `vessel_size`, `vessel_arrangement`, `vessel_zone`):**
  - `vessel_arrangement = "diffuse"` distributes vessels evenly across every growth ring (e.g. maple or birch; [`examples/hardwood_diffuse.toml`](../examples/hardwood_diffuse.toml)).
  - `vessel_arrangement = "ring"` restricts vessels to the inner `vessel_zone` fraction of the sparse (earlywood) band in each ring (e.g. oak or ash; [`examples/hardwood_ring_porous.toml`](../examples/hardwood_ring_porous.toml)).
  - The central heart contains no vessels.
- **Rays (`ray_spacing`, `ray_width`, `ray_cell_length`):**
  - Rays are radial files of cells starting at the edge of the heart; new rays insert in between whenever circumferential spacing reaches `1.5 * ray_spacing`, keeping spacing within `0.75–1.5 * ray_spacing` outward.
  - Cells along a ray are spaced radially by `ray_cell_length` (with random jitter) and have width `ray_width`. Fibers and vessels are excluded from the corridor between cells of a ray so every ray remains continuous.
  - *Voronoi tessellation note:* where `ray_width` is smaller than neighboring fibers, ray cells come out roughly as wide as those fibers (walls lie halfway between sites), and a cell stays roughly as long as it is wide regardless of how large `ray_cell_length` is (a larger value simply spreads ray cells further apart along the file), matching uniseriate rays in a transverse section.
- **Labels & outputs:** Every site carries `result.site_type` (`0` fiber, `1` vessel, `2` ray; persisted in `<geoName>_types.npy` when `save_sites = true`). Walls and vertices are labelled via `result.ridge_vessel`, `result.ridge_ray`, `result.vertex_vessel`, and `result.vertex_ray` (a wall shared by a vessel and a ray cell counts as a vessel wall). These propagate into `.vtu` cell data (`Vessel`, `Ray`), Abaqus element sets (`VesselBeams`/`VesselTConns`/`VesselLConns`, `RayBeams`/`RayTConns`/`RayLConns`), graph node/edge features, and a `HARDWOOD` section in the report log. Variable-length fibers (`fiber_length`) also work with hardwoods.

### Growth Ring Shape

By default, growth rings are concentric circles around `generation_center`. Three parameters deform the shared ring shape scaled from `generation_center`:
- **`ring_ellipticity`** (`>= 1`) and **`ring_ellipse_angle`**: elliptical rings whose long axis equals the ring radius and is `ring_ellipticity` times the short axis.
- **`ring_eccentricity`** and **`ring_eccentricity_angle`**: rings `(1 + e)` times wider towards the angle and `(1 - e)` times opposite, shifting progressively off the pith (as in reaction wood).
- **`ring_waviness`**, **`ring_wave_order`**, and **`ring_wave_phase`**: wavy ring outlines with `ring_wave_order` crests of relative amplitude `ring_waviness`.

This defines a ring coordinate `result.ring_shape.rho(points)` (`MeshGenTools.RingShape`) that equals the ring radius on every boundary. `binary` and `binary_lloyd` placements, hardwood vessels and rays, wall-thickness profiles, and ring labels all use `rho(points)` instead of Euclidean distance. `result.ring_shape.boundary(result.radii[k])` returns the *k*-th ring outline for plotting, and non-circular runs write a `RING SHAPE` section to the report log. See [`examples/wood_eccentric.toml`](../examples/wood_eccentric.toml).

### Taper and Spiral Grain

In addition to the rigid twist from `theta_min` to `theta_max` around `generation_center`:
- **`stem_taper`** linearly scales the cross-section about `generation_center` along *z* so the top face at `z_max` is `(1 + stem_taper)` times the bottom face at `z_min` (e.g. `-0.1` is 10% narrower at the top).
- **`grain_angle`** sets the spiral grain angle (radians) of fibers relative to the stem axis, in the tangential direction of positive twist. It can be a single angle for all rings or a list with one value per ring (anchored at each ring's midpoint, linearly interpolated in between, `0` at the pith so twist remains finite, and held constant beyond the outermost ring). A point at radial coordinate *r* turns by `tan(grain_angle) * (z - z_min) / r` on top of the rigid twist, allowing the fiber angle to vary or even reverse sign from pith to bark. With shaped rings, the angle follows the ring coordinate.

Both work together with `fiber_length`. Because grains lean, ParaView connector cross-sections orient along the leaning grains (`MeshGenTools.ConnectorTangents`); `MeshGenTools.ExtrudeLayers` computes layer vertex coordinates and `MeshGenTools.GrainAngle` computes the radial angle profile. See [`examples/wood_spiral.toml`](../examples/wood_spiral.toml).

### Clipping Outline from SVG or DXF

With `box_shape = "polygon"`, `box_polygon` accepts either explicit vertices `[[x1, y1], ...]` (see [`examples/dogbone.toml`](../examples/dogbone.toml)) or a path to an `.svg` or `.dxf` file relative to the TOML file (see [`examples/dogbone_svg.toml`](../examples/dogbone_svg.toml) and [`examples/dogbone.svg`](../examples/dogbone.svg)):

- **Supported primitives:** the shape enclosing the largest area is extracted — for SVG, paths (largest-area subpath; commands `M/L/H/V/C/S/Q/T/A/Z`, absolute or relative, with curves flattened), `polygon`, `polyline`, `rect`, `circle`, or `ellipse` (with element/group transforms applied and the y-axis flipped so the drawing is not mirrored); for DXF, closed `LWPOLYLINE`/`POLYLINE` (bulges flattened), closed loops of `LINE` and `ARC`, or `CIRCLE`.
- **Units & placement:** converted to mm from SVG `width`/`viewBox` (else 96 dpi) or DXF `$INSUNITS` (else as drawn), scaled by `box_polygon_scale`, and translated so the bounding-box center sits at `box_center`.
- **Simplification:** `box_polygon_tolerance` applies Douglas-Peucker simplification so finely digitised or curved outlines do not leave many tiny edges. Set it to `merge_tol` because polygon-aware merging never moves polygon corners or shortens polygon edges, and skips merges that would pull a wall outside a narrow notch.
- **Non-convex polygon tips:** keep `boundaryFlag = true` for non-convex polygons so narrow tips cannot break into loose pieces; pre-cracks require explicit `precrack_nodes`. Like triangles, polygon `.inp` files write only the set of all nodes (side node sets are written for `square`, and for `hexagon` when `geoName` contains `hydrostatic_` or `uniaxial_`).
- **Inspecting an outline:**
  ```bash
  ringspy outline specimen.svg --tolerance 0.01
  ```
  prints the simplified vertices as a ready-to-paste `box_polygon = [...]` line. In Python, use `config.polygon_vertices()` or `ringspy.outline.read_outline(file, tolerance, scale, center)`.

### Fibers of Various Lengths & Tapered Ends

Without `fiber_length`, every grain is split into the same `nsegments` segments, placing all longitudinal joints on common horizontal planes. With `fiber_length` (see [`examples/wood_cube_fibers.toml`](../examples/wood_cube_fibers.toml)):
- Each cell becomes a stack of cells whose lengths follow a lognormal distribution with mean `fiber_length` (mm) and coefficient of variation `fiber_length_cov` (the first cell crosses `z_min` at a random phase).
- Where a cell ends, the grains at its corners receive a fiber end (a longitudinal joint per wing) snapped to the grid of `2 * nsegments` beam elements — choose `nsegments` so each element is a fraction of `fiber_length`. Every wall gets a transverse connector on each grid line (two of half height where a fiber of either grain ends).
- Within `taper_length` (default `0.15 * fiber_length`) of a cell end, the cell's corners draw inward with a cosine profile so its cross-section shrinks to `taper_ratio` (default `0.15`; `1` for blunt ends) while neighbors fill the space and the cell above widens symmetrically. Corners on clipping box boundaries stay on their sides.
- In `<geoName>IGA.txt`, the header stores the maximum control-point and element counts across patches, and each patch writes its own knot vector (`n + 5` knots and `2n + 1` control points for `n` elements). The report log adds a `FIBERS` section, and the same `seed` reproduces the same fibers.

---

## Quick 2D Preview, Plotting & Colour Palette

Running with `--preview`, `previewFlag = true`, or `ringspy.preview(...)` executes cell placement and clipping identically to a full run (same seed = identical cells), then stops before 3D extrusion and writes `<geoName>.png`, `-vertex.mesh`, `-ridge.mesh`, and (if enabled) sites, statistics, and 2D graph files. A full run saves the exact same `<geoName>.png` figure.

### `result.plot()` / `ringspy.plot_mesh()`

```python
ax = result.plot(
    ax=None,
    color="ring",          # "ring", "dense", "thickness", "type" (fibers/vessels/rays), or None
    linewidth="thickness", # "thickness" or a width in points
    sites=False,           # mark cell seed sites
    precracks=None,        # [[x1, y1, x2, y2], ...] drawn as dark cuts
    rings=True,            # dashed ring boundaries
    boundary=True,         # clipping outline
    legend=True,
    title=True,
)
```

### Shared Colour Palette & Style

All RingsPy figures share one colour-blind-friendly palette (verified under simulated protanopia and deuteranopia) defined in `ringspy.plot`:
- **Wood & cell types (`COLORS`):** earlywood in sand, latewood in walnut, vessels in teal, rays in violet.
- **Growth rings (`RING_COLORS`):** copper, sky, olive, and lavender (repeating after ring 4), with the dense part of each ring in a darker shade of its hue.
- **Wall thickness (`THICKNESS_CMAP`):** sand-to-walnut ramp.
- **Matplotlib rcParams (`STYLE`):** used for saved preview and reconstruction PNGs (`with plt.rc_context(ringspy.plot.STYLE): ...`).

---

## Output Files

Every full run creates `<path>/<geoName>/` containing:

- **Log:** `<geoName>-report.log` (parameters, seed, ring radii, cell/beam counts, mass, bulk volume & density, porosity, plus `HARDWOOD`, `RING SHAPE`, `FIBERS`, and outline sections when active).
- **Mesh files:**
  - `<geoName>IGA.txt` — quadratic NURBS beam patches.
  - `<geoName>-mesh.txt` — connector data.
  - `<geoName>-vertex.mesh` — grain-ridge vertex data.
  - `<geoName>-ridge.mesh` — cell-wall ridge data.
- **Visualization files:**
  - `<geoName>.png` — 2D cross-section preview (`plot_mesh`).
  - `<geoName>_vertices.vtu`, `<geoName>_beams.vtu`, `<geoName>_conns.vtu`, `<geoName>_conns_vol.vtu` — ParaView unstructured grids (ASCII by default; for large models, `MeshGenTools.VisualizationFiles(..., vtk_format='binary')` writes raw binary VTU files that are ~3× smaller and faster).
- **Binary STL (`stlFlag = true`):** `<geoName>.stl` — outer surface of the connector volumes (shared internal faces removed) as outward-oriented triangles written with NumPy alone (`MeshGenTools.HexahedraSurface`, `WriteStl`; `StlModelFile` can also convert an existing RingsPy `_conns_vol.vtu` via `ReadVtuCells`).
- **Abaqus (`inpFlag = true`):** `<geoName>.inp`.
- **Optional exports:** `<geoName>-graph.npz` (`graphFlag`), `<geoName>-cells.csv` / `-rings.csv` / `-walls.csv` (`statsFlag`), `<geoName>_sites.npy` / `_radii.npy` / `_types.npy` (`save_sites`).

### Growth Ring & Cell-Type Label Rules

The `.vtu` files carry cell data `Ring` (`0` heart, `1, 2, ...` rings) and `Dense` (`1` heart/latewood, `0` earlywood), plus `Vessel` and `Ray` for hardwoods:
- A beam and its wing quads take the ring of their vertex.
- A cell wall (and its transverse connectors) takes the ring of its second vertex (whose thickness it uses).
- A longitudinal connector takes the ring of the wall of its wing (whose width it uses), so ring labels always match `Connector_width`.

---

## Abaqus Element Sets & Per-Ring Materials

Inside the instance, `<geoName>.inp` defines non-empty element sets per growth ring and cell type:
- **Per ring:** `Ring0Beams`, `Ring0TConns`, `Ring0LConns` (heart), `Ring1Beams`, `Ring1TConns`, `Ring1LConns` (ring 1), etc. (an extra `Ring<nrings+1>...` set collects any elements beyond the outermost ring radius).
- **Earlywood / latewood:** `SparseBeams`, `SparseTConns`, `SparseLConns` and `DenseBeams`, `DenseTConns`, `DenseLConns`.
- **Hardwood cell types:** `VesselBeams`, `VesselTConns`, `VesselLConns` and `RayBeams`, `RayTConns`, `RayLConns`.

In Abaqus CAE these appear directly as part sets so you can assign distinct materials per ring or cell type. To edit the `.inp` file manually, replace the `*Beam Section` of `AllBeams` and the `*Solid Section` blocks of `AllBotConns`, `AllRegConns`, `AllTopConns`, and `AllLongConns` with per-set sections (each element must belong to only one section):

```text
*Solid Section, elset=Ring1TConns, material=Earlywood
 2.5000E-03
*Solid Section, elset=Ring2TConns, material=Latewood
 2.5000E-03
```

---

## Batch Generation

`ringspy batch` generates one mesh for every combination of swept parameters and random seeds, optionally in parallel, and writes a summary table `<path>/<geoName>-batch.csv`:

```bash
ringspy batch wood_cube.toml --seeds 0-9 --set cellsize_sparse=0.02,0.03 --set stlFlag=false --jobs 4
```

- `--seeds`: comma-separated integers and inclusive ranges (`0-9`), repeatable.
- `--set NAME=V1,V2,...`: TOML-syntax values to sweep (e.g. `--set "cellwallthickness_dense=[0.01,0.01],[0.01,0.02]"`). A single value overrides the parameter across all runs.
- `--jobs` / `-j`: worker count for parallel generation.
- `--preview`: run 2D previews only (table includes 2D statistics columns and leaves 3D mass/volume/density blank).
- Runs are named `<geoName>_000`, `<geoName>_001`, ... (first swept parameter varies slowest, seeds fastest). Failed runs record their error message in the CSV without stopping the remaining runs; the CLI exits with status `1` if any run fails.

From Python:

```python
results = ringspy.batch(
    "wood_cube.toml",
    seeds=range(10),
    sweep={"cellsize_sparse": [0.02, 0.03]},
    jobs=4,
    stlFlag=False,
)  # list of Result objects (None for any failed run)
```

---

## Graph Export (PyTorch Geometric)

With `graphFlag = true` (or `ringspy.graph_arrays(result)` / `result.graph`), RingsPy exports the clipped 2D cell mesh as `<geoName>-graph.npz` in the layout of a [PyTorch Geometric](https://pytorch-geometric.readthedocs.io) `Data` object (nodes = cell vertices / 3D beams; edges = cell walls / transverse connectors in both directions):

- `pos` `(nvertex, 2)`: vertex coordinates.
- `x` `(nvertex, 8)`: node features listed in `node_features` — `ring`, `dense`, `boundary`, `thickness`, `degree`, `radius` (distance to `generation_center`), `vessel`, `ray`.
- `edge_index` `(2, 2*nridge)`: directed edge endpoints.
- `edge_attr` `(2*nridge, 8)`: edge features listed in `edge_features` — `length`, `angle` (radians CCW from +x, source to target), `thickness`, `ring`, `dense`, `boundary`, `vessel`, `ray`.
- **Metadata:** `sites`, `radii`, `generation_center`, `nParticles`, `nbeamElem`, `mass`, `bulk_volume`, `bulk_density`, `porosity` (preview runs store `nParticles` only), and `config` (JSON string).

```python
import numpy as np
import torch
from torch_geometric.data import Data

g = np.load("meshes/wood_cube/wood_cube-graph.npz")
data = Data(
    x=torch.from_numpy(g["x"]).float(),
    edge_index=torch.from_numpy(g["edge_index"]),
    edge_attr=torch.from_numpy(g["edge_attr"]).float(),
    pos=torch.from_numpy(g["pos"]).float(),
    y=torch.tensor([float(g["porosity"])]),
)
```

---

## Cell, Wall and Ring Statistics

Every `Result` computes 2D microstructural statistics via `ringspy.stats`; set `statsFlag = true` to also write them as CSV files:

- **`result.cell_stats` (`<geoName>-cells.csv`):** one row per cell site — coordinates, cell type (`fiber`/`vessel`/`ray`), band, ring, `dense`, `boundary` (cut by clipping box), number of walls and neighbours, polygon area, perimeter, wall area (half of each shared wall), solid fraction, equivalent diameter, aspect ratio and orientation (from second moments), radial elongation (`1` for radially elongated cells like rays), and mean wall thickness. Cells are rebuilt as polygons from the clipped walls (`stats.cell_polygons`); sites outside the box have empty polygon fields.
- **`result.ring_stats` (`<geoName>-rings.csv`):** one row per band (heart, then sparse and dense parts of each ring) — all and interior cell counts, cell and wall areas, 2D porosity (`1 - wall_area / area`), and interior-cell means of area, equivalent diameter, aspect ratio, neighbour count, and wall thickness.
- **`result.wall_stats` (`<geoName>-walls.csv`):** one row per wall — vertex indices, adjacent cells, length, thickness, angle, and `ring`, `dense`, `vessel`, `ray`, `boundary` flags.
- **`result.summary()`:** aggregate mesh descriptors (`ncells`, `mean_cell_area`, `mean_equivalent_diameter`, `mean_aspect_ratio`, `mean_nneighbours`, `porosity_2d`, `porosity_2d_sparse`, `porosity_2d_dense`, `mean_wall_length`, `mean_wall_thickness`), automatically written into `-batch.csv` during batch runs.

> **Note:** `porosity_2d` is computed from 2D wall/cell areas and differs from the 3D `porosity` in the report log (which comes from 3D connector volumes). Cut boundary cells (`boundary = 1`) are kept in the CSV tables but excluded from cell-level means.
