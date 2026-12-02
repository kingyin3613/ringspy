# Gallery & Examples

[Home](../README.md) · [Getting Started](getting-started.md) · [Documentation](documentation.md) · [3D Reconstruction](reconstruction.md) · **Gallery**

Visual showcase of cellular microstructures generated and reconstructed with RingsPy, along with a catalog of all runnable examples in [`examples/`](../examples/).

---

## 2D Cross-Section Previews

Quick 2D previews generated with `ringspy run <example>.toml --preview` and rendered via `result.plot(color=...)` across seven examples — coloured by growth ring (`wood_cube`, `wood_cube_lloyd`, `wood_spiral`, `honeycomb_hex`), cell type (`hardwood_ring_porous`), earlywood/latewood (`wood_eccentric`), and wall thickness (`dogbone_svg`):

![Previews of the 2D cross-sections of seven RingsPy examples](../contents/Model2DPreview.png)

A single-specimen preview (`ringspy run wood_cube.toml --preview`), showing growth rings with darker latewood walls, dashed ring boundaries, and line widths scaled by wall thickness:

![2D cross-section preview of wood_cube coloured by growth ring](../contents/wood_cube_preview.png)

All RingsPy figures use the shared colour-blind-safe palette in `ringspy.plot` (`COLORS`, `RING_COLORS`, `THICKNESS_CMAP`, `STYLE`). See [Documentation — Quick 2D Preview, Plotting & Colour Palette](documentation.md#quick-2d-preview-plotting--colour-palette).

---

## Radial Growth and Lloyd's Relaxation

The `binary` radial growth rule partitions the domain into a dense central heart and alternating sparse (earlywood) and dense (latewood) growth rings:

![Diagram of the binary radial growth rule](../contents/growth_rule_binary.png)

Setting `radial_growth_rule = "binary_lloyd"` applies Lloyd's relaxation radially from `generation_center` to produce more regular centroidal Voronoi cells (see [`examples/wood_cube_lloyd.toml`](../examples/wood_cube_lloyd.toml)):

![Animation of Lloyd's relaxation for radial cell placement](../contents/lloyd.gif)

---

## 3D Visualization in ParaView

Off-screen renders of RingsPy `.vtu` outputs:
- **(a) `wood_cube`:** beams (`_beams.vtu`) and connectors (`_conns.vtu`) coloured by `Connector_width`.
- **(b) `hardwood_ring_porous`:** connector volumes (`_conns_vol.vtu`) highlighting `Vessel` (teal) and `Ray` (violet) cell data alongside wall width.
- **(c) `wood_spiral`:** tapered, spiral-grained connector volumes coloured by `Ring` (with darker latewood `Dense` bands).

![3D ParaView renders of wood_cube, hardwood_ring_porous, and wood_spiral](../contents/ModelVisualization.png)

See [Getting Started — Visualizing in ParaView](getting-started.md#visualizing-in-paraview) for step-by-step instructions.

---

## 3D Image Reconstruction

Lattice reconstructed from a synthetic micro-CT scan (`examples/reconstruction/wood_ct.py`): reference cross-section with detected cell corners and wall thicknesses (left) and top view of tracked grain paths coloured by inclination (right):

![Reference cross-section and tracked grain paths of wood_ct reconstruction](../contents/wood_ct_preview.png)

See [3D Reconstruction](reconstruction.md) for full details.

---

## Numerical Simulation in Abaqus

Notched wood specimen exported to Abaqus (`.inp`) for fracture simulation, compared against experimental notched wood fracture tests across ring orientations:

![Fracture simulation in Abaqus compared with experimental wood specimens](../contents/ModelNumericalSimulation.png)

See [Getting Started — Importing into Abaqus](getting-started.md#importing-into-abaqus) and [Documentation — Abaqus Element Sets & Per-Ring Materials](documentation.md#abaqus-element-sets--per-ring-materials).

---

## Examples Catalog

Every example in [`examples/`](../examples/) includes a commented `.toml` input file and a companion `.py` script. Run any example with `ringspy run <file>.toml` (or add `--preview` for a fast 2D preview).

| Example | Files | Highlights |
|---|---|---|
| **Cubic wood specimen** | [`wood_cube.toml`](../examples/wood_cube.toml), [`.py`](../examples/wood_cube.py) | Default softwood cube with abrupt earlywood/latewood rings and slight twist |
| **Lloyd-relaxed wood** | [`wood_cube_lloyd.toml`](../examples/wood_cube_lloyd.toml), [`.py`](../examples/wood_cube_lloyd.py) | More regular centroidal Voronoi cells via `radial_growth_rule = "binary_lloyd"` |
| **Gradual ring transition** | [`wood_gradual.toml`](../examples/wood_gradual.toml), [`.py`](../examples/wood_gradual.py) | Smooth earlywood-to-latewood `transition` and per-ring cell size / wall thickness lists |
| **Eccentric & wavy rings** | [`wood_eccentric.toml`](../examples/wood_eccentric.toml), [`.py`](../examples/wood_eccentric.py) | Reaction wood with eccentric pith, elliptical and wavy growth rings |
| **Taper & spiral grain** | [`wood_spiral.toml`](../examples/wood_spiral.toml), [`.py`](../examples/wood_spiral.py) | Conical `stem_taper` and radially varying `grain_angle` |
| **Variable-length fibers** | [`wood_cube_fibers.toml`](../examples/wood_cube_fibers.toml), [`.py`](../examples/wood_cube_fibers.py) | Lognormal `fiber_length` with staggered longitudinal joints and tapered cell ends |
| **Ring-porous hardwood** | [`hardwood_ring_porous.toml`](../examples/hardwood_ring_porous.toml), [`.py`](../examples/hardwood_ring_porous.py) | Oak-like hardwood with large earlywood vessels (`vessel_arrangement = "ring"`) and rays |
| **Diffuse-porous hardwood** | [`hardwood_diffuse.toml`](../examples/hardwood_diffuse.toml), [`.py`](../examples/hardwood_diffuse.py) | Maple-like hardwood with evenly distributed vessels (`vessel_arrangement = "diffuse"`) and rays |
| **Dog-bone specimen (polygon)** | [`dogbone.toml`](../examples/dogbone.toml), [`.py`](../examples/dogbone.py) | Non-convex polygon clipping (`box_shape = "polygon"` with explicit `box_polygon` vertices) |
| **Dog-bone specimen (SVG)** | [`dogbone_svg.toml`](../examples/dogbone_svg.toml), [`.py`](../examples/dogbone_svg.py), [`.svg`](../examples/dogbone.svg) | Same dog-bone clipped directly from an SVG outline file |
| **Hexagonal honeycomb** | [`honeycomb_hex.toml`](../examples/honeycomb_hex.toml), [`.py`](../examples/honeycomb_hex.py) | Regular hexagonal lattice clipped by a hexagon (requires `ringspy[hex]`) |
| **Triangular honeycomb** | [`honeycomb_tri.toml`](../examples/honeycomb_tri.toml), [`.py`](../examples/honeycomb_tri.py) | Regular hexagonal lattice clipped by a triangle (requires `ringspy[hex]`) |
| **Reusing saved cell sites** | [`saved_sites.toml`](../examples/saved_sites.toml), [`.py`](../examples/saved_sites.py) | Remeshing previously saved `*_sites.npy` / `*_radii.npy` cell coordinates |
| **3D CT reconstruction** | [`wood_ct.toml`](../examples/reconstruction/wood_ct.toml), [`.py`](../examples/reconstruction/wood_ct.py) | Generates a synthetic 3D wood scan with `ringspy.voxelize` and reconstructs its lattice |
