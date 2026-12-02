# Getting Started

[Home](../README.md) · **Getting Started** · [Documentation](documentation.md) · [3D Reconstruction](reconstruction.md) · [Gallery](gallery.md)

This guide walks through installing RingsPy, running your first mesh generation and quick 2D preview, inspecting the outputs in ParaView and Abaqus, and running a 3D image reconstruction.

---

## Installation

RingsPy requires **Python 3.10 or newer** and depends on `numpy`, `scipy`, and `matplotlib`. Optional dependencies are `hexalattice` (for regular hexagonal honeycombs) and `tifffile` (for `.tif` image stacks in 3D reconstruction). Binary STL export is built in using NumPy alone (`vtk` is no longer required).

### pip

Install RingsPy with all optional features:

```bash
pip install "ringspy[all]"
```

Or install the core package only and add extras as needed:

```bash
pip install ringspy              # core package
pip install "ringspy[hex]"       # adds hexalattice (regular_hexagonal growth rule)
pip install "ringspy[image]"     # adds tifffile (.tif stacks for ringspy reconstruct)
```

To install the latest development version from GitHub:

```bash
pip install "ringspy[all] @ git+https://github.com/kingyin3613/ringspy.git"
```

### conda

```bash
conda install -c conda-forge ringspy
```

### Verify the installation

Unit tests live in [`tests/`](../tests/). From a cloned repository, install the test dependencies and run `pytest` (all generated files go to temporary directories):

```bash
pip install -e ".[test]"
pytest
```

Run `pytest -m "not slow"` to skip the end-to-end example runs (finishes in well under a minute).

---

## Basic Workflow

1. Pick an example [TOML](https://toml.io) input file in [`examples/`](../examples/) and adjust its geometry and parameters (use **millimeters** for all lengths for best compatibility).
2. Preview the 2D cellular cross-section quickly with `ringspy run <file>.toml --preview`.
3. Generate the full 3D mesh with `ringspy run <file>.toml` (or `ringspy.generate` in Python).
4. Visualize the 2D cross-section in Matplotlib or the 3D `.vtu` / `.stl` model in [ParaView](https://www.paraview.org/download/).
5. *(Optional)* Import the `.inp` file into Abaqus for finite element simulations, run parameter sweeps with `ringspy batch`, or export a PyTorch Geometric graph.
6. *(Optional)* Reconstruct the same lattice directly from a 3D CT scan with `ringspy reconstruct` (see [3D Reconstruction](reconstruction.md)).

---

## Run Your First Mesh

### 1. Quick 2D preview

Most of a run's time is spent extruding the 3D mesh and writing output files. While tuning cell sizes, growth rings, or clipping outlines, use `--preview` to stop right after tessellation and clipping:

```bash
cd examples
ringspy run wood_cube.toml --preview
```

This writes `meshes/wood_cube/wood_cube.png` (and the 2D `-vertex.mesh` / `-ridge.mesh` files) using the exact same cell placement and clipping as a full run:

![2D preview of wood_cube showing cell walls coloured by growth ring](../contents/wood_cube_preview.png)

### 2. Full 3D mesh generation

Run without `--preview` to extrude the 3D lattice and export all enabled files:

```bash
ringspy run wood_cube.toml
```

(`python -m ringspy run wood_cube.toml` is equivalent.) You can override common parameters from the command line without editing the file:

```bash
ringspy run wood_cube.toml --seed 7 --geoName wood_cube_7 --path out
```

A successful run ends with `Mesh files written to ...` and creates the output directory `<path>/<geoName>/` (by default `meshes/wood_cube/`).

### 3. From Python

Use `ringspy.preview()` and `ringspy.generate()` to script runs or sweep parameters:

```python
import ringspy

# Quick 2D preview with parameter overrides
prev = ringspy.preview("wood_cube.toml", cellsize_sparse=0.03, seed=1)
print(prev.summary())

# Full 3D generation from a TOML file
result = ringspy.generate("wood_cube.toml")
for seed in range(5):
    ringspy.generate("wood_cube.toml", seed=seed, geoName=f"wood_cube_{seed}", stlFlag=False)

# Or construct a Config directly (omitted parameters take wood_cube defaults)
config = ringspy.Config(geoName="small_cube", r_max=2, box_size=1.0, seed=1)
result = ringspy.generate(config)
print(result.output_dir, result.nParticles, result.porosity)
```

You can also plot any `Result` directly in Matplotlib with different colourings (`"ring"`, `"dense"`, `"thickness"`, `"type"`, or `None`):

```python
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 3, figsize=(18, 6))
result.plot(ax=axes[0])                    # by growth ring
result.plot(ax=axes[1], color="dense")     # earlywood vs. latewood
result.plot(ax=axes[2], color="thickness") # wall thickness with colour bar
```

Every example in [`examples/`](../examples/) also has a short companion Python script (e.g. `python wood_cube.py`). See the [Gallery](gallery.md#examples-catalog) for the full list of examples.

---

## Output Files

A full run writes the following files into `<path>/<geoName>/`:

| Category | Files | Description |
|---|---|---|
| Log | `<geoName>-report.log` | Summary of parameters, ring radii, seed, mass, bulk density, and porosity |
| 2D & 3D mesh | `<geoName>-vertex.mesh`, `<geoName>-ridge.mesh`, `<geoName>-mesh.txt`, `<geoName>IGA.txt` | Grain vertices, cell walls (ridges), connector data, and NURBS beam patches |
| Visualization | `<geoName>.png`, `*_vertices.vtu`, `*_beams.vtu`, `*_conns.vtu`, `*_conns_vol.vtu` | 2D preview figure and ParaView VTU files (carrying `Connector_width`, `Ring`, `Dense`, and hardwood `Vessel`/`Ray` fields) |
| 3D model *(optional)* | `<geoName>.stl` | Binary STL surface of the connector volumes (`stlFlag = true`) |
| Simulation *(optional)* | `<geoName>.inp` | Abaqus input file with per-ring and cell-type element sets (`inpFlag = true`) |
| ML & analysis *(optional)* | `<geoName>-graph.npz`, `*-cells.csv`, `*-rings.csv`, `*-walls.csv`, `*_sites.npy` | PyTorch Geometric graph (`graphFlag`), statistics CSVs (`statsFlag`), saved sites (`save_sites`) |

See [Documentation — Output Files](documentation.md#output-files) for details on formats, binary VTU output, and label definitions.

---

## Visualizing in ParaView

[ParaView](https://www.paraview.org/download/) (free, open-source; latest version recommended) opens both the `.vtu` files and the `.stl` model directly.

### Components (vertices, beams, and connectors)

1. Open ParaView and temporarily uncheck **Enable Ray Tracing** (bottom left).
2. Choose **File > Open...**, navigate to `meshes/<geoName>/`, and select `*_vertices.vtu`, `*_beams.vtu`, and `*_conns.vtu`.
3. Click **Apply** in the Properties panel.
4. Select `*_conns.vtu` in the Pipeline Browser and set **Coloring** to `Connector_width` (or `Ring`, `Dense`, `Vessel`, `Ray`).
5. Adjust the view, re-enable **Ray Tracing** if desired, and export via **File > Save Screenshot**.

### 3D Connector Volumes

Follow the same steps, opening `*_conns_vol.vtu` instead and colouring by `Connector_width`, `Ring`, `Dense`, `Vessel`, or `Ray`.

See the [Gallery](gallery.md#3d-visualization-in-paraview) for rendered examples.

---

## Importing into Abaqus

When `inpFlag = true` and `inpType = "Abaqus"`, RingsPy writes an `.inp` file for [Abaqus](https://en.wikipedia.org/wiki/Abaqus) (see also this [Abaqus input file guide](https://bertoldi.seas.harvard.edu/files/bertoldi/files/abaqusinputfilemanualv1.pdf?m=1444417191)). You can edit the `.inp` file directly in a text editor or import it in Abaqus CAE:

1. **Create a new model:** open Abaqus CAE and choose **File > New Model Database > With Standard/Explicit Model**.
2. **Import the meshed part:** choose **File > Import > Part**, select `<geoName>.inp` (you may need to change the File Filter), and click **OK**.
3. **Rename the part:** expand **Parts** in the model tree, right-click the imported part > **Rename...**, and choose a short name (< 14 characters, no special symbols, e.g. `WoodCube`).

> **Note:** If you add other FEM parts to the same Abaqus model, the RingsPy-generated part should come first alphabetically, and avoiding numbers in its name is recommended.

To assign different material properties per growth ring or cell type, see [Documentation — Abaqus Element Sets & Per-Ring Materials](documentation.md#abaqus-element-sets--per-ring-materials).

---

## Try 3D Image Reconstruction

To reconstruct a lattice from a 3D voxel image (such as a micro-CT scan), run the bundled synthetic scan example:

```bash
cd examples/reconstruction
python wood_ct.py                  # generates synthetic scan wood_ct.npy and reconstructs it
ringspy reconstruct wood_ct.toml   # reconstructs the scan specified in wood_ct.toml
```

See [3D Reconstruction](reconstruction.md) for input formats, algorithm details, parameters, and `ringspy.voxelize`.

---

## Next Steps

- **[Documentation](documentation.md)** — full TOML parameter reference, hardwood vessels & rays, ring shapes, spiral grain, SVG/DXF outlines, tapered fibers, batch sweeps, graph export, and statistics.
- **[3D Reconstruction](reconstruction.md)** — building lattices from 3D CT scans and synthetic volumes.
- **[Gallery](gallery.md)** — visual tour of 2D/3D examples and the complete `examples/` catalog.
