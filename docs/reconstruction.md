# 3D Image Reconstruction

[Home](../README.md) · [Getting Started](getting-started.md) · [Documentation](documentation.md) · **3D Reconstruction** · [Gallery](gallery.md)

`ringspy reconstruct` builds the same 3D lattice as the generative pipeline — quadratic NURBS grains along cell corners, transverse connectors across cell walls, and longitudinal connectors between segments — directly from a 3D voxel image of a real specimen (such as a micro-CT scan of wood at the cellular scale) instead of a radial growth rule.

Fibers are expected to run roughly along one dominant axis, but they need not be straight, parallel, or aligned with the voxel grid: every cell corner is tracked through the volume so the grains lean, wobble, bend, and twist with the real fibers, and each transverse connector receives the wall thickness measured in its own cross-section.

![Reference cross-section and tracked grain paths of a reconstructed wood specimen](../contents/wood_ct_preview.png)

## Contents

- [Input Volume Format](#input-volume-format)
- [Running a Reconstruction](#running-a-reconstruction)
- [How It Works](#how-it-works)
- [Parameters (`ReconstructionConfig`)](#parameters-reconstructionconfig)
- [Synthetic Scans (`ringspy.voxelize`)](#synthetic-scans-ringspyvoxelize)
- [Practical Notes & Performance](#practical-notes--performance)

---

## Input Volume Format

The input is a 3D voxel array provided as:
- a `.npy` or `.npz` file,
- a `.tif` stack (requires `pip install "ringspy[image]"`), or
- a 3D `numpy` array passed directly to `ringspy.reconstruct()` in Python.

Both **boolean** volumes (`True` in cell walls) and **grayscale** volumes are supported. Grayscale images are optionally Gaussian-smoothed (`smooth_sigma`, in voxels) and thresholded (`threshold`; omitted = [Otsu's threshold](https://en.wikipedia.org/wiki/Otsu%27s_method)), with `solid = "bright"` (typical X-ray CT where walls attenuate more than lumens) or `"dark"`.

- `longitudinal_axis` identifies the axis along the fibers (`"auto"` picks the axis along which the image changes least). The other two axes become *x* and *y* in their array order.
- `voxel_size` (mm; scalar or `[vx, vy, vz]`), `origin`, and optional `crop` (`[x0, x1, y0, y1, z0, z1]` in voxel indices) position the reconstructed lattice in physical coordinates.
- **Resolution guidance:** walls should be at least 2–3 voxels thick and cells roughly 10+ voxels across, with walls cleanly separating neighbouring lumens after thresholding.

---

## Running a Reconstruction

### Command line

```bash
cd examples/reconstruction
python wood_ct.py                   # generates a synthetic scan wood_ct.npy, then reconstructs it
ringspy reconstruct wood_ct.toml    # reconstructs the scan configured in wood_ct.toml
```

Use `--volume`, `--path`, and `--geoName` to override the corresponding values in the TOML file.

### Python API

```python
import ringspy

# From a TOML file (same as: ringspy reconstruct wood_ct.toml)
result = ringspy.reconstruct("wood_ct.toml")

# Directly from a .tif stack or NumPy array
result = ringspy.reconstruct("scan.tif", voxel_size=0.0013, geoName="scan", nsegments=4)
result = ringspy.reconstruct(
    volume_array,
    voxel_size=[0.002, 0.002, 0.002],
    solid="dark",
    crop=[0, 500, 0, 500, 100, 600],
)

print(result.grain_angle, result.grain_dispersion, result.tracking_counts, result.porosity, result.image_porosity)
# result.layer_vertices: (nlayers, nvertex, 2) tracked corner coordinates; result.z_coord: layer heights
```

`ringspy.reconstruct()` returns a `ReconstructionResult` carrying:
- the output folder and lattice properties (same as `Result`),
- image properties (shape, threshold, `image_porosity`),
- mean `grain_angle`, azimuth, and `grain_dispersion` of the fiber direction field,
- mean and maximum grain inclination, `tracking_counts` (how corners were placed), `layer_vertices`, `z_coord`, and fiber-end information.

### Output files

The output directory `<path>/<geoName>/` receives the standard RingsPy mesh, `.vtu`, `.stl`, and `.inp` files (see [Documentation — Output Files](documentation.md#output-files)), plus:
- `<geoName>.png`: a two-panel figure showing the reference cross-section (detected cell corners and walls coloured by wall thickness) alongside a top view of tracked grain paths coloured by inclination.
- `<geoName>-grains.npz` (when `save_tracks = true`): tracked in-plane positions (`layer_vertices`), beam control points, layer heights (`z_coord`), per-corner placement status (`status`), reference vertices/ridges/thicknesses, and fiber ends (`fiber_ends`, `z_grid`).
- `<geoName>-report.log`: includes dedicated sections for image-derived settings, fiber statistics, and corner tracking counts.

---

## How It Works

1. **Thresholding & 3D cell linking:** The volume is thresholded into cell walls and lumens. Lumens in each slice are labelled and linked slice by slice by overlap, expanding up and down from `reference_slice` so every cell keeps one consistent label throughout the volume. Look-back linking bridges isolated slices where two cells touch through a hole or a speck briefly splits a lumen. Lumens smaller than `min_cell_area` and wall specks smaller than `min_wall_area` are removed as noise.
2. **Reference 2D network:** In `reference_slice`, every pixel is assigned to its nearest lumen (a Voronoi-like partition). Grid points where 3 or more labels meet define cell corners (identified by their incident cell set), and two-label boundaries define cell walls whose thickness is twice the distance from midline to lumen. Image borders act as outer cells so walls terminate at boundary points just like `boundaryFlag = true` in generative runs. Corners are refined to sub-pixel accuracy where straight lines fitted to their wall midlines intersect, and `merge_operation` merges walls shorter than `merge_tol` (default: 1.5 voxels).
3. **Fiber direction field:** A 3D [structure tensor](https://en.wikipedia.org/wiki/Structure_tensor) on a coarse grid (averaged over `direction_scale`, default: 2 cell diameters) yields the local direction of smallest intensity variation — the local fiber orientation. Its mean direction gives the specimen's grain angle, azimuth, and dispersion.
4. **Corner tracking across layers:** Every cell corner is followed to each beam control-point layer (the half-layers of the `2 * nsegments` quadratic beam grid). From the previous layer it is advected along the fiber direction field and then snapped to the junction sharing at least 3 of the corner's cells within `max_jump` (one corner per junction). If that junction disappears (cell ended, wall collapsed, or unseparated slice), the corner moves with its network neighbours (or along the fiber direction if no neighbours were matched). Alternative modes: `tracking = "direction"` follows the structure tensor only; `"straight"` extrudes the reference slice straight for comparison.
5. **Fiber ends & cell tapering:** With `fiber_ends = "image"` (default), a cell whose lumen closes between two slices places a fiber end (a longitudinal joint per wing) on its corners at the nearest grid line of the `2 * nsegments` beam elements. Tapering is captured directly in the tracked corners; once closed, the cell's corners collapse onto the junction of its remaining neighbours, separated by half a wall thickness to keep nodes distinct. Alternatively, `fiber_ends = "random"` samples lognormal fiber lengths (`fiber_length`, `fiber_length_cov`, `taper_length`, `taper_ratio`, `seed`) and `"none"` cuts all grains uniformly into `nsegments` segments.
6. **Lattice export:** Quadratic NURBS beams pass through the tracked control points, transverse connectors receive per-layer measured thicknesses (or uniform `wall_thickness`), longitudinal connectors follow their layer's walls, and all configured output files are written.

---

## Parameters (`ReconstructionConfig`)

See [`examples/reconstruction/wood_ct.toml`](../examples/reconstruction/wood_ct.toml) for a complete commented example. Parameters left omitted (`None`) are automatically derived from the image and logged in `<geoName>-report.log`.

### Image & Preprocessing

| Parameter | Default | Description |
|---|---|---|
| `geoName`, `path` | `"wood_ct"`, `"meshes"` | Output name and root folder (`<path>/<geoName>/`). |
| `volume` | `None` | Path to `.npy`, `.npz`, or `.tif` image (relative to the TOML file), or pass a NumPy array in Python. |
| `voxel_size` | `[0.001, 0.001, 0.001]` | Voxel edge length in mm (scalar for cubic voxels, or `[vx, vy, vz]`). |
| `longitudinal_axis` | `"auto"` | Axis along fibers: `"auto"`, `0`, `1`, `2`, `"x"`, `"y"`, or `"z"`. |
| `solid` | `"bright"` | Cell-wall intensity phase: `"bright"` (X-ray CT) or `"dark"`. |
| `threshold` | `None` | Grayscale threshold separating walls and lumens (`None` = Otsu's method; unused for boolean images). |
| `smooth_sigma` | `0.0` | Gaussian smoothing sigma (voxels) before thresholding. |
| `crop` | `None` | Voxel index bounds `[x0, x1, y0, y1, z0, z1]` (after `longitudinal_axis` reordering). |
| `origin` | `[0.0, 0.0, 0.0]` | Physical coordinates (mm) of the first kept voxel corner. |
| `min_cell_area`, `min_wall_area` | `None` (9 voxels) | Minimum lumen / wall speck area (mm²); smaller features are treated as noise. |

### Network Extraction, Tracking & Longitudinal Lattice

| Parameter | Default | Description |
|---|---|---|
| `reference_slice` | `"middle"` | Cross-section defining the 2D topology: `"middle"`, `"bottom"`, `"top"`, slice index (int), or height in mm (float with decimal point). |
| `tracking` | `"labels"` | `"labels"` (follow cell junctions), `"direction"` (structure tensor only), or `"straight"`. |
| `link_stride` | `1` | Label every *n*-th slice while linking cells (speeds up large volumes). |
| `direction_scale` | `None` (2 cell diameters) | Structure tensor averaging scale (mm). |
| `max_jump` | `None` (1.5 cell diameters) | Maximum allowed corner displacement (mm) between layers. |
| `merge_operation`, `merge_tol` | `true`, `None` (1.5 voxels) | Merge 2D walls shorter than `merge_tol` (mm). |
| `boundaryFlag` | `true` | Include walls along the sides of the cross-section. When `false`, perimeter walls and box corners are omitted. |
| `wall_thickness` | `None` | Override measured wall thickness with a constant value (mm). |
| `nsegments` | `2` | Grains consist of `2 * nsegments` quadratic beam elements. |
| `long_connector_ratio` | `0.02` | Longitudinal joint length as a fraction of segment length (2 elements). |
| `fiber_ends` | `"image"` | `"image"` (detected cell closures), `"random"` (requires `fiber_length`), or `"none"`. |
| `fiber_length`, `fiber_length_cov`, `taper_length`, `taper_ratio`, `seed` | `None`, `0.3`, `0.15 * fiber_length`, `0.15`, `None` | Parameters for `fiber_ends = "random"`. |

### Material & Outputs

| Parameter | Default | Description |
|---|---|---|
| `skeleton_density` | `1.5e-9` | Cell-wall substance density (tonne/mm³). |
| `stlFlag`, `inpFlag`, `inpType` | `true`, `true`, `"Abaqus"` | Same as mesh generation. |
| `vtk_format` | `"ascii"` | `"ascii"` or `"binary"` ParaView `.vtu` files (`"binary"` is smaller and faster for large models). |
| `save_tracks` | `true` | Save `<geoName>-grains.npz` with tracked corners, beam control points, status codes, and fiber ends. |

---

## Synthetic Scans (`ringspy.voxelize`)

To test reconstruction without an experimental CT scan, or to benchmark accuracy against known ground truth, `ringspy.voxelize()` rasterises any RingsPy `Config` into a 3D volume with configurable lean, twist, wobble, cell endings, blur, and noise:

```python
import numpy as np
import ringspy

cells = ringspy.load_config("examples/wood_cube.toml").replace(
    r_max=2.0, nrings=3, box_size=0.6, box_center=[1.1, 0.0], z_max=0.6, iter_max=4000
)
scan = ringspy.voxelize(
    cells,
    voxel_size=0.002,
    tilt=[0.05, 0.02],
    twist=0.02,
    wobble_amplitude=0.006,
    wobble_wavelength=0.4,
    noise=0.15,
    blur=0.8,
    seed=2023,
)
np.save("wood_ct.npy", scan.volume)                   # (nx, ny, nz), fibers along the last axis
result = ringspy.reconstruct(scan, geoName="check")   # SyntheticVolume can be passed directly
truth = scan.vertices_at(z=0.3)                       # true cell corners at height z
```

- `tilt`: fiber slope `[dx/dz, dy/dz]`; `twist`: total twist angle over the height.
- `wobble_amplitude`, `wobble_wavelength`: smooth random 3D displacement field bending the fibers.
- `fiber_length` (with `fiber_length_cov`, `fiber_end_offset`, `taper_length`): terminates cells at random heights with conical tapered tips, closing transverse walls, and slightly offset successor cells (`scan.cell_ends` stores the true endings).
- `noise`, `blur`: produce CT-like grayscale volumes instead of boolean ones.
- Ground truth (`scan.sites_at(z)`, `scan.vertices_at(z)`, `scan.cell_ends`) is retained for validation.

---

## Practical Notes & Performance

- **Topology & cell endings:** The 2D network topology is fixed by `reference_slice`. When a cell terminates inside the volume, its corners receive fiber ends and then follow their neighbours (`"moved with their neighbours"` in the report log) where their junction no longer exists; a new cell opening above it does not introduce new corners. Choosing `reference_slice = "middle"` or a shorter `crop` keeps the fraction of ended cells small.
- **Cell closures vs. wall holes:** Label linking distinguishes a true cell ending (lumen pixels become wall in the next slice -> fiber end) from a wall hole (lumen pixels merge into a neighbouring cell -> bridged). If thresholding splits a tapered tip into a thin sliver, tune `min_cell_area`.
- **Noisy scans & resolved pits:** Pits or cracks connecting neighbouring lumens in a slice temporarily merge them; short gaps are bridged automatically, while noisier scans benefit from higher `smooth_sigma`, larger `min_wall_area`, or external pre-segmentation.
- **Boundary walls & porosity:** With `boundaryFlag = true`, walls added along the four sides of the cross-section close cut boundary cells — adding material not present in the raw scan, so the lattice porosity is lower than `image_porosity` (both are reported in the log).
- **Runtime:** Runtime scales mainly with slice count (cell linking) and voxel count (structure tensor, computed on at most 3M grid points). A 400 × 400 × 400 volume with ~1,200 cells runs in roughly a minute. Because cross-section networks are only extracted at beam control-point layers, increasing `nsegments` adds minimal overhead.
