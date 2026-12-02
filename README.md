# RingsPy

[![Python 3](https://img.shields.io/static/v1?label=Python&logo=Python&color=3776AB&message=3)](https://www.python.org/)
[![PyPI version](https://badge.fury.io/py/ringspy.svg)](https://badge.fury.io/py/ringspy)
[![Anaconda-Server Badge](https://anaconda.org/conda-forge/ringspy/badges/version.svg)](https://anaconda.org/conda-forge/ringspy)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)
[![Tests](https://github.com/kingyin3613/ringspy/actions/workflows/tests.yml/badge.svg)](https://github.com/kingyin3613/ringspy/actions/workflows/tests.yml)
[![codecov](https://codecov.io/gh/kingyin3613/ringspy/branch/main/graph/badge.svg?token=4AZN3HGGET)](https://codecov.io/gh/kingyin3613/ringspy)
[![DOI](https://joss.theoj.org/papers/10.21105/joss.04945/status.svg)](https://doi.org/10.21105/joss.04945)

![RingsPy: rays, vessels and fiber seeds placed ring by ring around an eccentric pith, Voronoi tessellation with thick latewood walls, clipping to any outline (a dog-bone from an SVG drawing, a star, an irregular polygon, a hexagon) and extrusion with a taper, a twist and a spiral grain into a 3D cellular mesh, exported for ParaView, 3D printing and Abaqus](./contents/ringspy_hero.gif)

**RingsPy** is a Python package for generating 3D Voronoi-based cellular meshes with radial growth rules and reconstructing cellular lattices from 3D images (such as micro-CT scans).

**[Getting Started](docs/getting-started.md)** · **[Documentation](docs/documentation.md)** · **[3D Reconstruction](docs/reconstruction.md)** · **[Gallery](docs/gallery.md)** · **[Examples](examples/)** · **[Changelog](CHANGELOG.md)**

---

## Highlights

- **Radial growth patterns:** abrupt or gradual (`linear` / `sigmoid`) earlywood–latewood transitions, per-ring sizes and wall thicknesses, elliptical/eccentric/wavy growth rings, and regular hexagonal honeycombs.
- **Hardwood microstructures:** diffuse-porous and ring-porous vessels plus continuous radial rays placed before fibers.
- **Flexible specimen geometry:** clip to a square, triangle, hexagon, arbitrary (including non-convex) polygon, or directly from an **SVG** or **DXF** outline.
- **3D extrusion & fiber mechanics:** rigid twist, conical stem taper, radially varying spiral grain, pre-cracks, and variable-length fibers with tapered ends.
- **3D image reconstruction:** build the same lattice directly from `.npy`/`.npz`/`.tif` voxel scans (`ringspy reconstruct`), or generate synthetic scans (`ringspy.voxelize`).
- **Ready for simulation, printing & ML:** exports ParaView `.vtu`, binary `.stl` (no VTK required), Abaqus `.inp` with per-ring/cell-type element sets, PyTorch Geometric `.npz` graphs, cell/ring/wall CSV statistics, and parallel `ringspy batch` sweeps.

### Radial Lloyd's Relaxation

Setting `radial_growth_rule = "binary_lloyd"` relaxes cell seeds radially from the pith into regular centroidal Voronoi cells (see [`examples/wood_cube_lloyd.toml`](examples/wood_cube_lloyd.toml)):

![Lloyd's relaxation for radial cell placement](./contents/lloyd.gif)

---

## Installation

Requires Python 3.10+. Install via `pip` or `conda`:

```bash
pip install "ringspy[all]"          # includes optional [hex] and [image] extras
# or: conda install -c conda-forge ringspy
```

See [Getting Started — Installation](docs/getting-started.md#installation) for core-only installs, optional extras, development installs, and running `pytest`.

---

## Quick Start

```bash
cd examples
ringspy run wood_cube.toml --preview   # fast 2D cross-section preview (meshes/wood_cube/wood_cube.png)
ringspy run wood_cube.toml             # full 3D mesh, ParaView .vtu, .stl, and Abaqus .inp
```

Or from Python:

```python
import ringspy

prev = ringspy.preview("examples/wood_cube.toml", seed=1)
result = ringspy.generate("examples/wood_cube.toml", seed=1, stlFlag=False)
print(result.output_dir, result.nParticles, result.porosity)
```

---

## Documentation

| Guide | What's inside |
|---|---|
| **[Getting Started](docs/getting-started.md)** | Installation, first mesh & 2D preview, output files, ParaView visualization, and Abaqus import |
| **[Documentation](docs/documentation.md)** | CLI & Python API, TOML parameter reference, hardwood features, ring shapes, spiral grain, SVG/DXF outlines, tapered fibers, Abaqus sections, batch runs, PyG graphs, and statistics |
| **[3D Reconstruction](docs/reconstruction.md)** | Reconstructing lattices from 3D CT images (`ringspy reconstruct`) and synthetic scans (`ringspy.voxelize`) |
| **[Gallery](docs/gallery.md)** | 2D/3D visual showcase and catalog of all runnable [`examples/`](examples/) |

---

## Citation

[![DOI](https://joss.theoj.org/papers/10.21105/joss.04945/status.svg)](https://doi.org/10.21105/joss.04945)

If you use RingsPy in your research, please cite the JOSS paper:

```bibtex
@article{ringspy,
    doi = {10.21105/joss.04945},
    url = {https://doi.org/10.21105/joss.04945},
    year = {2023},
    publisher = {The Open Journal},
    volume = {8},
    number = {83},
    pages = {4945},
    author = {Hao Yin and Gianluca Cusatis},
    title = {RingsPy: A Python package for Voronoi mesh generation of cellular solids with radial growth pattern},
    journal = {Journal of Open Source Software}
}
```

## Contributing & License

Contributions and collaborations are always welcome — feel free to open an issue/PR or email `haoyin2022 [at] u.northwestern.edu`.

Distributed under the [GPL v3 License](LICENSE).
