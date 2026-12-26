# IEA-15-240-RWT blade geometry with CSF

![IEA 15 MW blade – CSF geometric reconstruction](img/iea15mw_csf_cover.webp)

*Illustrative rendering based on the actual CSF geometry,
produced with a separate visualization script.*

A solver-independent geometric representation of the IEA Wind 15 MW
offshore reference wind turbine blade, built with the
[Continuous Section Field (CSF)](https://github.com/giovanniboscu/continuous-section-field)
framework.


## Purpose

The aim of this example is to make the physical geometry of a complex structural member available to different computational solvers without tying its description to a particular beam formulation, finite element mesh or numerical discretization.

CSF acts as a **geometry and material provider** at the interface between the physical description of a member and the computational model that uses it. In this example the reconstructed geometry is defined by a collection of longitudinally varying polygonal domains, expressed in a common global coordinate system. The source structural layers retain their identities, allowing a future adapter to associate them with constitutive descriptions.

An external solver can select its own longitudinal discretization and numerical formulation, evaluate CSF sections at the stations it needs, and use the cross-sectional geometry to build the inputs required by its analysis. For example, a sectional solver could calculate sectional stiffness and mass properties after appropriate material assignments; a beam or three-dimensional finite element solver could use the geometry through a dedicated adapter.

The supplied model is **geometry only**: polygon weights are unity, physical orthotropic constitutive properties and ply orientations have not yet been assigned to the CSF domains. No external solver coupling, structural analysis or mechanical validation of this blade is claimed here.

The visualization examples below are inspection tools for the geometric data, not the primary purpose of the project.

## Source and reconstruction

The original WindIO dataset comes from the public [IEA-15-240-RWT repository](https://github.com/IEAWindSystems/IEA-15-240-RWT), part of the IEA Wind Task 37 reference wind turbine initiative.

- Turbine: IEA Wind 15 MW offshore reference wind turbine.
- Blade length along the global Z axis: 117 m.
- Source: [IEA-15-240-RWT.yaml at the fixed revision](https://github.com/IEAWindSystems/IEA-15-240-RWT/blob/27ec26872d043da893ba16892b6a6d97b057161e/WT_Ontology/IEA-15-240-RWT.yaml).
- Revision: `27ec26872d043da893ba16892b6a6d97b057161e`.
- Source dataset license: Apache 2.0. The download script also retrieves the original license.

The generation procedure reconstructs the spatially positioned outer envelope and the internal domains, including the shell layers, spar caps, leading- and trailing-edge reinforcements, sandwich cores and two shear webs where present. It retains the global positioning, taper and twist of the blade in CSF horizontal sections. Two derived models are available:

| Archive | Contents |
| --- | --- |
| [reference_affine.zip](models/reference_affine.zip) | Outer envelope only, 110 CSF segments |
| [blade_affine.zip](models/blade_affine.zip) | Internal structural geometry, 268 accepted CSF segments in 13 independent contiguous blocks |

**To reconstruct the models from the original dataset, rather than use the supplied archives, follow [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).**

## Quick start: use the supplied CSF geometry

Run the following commands from the cloned repository root. CSF is available as the Python package `csfpy` (`pip install csfpy`). For this example the pinned requirements install CSF and the other dependencies together:

```bash
python -m pip install -r requirements.txt
unzip -n models/blade_affine.zip -d models/extracted
unzip -n models/reference_affine.zip -d models/extracted
```

If only the standalone viewer is required, `numpy`, `PyYAML` and `matplotlib` are sufficient; native CSF tools and reconstruction need the full requirements.

Check the extracted composite model against the archived reference reports:

```bash
python verify.py --projection affine --models models/extracted/blade_affine
```

The expected result is `REPRODUCIBILITY CHECK: PASS`. This checks the manifests and audit reports and the existence of accepted YAML files, not every vertex coordinate or mechanical behavior.

### On-demand sectional analysis for external solvers

An external solver can request geometry and sectional properties at its own longitudinal stations, without loading the complete blade or adopting its discretization.

The `segments.csv` manifest identifies accepted segment files, their normalized longitudinal coordinates, global Z limits, active source layers and domain counts. Each native CSF YAML contains the two endpoint sections (`S0`, `S1`) with polygon identifiers and corresponding ordered vertices. `CSFReader` loads these native geometry definitions; `CSFStacked` assembles contiguous runs without connecting rejected intervals.

The selective loader uses the manifest to identify only the trunk(s) required at the requested Z coordinate. It validates their geometry, constructs a local `CSFStacked` object, and caches recently accessed data. At a shared endpoint it may load both adjoining accepted trunks. It does not need to load all 268 accepted trunks.

#### Python example

Save the following as `test1.py` in the repository root:

```python
import sys
import argparse
from pathlib import Path
from numbers import Real

sys.path.insert(0, "scripts")

from load_composite_blocks_sections import create_section_selector

parser = argparse.ArgumentParser()
parser.add_argument("z", nargs="*", type=float, default=[20.0])
args = parser.parse_args()

select, cache_info, total, span = create_section_selector(
    Path("models/extracted/blade_affine"),
    cache_size=32
)

for z in args.z:
    selected = select(z)

    if selected is None:
        print(f"Z = {z:g} m: unavailable")
        continue

    block_id, stack, count = selected
    properties = stack.section_full_analysis(z)

    print("\n" + "=" * 60)
    print(f"SECTION AT Z = {z:g} m")
    print("Reference plane: global XY")
    print("Block:", block_id)
    print("Selected trunks:", count)
    print("-" * 60)

    for name, value in properties.items():
        if isinstance(value, Real):
            print(f"{name:28s}: {value:.12e}")
        else:
            print(f"{name:28s}: {value}")

print("\n" + "=" * 60)
print("Loaded YAML files:", cache_info().misses, "/", total)
print("Cache hits:", cache_info().hits)
print("Geometry only; unit polygon weights.")
print("No structural or mechanical validation.")
```

Run it for the default station, Z = 20 m:

```bash
python test1.py
```

Or request several stations within the same process, reusing the selector and its cache:

```bash
python test1.py 0 20 105
```

#### Measured output at Z = 20 m

The following values were obtained from the supplied model during an actual execution of the selective example.

```text
============================================================
SECTION AT Z = 20 m
Reference plane: global XY
Block: 1
Selected trunks: 1
------------------------------------------------------------
z                           : 2.000000000000e+01
A                           : 1.111629346493e+00
Cx                          : 3.362452216867e-01
Cy                          : 4.556136265931e-01
Ix                          : 2.445305724392e+00
Iy                          : 9.417046291055e-01
Ixy                         : 3.462877077747e-01
Ip                          : 3.387010353498e+00
Wx                          : 7.772762835223e-01
Wy                          : 6.388238468528e-01
K_torsion                   : 1.127102720826e-02
Q_na                        : 6.814841258717e-01
J_sv_cell                   : 0.000000000000e+00
J_sv_wall                   : 0.000000000000e+00
J_s_vroark                  : 1.343560067181e-01
J_s_vroark_fidelity         : 7.450290664390e-02
I1                          : 2.521224476990e+00
I2                          : 8.657858765071e-01
theta_rad                   : -2.158215157900e-01
theta_deg                   : -1.236566198289e+01
rx                          : 1.483155137837e+00
ry                          : 9.204015702447e-01

============================================================
Loaded YAML files: 1 / 268
Cache hits: 0
```

The example now also prints a final reminder that the results are geometry only and have not undergone structural or mechanical validation.

**Only one of the 268 accepted YAML files was loaded (99.63% fewer geometry files than the full loader).** The area and centroid agree with the previously executed full-geometry query at this station. The returned dictionary is available directly to Python code; the printed report is only an illustration of the API.

#### Reference system and interpretation

The section lies in the global XY plane at the requested Z coordinate. Centroid coordinates refer to the global X and Y axes; centroidal moments of inertia use axes parallel to the global X and Y axes. The principal moments and angle describe the geometric principal axes. Coordinates are expressed in metres, areas in square metres, and second moments of area in metres to the fourth power.

The native API also returns torsion-related indicators. Their applicability to the reconstructed composite blade has not been validated; zero-valued cell or wall indicators do not imply zero physical torsional rigidity. The model uses unit polygon weights, not physical constitutive or density assignments. A section normal to a curved local blade axis is not generally equivalent to the horizontal section evaluated here.

This example illustrates computational access to the underlying geometry, not an external solver integration. A solver adapter must handle rejected intervals explicitly, define its local reference frame, and assign appropriate physical material properties before mechanical calculations. The selective loader does not perform a full-blade integrity check; the native full loader remains available for that purpose.

## Geometry gallery

The following views are selected for inspection of the reconstructed data. Dimensions are in metres in the global coordinate system. Colors identify graphical domains or layer groups; they are not a material-property legend. Camera angles can be adjusted interactively, so the commands reproduce the displayed geometry rather than necessarily the exact screenshot.

### Global geometry

<p align="center">
  <img src="img/Figure_blade9.webp" alt="External blade envelope, full span" width="46%">
  <img src="img/Figure_blade7.webp" alt="Composite blade geometry, full span" width="46%">
</p>

The outer envelope (left) and internal structural domains (right) represent the same blade span. The wireframe exposes the changing geometry along the blade, including the root transition and progressive taper. Graphical Z scaling can improve legibility without modifying the model coordinates.

Standalone global views, without the overhead of native CSF validation:

```bash
python visualize.py full --model reference \
    --directory models/extracted/reference_affine \
    --aspect 0.35 --line-percent 50 --line-width 0.08

python visualize.py full --model composite \
    --directory models/extracted/blade_affine \
    --aspect 0.35 --line-percent 10 --line-width 0.08
```

Use `--aspect 1.0` for true relative geometric proportions and increase `--line-percent` to 50 or 100 for denser wireframes.

### Root region

<p align="center">
  <img src="img/section_z_0m.webp" alt="Root section at 0 m" width="32%">
  <img src="img/section_z_10m.webp" alt="Transition section at 10 m" width="32%">
  <img src="img/section_z_20m.webp" alt="Airfoil section at 20 m" width="32%">
</p>

**Z = 0, 10 and 20 m.** The circular root evolves toward an airfoil section. By Z = 20 m, the two internal shear webs and the distributed shell domains are visible.

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine \
    --z 0 10 20 --fast-sections --save-sections img --no-legend
```

### Mid-span region: local three-dimensional geometry

<p align="center">
  <img src="img/Figure_blade3.webp" alt="Local 3D geometry around 35 m" width="46%">
  <img src="img/Figure_chunck1.webp" alt="Local 3D geometry around 50 m" width="46%">
</p>
<p align="center"><img src="img/Figure_chunck2.webp" alt="Second viewing angle of the same 50 m region" width="55%"></p>

The views show internal polygonal domains along a short longitudinal region, first around Z = 35 m and then around Z = 50 m from two angles. They illustrate how the geometry evolves continuously within accepted trunks and how the internal domains are represented in three dimensions. These are inspection views, not evidence that every local feature is physically exact.

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine --workers 1 \
    --zmin 35 --zmax 35.1 --aspect-z 1 \
    --line-percent 50 --line-width 0.08 --show

python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine --workers 1 \
    --zmin 50 --zmax 51 --aspect-z 1 \
    --line-percent 50 --line-width 0.08 --show
```

The native range selector includes whole accepted trunks: the actual displayed extents in these examples are approximately 34.622–35.816 m and 47.755–51.384 m, respectively.

### Outer region and tip

<p align="center">
  <img src="img/Figure_5.webp" alt="Section at 100 m" width="32%">
  <img src="img/section_z_104.135416667m.webp" alt="Section at approximately 104.135 m" width="32%">
  <img src="img/section_z_117m.webp" alt="Tip section at 117 m" width="32%">
</p>

**Z = 100, approximately 104.135, and 117 m.** The cross-sectional dimensions decrease toward the tip. The internal webs are visible at the first two stations; the terminal section has a much smaller profile. The global X–Y axes retain the spatial displacement of the section rather than artificially recentering it.

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine \
    --z 100 104.1354166666663 117 \
    --fast-sections --save-sections img --no-legend
```

<p align="center"><img src="img/Figure_blade6.webp" alt="Outer span and tip in 3D" width="65%"></p>

The final accepted trunks illustrate the taper toward the end of the blade. The selected whole-trunk extent is approximately 109.837–117 m when requesting the final 5 m.

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine --workers 1 \
    --zmin 112 --zmax 117 --aspect-z 1 \
    --line-percent 50 --line-width 0.08 --show
```

## Additional visualization commands

The standalone viewer offers four modes: `full`, `sector`, `section`, and `sections`. It reads the saved polygon endpoints and uses their linear interpolation without connecting missing intervals. In sector mode it clips the display to the requested limits.

### Standalone three-dimensional portions

```bash
python visualize.py sector --model composite \
    --directory models/extracted/blade_affine \
    --xi 0 --xf 30 --aspect 1 --line-percent 50 --line-width 0.08

python visualize.py sector --model composite \
    --directory models/extracted/blade_affine \
    --xi 45 --xf 55 --aspect 1 --line-percent 50 --line-width 0.08

python visualize.py sector --model composite \
    --directory models/extracted/blade_affine \
    --xi 50 --xf 51 --aspect 1 --line-percent 100 --line-width 0.08

python visualize.py sector --model composite \
    --directory models/extracted/blade_affine \
    --xi 112 --xf 117 --aspect 1 --line-percent 100 --line-width 0.08
```

### Standalone sections

```bash
python visualize.py section --model composite \
    --directory models/extracted/blade_affine --x 20

python visualize.py sections --model composite \
    --directory models/extracted/blade_affine --xi 0 --xf 20 --step 10
```

### Export a global view

```bash
python visualize.py full --model composite \
    --directory models/extracted/blade_affine \
    --aspect 0.35 --line-percent 10 --line-width 0.08 \
    --save img/blade_global.webp --no-show
```

### Native full geometry loading and visualization

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine --workers 1 \
    --line-percent 50 --line-width 0.08 --line-alpha 0.7 --show
```

The native loader reads all accepted YAML files, validates the selected geometry and junctions, and assembles independent CSFStacked blocks. This mode is slower than the standalone viewer. Without `--show`, it performs the loading and validation without opening a plot.

### Interactive section explorer

```bash
python scripts/load_composite_blocks_sections.py \
    --models models/extracted/blade_affine \
    --interactive --z 20 --save-sections img
```

Move the slider or enter a precise global Z coordinate, toggle the legend, and use **Save WebP** to export the current section without interface controls. Only the necessary trunks are loaded; recently accessed trunks are cached. Missing stations are reported as unavailable. The selective viewer is not a full integrity check or mechanical analysis.

| Parameter | Meaning |
| --- | --- |
| `--line-percent` | Display density of longitudinal wire lines, not geometric resolution |
| `--line-width` | Graphical line thickness |
| `--aspect` (standalone) / `--aspect-z` (native) | Display scaling along Z; 1 preserves relative proportions in combined views |
| `--zmin`, `--zmax` (native) | Select whole trunks intersecting a requested region |
| `--line-alpha` (native combined 3D) | Line opacity |
| `--fast-sections`, `--save-sections` (native) | Selective 2D plotting and lossless WebP export |


### Clean-clone reproducibility test

The affine reconstruction pipeline was successfully tested from a clean public GitHub clone on December 26, 2026.

| Metric | Reproduced result |
|---|---:|
| Total intervals | 304 |
| Accepted intervals | 268 |
| Rejected intervals | 36 |
| Independent CSFStacked blocks | 13 |
| Covered length | 116.980432880 m |
| Missing length | 0.019567120 m |
| Longitudinal coverage | 99.983276% |
| Runtime (20 workers) | 23 min 56 s |
| Reproducibility check | PASS |

Test environment: AMD Ryzen 7 8745HS, 8 cores / 16 threads,
15.6 GiB RAM visible to WSL2, Linux kernel 5.15.167.4,
Python 3.13.12, 20 parallel workers.

All predefined numerical and geometric verification criteria
matched the archived reference results.

This test demonstrates procedural reproducibility,
not structural or mechanical validation.

## Verification and limitations

| Quantity | Archived affine model |
| --- | ---: |
| Blade span along Z | 117 m |
| Composite intervals | 304 |
| Accepted / rejected intervals | 268 / 36 |
| Independent CSFStacked blocks | 13 |
| Verified ordinary junctions | 252 |
| Prescribed layer transitions | 3 |
| Covered length | 116.980432880 m |
| Missing length | 0.019567120 m |
| Longitudinal coverage | 99.983276% |

The geometry is not fully complete. Rejected intervals remain uncovered and must not be silently treated as a continuous structural domain. The coverage ratio measures longitudinal extent, **not** local geometric accuracy.

The model represents horizontal sections using an affine approximation to intersections through inclined blade sections. It does not claim exact volumetric equivalence to the original WindIO specification. Local geometric features, layer transitions and the interpretation of source structural data require further verification. No physical material assignments, sectional stiffness/mass validation or structural response are provided.

For source download, regeneration, numerical settings and comparison with the archived reports, see [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

## License

- The source code of this repository is licensed under the
  [GNU General Public License v3.0](LICENSE), consistently
  with the Continuous Section Field (CSF) project.
- The original IEA-15-240-RWT dataset is distributed under the
  [Apache License 2.0](licenses/IEA-15-240-RWT-LICENSE).
- The reconstructed blade geometry is derived from the original
  IEA reference dataset. Attribution and source information
  are provided in the reproducibility documentation.

### Generated models and numerical data

The generated CSF geometry models, downloadable model archives
and numerical verification datasets are distributed under the
[Apache License 2.0](licenses/IEA-15-240-RWT-LICENSE).

This licensing choice is intended to facilitate integration
with independent structural analysis software, including
open-source and proprietary solvers.

---

## Development and Verification

This project was developed with assistance from generative
artificial intelligence tools.

The author defined the conceptual framework, geometric reconstruction
strategy, software requirements, verification criteria, and
reproducibility procedure.

AI tools were also used to propose implementation details, numerical
algorithms, software structures, and documentation. These contributions
were accepted, modified, or rejected based on their consistency with
the intended methodology and the results of the verification process.

The reconstructed geometry was examined through consistency checks,
sectional comparisons, and numerical audits. Further geometric
verification is required. No structural or mechanical validation
is claimed.

Responsibility for the methodology, verification, released software,
generated datasets, and conclusions remains with the author.
The GPL-3.0 license applies to the repository's source code,
not to the generated geometric and numerical datasets.

The original IEA dataset attribution must be preserved.
The generated models are geometric reconstructions, not
official or structurally validated IEA models.
