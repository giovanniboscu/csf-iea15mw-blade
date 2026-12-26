# Reproducibility: IEA-15-240-RWT blade geometry with CSF

This procedure regenerates the CSF blade geometry from the original WindIO dataset, independently of the pre-generated ZIP archives. It checks the resulting composite model against the archived reference reports.

For quick visualization of the supplied models, see [README.md](../README.md).

## 1. Clone and prepare the environment

The commands below assume Linux (or WSL2), Python and the command-line tools `git`, `curl`, `bash` and `sha256sum`. The reference run used Python 3.13.12; see [ENVIRONMENT.txt](../ENVIRONMENT.txt).

```bash
git clone https://github.com/giovanniboscu/csf-iea15mw-blade.git
cd csf-iea15mw-blade
python -m venv .venv
source .venv/bin/activate
```

CSF itself is distributed as the Python package `csfpy`:

```bash
pip install csfpy
```

For reproducibility use the pinned versions in [requirements.txt](../requirements.txt) instead of relying on the latest package versions. The following command also installs CSF (`csfpy==0.3.0`), so the preceding basic CSF installation can be skipped.

```bash
python -m pip install -r requirements.txt
```

The pins describe the reference environment, not a fully locked set of all transitive dependencies. Differences in dependencies, GEOS, OS or floating-point behavior may affect geometric decisions.

## 2. Run the full reproduction

No extracted model archives are needed. From the repository root:

```bash
python reproduce.py --projection affine --workers 20
```

This is the single production command. It automatically downloads the source and regenerates the envelope and composite geometry. The worker count controls parallelism, not the geometry; choose a smaller number if memory or CPU availability is limited. Native final loading uses one worker.

The historical affine production run took approximately 20 minutes for the three composite generation/refinement phases with 20 workers. Actual time, including source preparation and final loading, depends on the system.

The script refuses to reuse an existing `reproduced/affine/` directory, preventing accidental mixing of independent runs. Move an old reproduction directory aside before repeating the run.

## 3. Verify the reproduced model

```bash
(cd expected && sha256sum -c SHA256SUMS)
python verify.py --projection affine
```

The checksum command checks the archived reference documents. The verifier compares the actual reports in `reproduced/affine/composite_final/` with `expected/affine/`. It requires the same interval manifests, domain counts, acceptance decisions, reported reasons and junctions, and compares numerical geometry audit indicators using relative tolerance `1e-6` and absolute tolerance `1e-9` (area indicators in m²). It also checks that accepted segment YAML files exist.

The anticipated result is:

```text
PASS: complete = False
PASS: intervals = 304
PASS: passed = 268
PASS: failed = 36
PASS: junctions = {'PASS': 252, 'SOURCE_TRANSITION': 3}
PASS: vertices = 240
PASS: retry_samples = 101
PASS: retry_max_refine = 4
PASS: Accepted segment manifest
PASS: Interval topology and acceptance
PASS: Geometric audit indicators
PASS: Junction audit
Covered length: 116.980432880 m
Missing length: 0.019567120 m
Coverage: 99.983276%

REPRODUCIBILITY CHECK: PASS
Geometry only; no structural validation.
```

The native loader should report 13 independent contiguous CSFStacked blocks. The status `complete: false` is expected: 36 rejected intervals are explicitly retained in the audit, with about 19.567 mm of total missing longitudinal extent.

Agreement of audit reports does not establish byte-for-byte identity of the YAML vertices or physical validation of the blade.

## 4. Visualize the newly reproduced geometry

Use the outputs of the reproduction, not the pre-generated archives:

```bash
python visualize.py full --model reference \
    --directory reproduced/affine/reference \
    --aspect 0.35 --line-percent 50 --line-width 0.08

python visualize.py full --model composite \
    --directory reproduced/affine/composite_final \
    --aspect 0.35 --line-percent 10 --line-width 0.08
```

Native CSF section exploration:

```bash
python scripts/load_composite_blocks_sections.py \
    --models reproduced/affine/composite_final \
    --interactive --z 20 --save-sections img
```

All additional examples in [README.md](../README.md) can be used with the corresponding reproduced model directory substituted for the extracted archive directory.

## 5. What the reproduction command does

The following describes the existing script [reproduce.py](../reproduce.py); these stages are executed automatically and need not be run separately.

1. **Acquire the original data.** [download_source.sh](../download_source.sh) downloads the source YAML and its original license from the fixed revision `27ec26872d043da893ba16892b6a6d97b057161e` of the [IEA-15-240-RWT repository](https://github.com/IEAWindSystems/IEA-15-240-RWT). The [original YAML](https://github.com/IEAWindSystems/IEA-15-240-RWT/blob/27ec26872d043da893ba16892b6a6d97b057161e/WT_Ontology/IEA-15-240-RWT.yaml) is checked against SHA-256 `af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978`.
2. **Prepare the geometric discretization.** [blade_geometry.py](../scripts/blade_geometry.py) reconstructs the source outer shape with `rthick` airfoil interpolation and 241 sampled points, derives the adaptive longitudinal knot CSV at the 0.1% setting, and produces diagnostic geometry files. The adaptive knot CSV is derived, not part of the original dataset.
3. **Generate the outer envelope.** [generate_csf.py](../scripts/generate_csf.py) creates 110 independent CSF segments, with 240 contour vertices per section, using the selected projection convention.
4. **Generate the composite geometry.** [build_blade.py](../scripts/build_blade.py) imports the original structural data and orchestrates the Boolean-based domain construction. It performs the initial generation, topology retries, a web-clipping stage and a final same-layer merging stage.
5. **Refine rejected intervals.** [retry_composite_intervals.py](../scripts/retry_composite_intervals.py) is executed twice more, each with 101 validation samples and maximum refinement depth 4. Accepted segment files are retained unchanged. Failed segments are subdivided or retained as rejected.
6. **Load accepted geometry.** [load_composite_blocks_sections.py](../scripts/load_composite_blocks_sections.py) validates native CSF geometry and ordinary junctions, recognizes prescribed source layer transitions, and constructs independent contiguous CSFStacked blocks. It does not fill missing intervals.

The production script sets the geometry method to `boolean`, the projection to `affine` by default, and clears inherited `CSF_BLADE_*` environment overrides before setting the chosen configuration. Intermediate rejection messages are normal; the final audit determines acceptance.

### Generated directories

| Path | Contents |
| --- | --- |
| `source/` | Downloaded original WindIO YAML and license, checksums, derived knots and geometric diagnostics |
| `reinforcements.yaml` | Imported source structure and material definitions for domain generation |
| `reproduced/affine/reference/` | Outer-envelope CSF geometry and manifest |
| `reproduced/affine/composite/` | Staged composite generation |
| `reproduced/affine/composite_refined/` | First additional refinement |
| `reproduced/affine/composite_final/` | Final composite YAML and action files, accepted manifest, audit, junctions and status |

The supplied `models/*.zip` and `expected/` reference reports are not required as inputs to the generation process. The expected reports are used only for the subsequent comparison. Archived volumetric experiments in `expected/volumetric/` are diagnostic records, not automatically regenerated by this production procedure.

## 6. Optional comparison with the original projection convention

The affine convention is the default production configuration. The original orthogonal projection remains available:

```bash
python reproduce.py --projection projected --workers 20
python verify.py --projection projected
```

Its results are kept in `reproduced/projected/` and compared against `expected/projected/`, not the affine reports. The archived configurations have identical interval manifests and acceptance decisions but intentionally different transverse coordinates.

The affine correction assumes the source blade reference axis lies in the global XZ plane. For projected coordinates `Xproj, Yproj`, axis X coordinate `Xa`, and unit axis tangent Z component `tz`, the correction is `X = Xa + (Xproj - Xa) / tz²` and `Y = Yproj`. The Z station is unchanged. This represents the exact horizontal intersection of a straight inclined prism with constant section and is an approximation for a variable, twisted, curved blade.

## 7. Scope of the reproduced data

The output represents geometry and polygon identities only. Material weights are unity; actual anisotropic laminate constitutive models and mechanical properties have not been integrated into the CSF model. A solver-specific adapter, material assignment and mechanical validation remain separate tasks.

The numerical reconstruction is subject to local geometric approximation, incomplete longitudinal coverage and unresolved source interpretation and layer-transition details. No gaps are filled, no exact volumetric equivalence is claimed, and no structural model of the blade has been solved.
