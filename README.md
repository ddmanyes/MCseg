# MCseg

**English** | [繁體中文](README_zh.md)

### AI agent-guided workflow search for no-code cell segmentation and transcript attribution in spatial transcriptomics

[![bioRxiv preprint](https://img.shields.io/badge/bioRxiv-2026.09.20.752837-b31b1b)](https://doi.org/10.64898/2026.09.20.752837)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](pyproject.toml)

**MCseg (Multiple Cellpose Segmentation)** helps spatial transcriptomics researchers turn **Visium HD H&E images and 2-µm expression bins into cell-level spatial transcriptomic data** through a local, no-code interface. It connects ROI selection, cell segmentation, transcript attribution, quality control, clustering, cell-type annotation, spatial visualization, and export in one web interface. A CLI supports scripted whole-slide processing. Users can inspect segmentation masks and adjust parameters for their tissue. For method design, performance evaluation, and limitations, see the [bioRxiv preprint](https://doi.org/10.64898/2026.09.20.752837).

An AI agent helped search candidate workflows during method development. **Routine analysis runs the retained workflow locally: no AI-agent search, external language-model API, or Xenium reference data is required.** Initial installation and model downloads require internet access.

**[Read the paper](https://doi.org/10.64898/2026.09.20.752837) · [Download & install](#desktop-installation-windows-and-macos) · [Usage guide](docs/usage.md) · [Cite MCseg](#citation)**

[Quick start](#quick-start) · [Workflow](#workflow) · [CLI](#command-line-use) · [Reproducibility](#reproducibility)

**Before your first analysis:** Windows 0.2.2 includes the H&E correction but has not been validated on real tissue end to end. The macOS 0.2.1 installer does not include the correction; macOS users should [install from current source](#install-from-source). See the [release status](#desktop-installation-windows-and-macos) before choosing a download.

## Workflow

<p align="center">
  <img src="docs/fig1_development_deployment.png" width="1000" alt="MCseg development and deployment: a researcher-defined library and Xenium-scored AI-agent search lead to a retained segmentation workflow; a local no-code interface connects image import, segmentation, RNA counting, analysis, and export. H&E, MCseg masks, and Xenium reference boundaries appear at right.">
</p>

**Development and deployment are separate.** (a) Researchers define the operation library, reference data, objective, and execution constraints; an agent proposes and evaluates candidates, and researchers review the retained workflow. (b) Users run the local platform on their own images and spatial expression data. (c) Representative H&E, MCseg masks, and Xenium reference boundaries. Xenium boundaries are computational references, not manually drawn whole-cell ground truth.

<details>
<summary>Figure source and model terminology</summary>

This figure is cropped from the supplied manuscript artwork without resampling or changing panel content. The original artwork contains the typographical label “spsam”, which refers to `cpsam`; see the [model implementation](#model-implementation). Crop provenance is recorded in [figure-source.md](docs/figure-source.md).

</details>

| Step | What you do | Main result |
| --- | --- | --- |
| Set up data | Select H&E and matching Space Ranger outputs | Validated input paths |
| Select regions | Draw ROIs, or use the whole-slide CLI | Image crops and spatial coordinates |
| Segment cells | Run the multi-pass ensemble and constrained expansion | Cell masks |
| Attribute expression | Assign spatial bins to masks and aggregate counts | Cell × gene AnnData matrix |
| Analyze | Filter cells, compute PCA/UMAP/Leiden, and annotate with CellTypist | Cell profiles and labels |
| Explore and export | Inspect spatial expression and export results | AnnData, Xenium Explorer, or Loupe Browser outputs |

See the [interface tour](docs/usage.md#interface-tour), [step-by-step guide](docs/usage.md#usage-guide), and [output structure](docs/usage.md#output-structure).

## Quick start

### Inputs and requirements

Prepare an H&E image and its **matching** Space Ranger Visium HD outputs:

- H&E image, typically a tiled BigTIFF (`.btf`, `.tif`, or `.tiff`).
- `tissue_positions.parquet` and `filtered_feature_bc_matrix.h5` for the **2-µm bins**.
- The associated spatial metadata needed by the selected workflow. Separately scanned images require registration before transcript attribution; see [image formats and alignment](docs/usage.md#supported-image-formats).

Source installation uses **Python ≥3.10**, **uv**, and **Node.js/npm** for the web UI. CLI-only use does not require Node.js. Plan for at least 16 GB RAM and additional memory for large images; actual memory and disk needs depend on the data and installed dependencies. The manuscript analyses used Apple Silicon with MPS. CPU execution is supported, but CPU runtime was not systematically benchmarked; the reported geometric runs took approximately 20–40 min per ROI with MPS.

### Desktop installation (Windows and macOS)

Desktop packages include the MCseg interface, backend application files, and the `uv` environment manager. **You do not need to install Python, Node.js, Rust, or uv manually.** On first launch, the app downloads and prepares its Python/PyTorch/Cellpose dependencies. It is not an offline installer: keep the computer online and allow at least 15 GB of free disk space for setup, plus space for your datasets and results.

| Platform | Installation path | Status |
| --- | --- | --- |
| Windows 10/11, Intel/AMD x64 | [Download installer 0.2.2](https://github.com/ddmanyes/MCseg/releases/download/desktop-v0.2.2/mcseg_0.2.2_x64-setup.exe) | Includes the H&E correction; installation and first launch verified on Windows 11 |
| macOS, Apple Silicon | [Install from current source](#install-from-source) | The published 0.2.1 DMG lacks the H&E correction; no corrected macOS installer is available |

**Validation scope:** Windows 0.2.2 passed build, payload, installation, and first-launch checks. No real-tissue analysis was run as part of that release validation. Start with a small ROI and inspect the masks before a larger analysis. See [release details](https://github.com/ddmanyes/MCseg/releases/tag/desktop-v0.2.2), [SHA-256](https://github.com/ddmanyes/MCseg/releases/download/desktop-v0.2.2/mcseg_0.2.2_x64-setup.exe.sha256), and [build provenance](https://github.com/ddmanyes/MCseg/releases/download/desktop-v0.2.2/mcseg_0.2.2_x64-setup.exe.build.json).

The H&E correction changes a segmentation input. Existing manuscript results have not been revalidated by these release checks; see [reproducibility](#reproducibility) before comparing results. Technical details are in the [deconvolution correction note](docs/color_deconvolution_fix.md).

Desktop versions are separate from the source/Python package version (`0.8.0`). GitHub's “Source code” archives are not desktop installers. Release availability checked on October 2, 2026.

#### Windows

1. Double-click **`mcseg_0.2.2_x64-setup.exe`** and follow the installation wizard.
2. If Microsoft Defender SmartScreen reports an unrecognized app, verify that the installer came from the MCseg maintainer before selecting **More info → Run anyway**, when available under your system policy.
3. Launch **MCseg** from the Start menu. Leave the setup window open while it prepares the environment and starts the analysis engine.
4. When initialization completes, the main interface opens. Select your data and follow the [usage guide](docs/usage.md#usage-guide).

#### macOS (Apple Silicon)

Use the [source installation instructions](#install-from-source) below for the corrected workflow.

<details>
<summary>Historical desktop packages</summary>

The [macOS 0.2.1 DMG](https://github.com/ddmanyes/MCseg/releases/download/desktop-v0.2.1/mcseg_0.2.1_aarch64.dmg) is an Apple Silicon pre-release built from `f73665f`. It does **not** include the H&E correction. It is retained for version tracking, not recommended for new analyses. No Intel Mac installer is listed.

The 0.2.0 packages under [v0.8.0](https://github.com/ddmanyes/MCseg/releases/tag/v0.8.0) also predate the correction and bundled developer analysis state; they are superseded.

</details>

#### First-launch troubleshooting

| Symptom | What to check |
| --- | --- |
| Setup appears stalled | Expand the setup log; check connectivity, free disk space, and whether packages are still downloading. Resolve the reported error before choosing **Retry**. |
| Port 8001 is already occupied | Stop your other MCseg/backend session, or identify the unrelated application using the port before proceeding. |
| Installer does not match the computer | Check x64 Windows versus Apple Silicon macOS; use source installation for other environments. |

### Install from source

For developers, CLI users, or systems without a matching desktop package:

Install [uv](https://docs.astral.sh/uv/getting-started/installation/) and [Node.js](https://nodejs.org/), then clone onto a local native filesystem (APFS on macOS, NTFS on Windows, or a native Linux filesystem):

```bash
git clone https://github.com/ddmanyes/MCseg.git
cd MCseg
uv sync
npm --prefix frontend install
```

Start the backend from the repository root:

```bash
uv run uvicorn backend.main:app --host 127.0.0.1 --port 8001
```

In a second terminal, from the same repository root:

```bash
npm --prefix frontend run dev
```

Open **[http://localhost:3000](http://localhost:3000)**, select your data, and follow the [usage guide](docs/usage.md#usage-guide). The same commands work in PowerShell. Initial dependency and model downloads can take time.

<details>
<summary>Launcher scripts and external drives</summary>

The repository also provides `start.sh` and `start.ps1`. Inspect them before use: the current macOS shell launcher recreates the repository environment as a symlink to `~/.venvs/msseg` and terminates processes listening on ports 8001/3000. The two-terminal commands above make those steps unnecessary on a native filesystem.

For ExFAT external drives, prefer keeping the checkout and Python environment on the system disk while reading data from the external drive. Windows ExFAT installations may require `UV_LINK_MODE=copy`; see [troubleshooting](docs/usage.md#troubleshooting).

</details>

## Command-line use

The executable retains its existing name, **`msseg-segment`**.

```bash
uv run msseg-segment \
  --btf /path/to/image.btf \
  --tp /path/to/tissue_positions.parquet \
  --h5 /path/to/filtered_feature_bc_matrix.h5 \
  --out /path/to/output \
  --tissue crc \
  --cpsam
```

This runs segmentation, bin attribution, cell-matrix aggregation, and CellTypist annotation. Add `--export-xenium` for an Explorer bundle, `--skip-celltypist` to omit annotation, or `--no-gpu` for CPU execution. Supplying only `--btf` and `--out` runs segmentation alone. `--cpsam` enables three additional passes for the seven-pass configuration. Both the primary and additional passes use `cpsam`.

```bash
uv run msseg-segment --help
```

See [all options and PowerShell examples](docs/usage.md#cli-no-ui-whole-slide-pipeline).

## Method and configuration

The retained workflow combines CLAHE preprocessing, multiple Cellpose `cpsam` passes across image representations and diameter settings, priority-based mask integration, optional transcript-density rescue, and Voronoi-constrained boundary expansion. The application exposes a shorter configuration and optional passes for the seven-pass workflow.

Transcript attribution maps bin centroids into image/mask coordinates and sums their counts into a sparse cell × gene matrix. Correct registration, pixel scale, and ROI offsets are essential. The application's RNA-counting stage can additionally expand masks through `rna_counting.dilation_px`; this changes the attribution geometry and must be recorded when comparing results or reproducing a benchmark.

Configuration lives in [`config/pipeline.yaml`](config/pipeline.yaml) and [`config/profiles/`](config/profiles/). Tissue profiles provide starting values; pipeline and runtime settings can override them. Review the final masks and effective parameters for each dataset.

### ROI counting and export

ROI counting uses the nearest pixel (ties to even) by default. To reproduce the archived CRC ROI 15 bin assignments, use the **archived mask** with `rna_counting.roi_coordinate_mode: floor` and `rna_counting.dilation_px: 0`. The coordinate option only affects ROI counting. Each ROI's `cellpose_cells.h5ad` records the effective settings in `uns["rna_counting"]`.

Spatial expression plots, region summaries and browser exports use `layers["counts"]` when available. Otherwise `X` must contain nonnegative integer counts. For Loupe, run `uv run python -c "import loupepy; loupepy.setup()"` once in the project terminal and review the 10x license. The Intel macOS converter needs Rosetta 2 on Apple Silicon.

### Model implementation

MCseg uses Cellpose **`cpsam`** for its multi-pass ensemble. The passes vary image representation, diameter, and cell-probability threshold rather than combining different model families. The seven-pass configuration consists of three diameter-based passes, one hematoxylin pass, and three additional `cpsam` passes. The [`_load_primary_model`](backend/src/segmentation/cellpose_runner.py) loader records the resolved model-weight path in the run log.

For reproducibility, retain the analysis revision, environment, actual model weights, and effective run configuration.

## Reproducibility

**Manuscript analyses and the current application need to be distinguished.** The archived [LUAD benchmark script](analysis/scripts/analysis/08_luad_benchmark.py) retains the earlier H&E inverse-transpose formula, while the [current application](backend/src/segmentation/cellpose_runner.py) uses the corrected formula. The [correction record](docs/color_deconvolution_fix.md) reports no rerun of historical segmentation or model inference. Published benchmark values therefore do not validate the corrected application. Reproducing a manuscript result requires its analysis code and configuration; evaluating the corrected application requires a new run with its revision recorded.

| Resource | Contents |
| --- | --- |
| [`analysis/scripts/`](analysis/scripts/) | Benchmark analyses and figure scripts |
| [`analysis/data/`](analysis/data/) | Committed metrics and summary tables |
| [`analysis/supplementary/`](analysis/supplementary/) | Supplementary notes and tables; check their revision against the manuscript |
| [`docs/autoResearch/`](docs/autoResearch/) | Development prompt, runner, and starter templates |
| [`backend/src/`](backend/src/) | Deployed analysis implementation |

The agent-guided development loop adapted the AutoResearch approach: researchers chose candidate operations, reference data, scoring, prompts, and execution limits; the agent proposed and evaluated executable workflows, and researchers reviewed the retained configuration. The development templates are separate from routine analysis and require their own API setup. Their presence alone does not establish a complete archive of every historical search run.

For a reproducible run, retain the Git revision, resolved dependencies, model-weight identity, input dataset and coordinates, effective segmentation/counting settings, and logs. The repository package retains the historical name `msseg`. New installations from the current source, the Windows 0.2.2 package, or the cleaned macOS 0.2.1 package start with empty input paths and no selected ROIs; configure your own dataset before analysis. Existing installations may retain previously saved settings.

### Data availability

- **LUAD:** paired [post-Xenium Visium HD](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-human-lung-cancer-post-xenium-expt) and [Xenium Prime 5K](https://www.10xgenomics.com/cn/datasets/xenium-human-lung-cancer-post-xenium-technote) data from 10x Genomics (Experiment 2); six development ROIs.
- **CRC:** [GEO GSE280318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280318); 15 transcript-benchmark ROIs and a separate expert-reviewed ENACT region from the same section.
- **Breast cancer:** public [fresh-frozen human breast cancer Visium HD data](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-human-breast-cancer-fresh-frozen) from 10x Genomics, used for fixed-workflow transfer.

The manuscript states that processed AnnData objects and segmentation masks will be deposited in Zenodo. A public Zenodo deposit identifier is not yet provided here; the preprint DOI is available in the [citation](#citation).

## Citation

For method design, performance evaluation, and limitations, refer to the bioRxiv preprint below. If you use MCseg, please cite it:

> Chan, C.-R., Chang, N.-W., Wang, C.-Y., Tan, H.-Y., and Lin, S.-J. (2026). **MCseg: AI agent-guided workflow search for no-code cell segmentation and transcript attribution in spatial transcriptomics.** *bioRxiv* [preprint]. [https://doi.org/10.64898/2026.09.20.752837](https://doi.org/10.64898/2026.09.20.752837).

Chan and Chang contributed equally. The preprint was posted on September 25, 2026; it has not been certified by peer review.

## Support and license

For usage details, see the [user guide](docs/usage.md); for problems, [open an issue](https://github.com/ddmanyes/MCseg/issues) with your OS, Git revision, package versions, command/settings, and relevant logs.

MCseg is released under the [MIT License](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and the [desktop build and verification guide](docs/desktop-build.md).
