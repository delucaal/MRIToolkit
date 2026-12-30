<h1 align="center">MRIToolkit</h1>

<p align="center">
  A MATLAB&reg; toolbox for diffusion and quantitative MRI processing — from preprocessing to fiber tractography.
</p>

<p align="center">
  <img src="https://img.shields.io/badge/version-1.8-blue" alt="Version 1.8"/>
  <img src="https://img.shields.io/badge/MATLAB-toolbox-orange" alt="MATLAB"/>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-LGPLv3-green" alt="License: LGPLv3"/></a>
  <a href="https://arxiv.org/abs/1910.05372"><img src="https://img.shields.io/badge/cite-Guo%20et%20al.-lightgrey" alt="Citation"/></a>
</p>

> [!WARNING]
> **MRIToolkit is a research tool and is NOT approved for clinical use.**

---

## Table of contents

- [Overview](#overview)
- [Features](#features)
- [Choosing an interface](#choosing-an-interface)
- [Installation](#installation)
- [Getting started](#getting-started)
- [Toolbox components](#toolbox-components)
- [Versioning and reproducibility](#versioning-and-reproducibility)
- [Citation](#citation)
- [Acknowledgements](#acknowledgements)
- [License](#license)

## Overview

MRIToolkit is a MATLAB&reg; toolbox for processing (diffusion) magnetic resonance imaging (MRI) data. It provides a set of [command line tools](CommandLine) and several libraries that cover all key steps of a diffusion MRI pipeline: preprocessing, signal modelling (DTI, DKI, IVIM and more), estimation of fiber orientations, and fiber tractography.

The goal of MRIToolkit is to integrate [our research output](https://research.umcutrecht.nl/researchers/de-luca/) with established, state-of-the-art methods for (diffusion) MRI processing in a single, consistent framework.

<p align="center">
  <a href="GettingStarted">
    <img src="img/MRIToolkitBanner.png" width="800" alt="Overview of MRIToolkit functionalities"/>
  </a>
</p>

## Features

**Diffusion MRI preprocessing**
- [Signal drift correction](https://onlinelibrary.wiley.com/doi/full/10.1002/mrm.26124)
- [Gibbs ringing correction](https://www.ncbi.nlm.nih.gov/pubmed/26142273)
- MPPCA denoising
- Motion, eddy current and EPI distortion correction, with [B-matrix rotation](https://www.ncbi.nlm.nih.gov/pubmed/19319973)

**Signal modelling**
- [Diffusion Tensor Imaging (DTI)](https://pubmed.ncbi.nlm.nih.gov/8130344/)
- [Diffusion Kurtosis Imaging (DKI)](https://pubmed.ncbi.nlm.nih.gov/15906300/), including the [MK-curve method](https://www.ncbi.nlm.nih.gov/pubmed/30978492)
- Robust deconvolution of multiple water pools (NNLS / L2NNLS / PL2NNLS), as in [De Luca et al. 2018](https://onlinelibrary.wiley.com/doi/full/10.1002/nbm.3965)

**Spherical deconvolution and tractography**
- [Constrained Spherical Deconvolution (CSD)](https://www.ncbi.nlm.nih.gov/pubmed/18583153) and [Multi-shell CSD](https://www.sciencedirect.com/science/article/pii/S1053811914006442)
- [Damped Richardson–Lucy](https://www.ncbi.nlm.nih.gov/pubmed/19781650)
- [Generalized Richardson–Lucy (GRL)](https://arxiv.org/abs/1910.05372)
- [mFOD](https://www.biorxiv.org/content/10.1101/739136v1)
- Fiber tractography, including simultaneous tracking of multiple FODs

**Tract clustering and interoperability**
- Automatic fiber clustering with the [WhiteMatterAnalysis (WMA)](https://github.com/SlicerDMRI/whitematteranalysis) pipeline
- Bundle segmentation with [BundleSeg / RecoBundlesX](https://scil-documentation.readthedocs.io/en/latest/tools/recobundles.html)
- Initial Python interoperability, used to interface with [Scilpy](https://scilpy.readthedocs.io/en/latest/)

## Choosing an interface

| | **Command line tools** | **Core libraries** |
|---|---|---|
| **Intended for** | Processing data with as few commands as possible | Advanced features, prototyping, extending the code |
| **Location** | [`CommandLine/`](CommandLine) | [`Core/`](Core) |
| **Stability** | Behaviour kept as unchanged as possible across versions | API may change when needed to implement new methods |
| **Documentation** | [Documented](CommandLine/Readme.md) and actively improved | [API reference](docs/api/README.md) and `help` on individual functions |

> [!NOTE]
> The command line tools currently also require MATLAB. Standalone compiled binaries are planned for a future release.

## Installation

### 1. Get the code

```bash
git clone https://github.com/delucaal/MRIToolkit.git
```

Then, in MATLAB, add the toolbox to the path:

```matlab
cd /path/to/MRIToolkit
MRIToolkitInit
```

A step-by-step guide is also available as a [PDF](img/MRIToolkitInstallationNotes.pdf).

### 2. Configure dependencies

| Dependency | Required for | Notes |
|---|---|---|
| [Elastix](https://elastix.lumc.nl/) | Image registration (motion / eddy / EPI correction) | **Required.** See setup below. |
| [NODDI toolbox](http://mig.cs.ucl.ac.uk/index.php?n=Tutorial.NODDImatlab) | mFOD | Optional. Add it to the MATLAB path. |
| [ExploreDTI](http://www.exploredti.com) | Visualization of tractography and other results | Optional. All ExploreDTI functions needed for processing are already bundled. |
| Visor | Visualization of tractography | Optional. A fast visualization tool currently under development by our group. |

**Elastix setup**

1. Obtain the Elastix executables in one of the following ways:
   - let MRIToolkit download them for you by running `ImageRegistrations.DownloadElastix()` in MATLAB;
   - download pre-built executables for your platform [here](https://surfdrive.surf.nl/files/index.php/s/v8YMk8M49rCMB2q);
   - compile Elastix yourself.
2. Copy [`init/TemplateMRIToolkitDefineLocalVars.m`](init/TemplateMRIToolkitDefineLocalVars.m) to your default MATLAB user folder (e.g. `~/Documents/MATLAB`) and rename it to `MRIToolkitDefineLocalVars.m`.
3. Edit that file and set `MRIToolkit.Elastix.Location` to the folder containing the Elastix executables.

## Getting started

- Worked examples are available in [`GettingStarted/`](GettingStarted).
- Usage of each command line tool is described in [`CommandLine/Readme.md`](CommandLine/Readme.md).
- All public classes and methods are described in the [API reference](docs/api/README.md).
- Most functions accept MATLAB name/value argument pairs. Use the built-in help to list the available options, e.g.:

  ```matlab
  help MRTQuant.LoadNifti
  ```

> [!NOTE]
> NIfTI files can be given as `.nii` or `.nii.gz`: if the named file does not exist, the other extension is used. Output names given explicitly are used as they are. When MRIToolkit chooses the name (an output prefix, or a default output), the output is compressed if the input was, or if `MRTQuant.EnforceNiiGz(true)` is set. Every output comes with a `.json` sidecar describing how it was made (disable with `MRTQuant.EnforceJSON(false)`).

## Toolbox components

| Component | Description |
|---|---|
| [`CommandLine`](CommandLine) | One-call functions that together form a complete diffusion MRI processing pipeline (NIfTI in, NIfTI out). Used in multiple studies and kept stable across versions. |
| [`Core/MRTQuant`](Core/MRTQuant.m) | Core functionality: NIfTI I/O, preprocessing, DTI/DKI quantification. |
| [`Core/MRTTrack`](Core/MRTTrack.m) | Spherical deconvolution and tractography, including GRL, mFOD and newer methods under development. Includes functions adapted from [HARDI Tools](https://www.neuroimagen.es/webs/hardi_tools/) by Erick Canales-Rodríguez. |
| [`Core/MRT_Library`](Core/MRT_Library.m) | Heavily modified ExploreDTI functions and methods under active development. |
| [`ExploreDTIInterface`](ExploreDTIInterface) | Consolidated library of functions from [ExploreDTI](http://www.exploredti.com), included and adapted. |
| [`ImageRegistrations`](ImageRegistrations) | Image registration utilities based on [Elastix](https://www.ncbi.nlm.nih.gov/pubmed/19923044). |
| [`ThirdParty`](ThirdParty) | Third-party utilities, including EPG code by [Brian Hargreaves](http://web.stanford.edu/~bah/software/epg/). |

## Versioning and reproducibility

MRIToolkit is under active development and is updated regularly with bug fixes and new methods; the library API in particular may change between releases. See the [Changelog](Changelog.md) for details.

> [!CAUTION]
> **Do not mix outputs from different versions of MRIToolkit within the same study**, even when using only the command line tools. They rely internally on the core libraries, whose outputs may change across versions.

## Citation

If you use MRIToolkit in your research, please cite the work in which it was first introduced:

> Guo F., Leemans A., Viergever M. A., Dell'Acqua F., De Luca A. *Generalized Richardson-Lucy (GRL) for analyzing multi-shell diffusion MRI data.* [arXiv:1910.05372](https://arxiv.org/abs/1910.05372)

Please also cite the original publications of the specific methods you use (linked in [Features](#features)), as well as ExploreDTI:

> Leemans A., Jeurissen B., Sijbers J., Jones D. K. *ExploreDTI: a graphical toolbox for processing, analyzing, and visualizing diffusion MR data.* Proc. 17th Annual Meeting of the ISMRM, Honolulu, Hawaii, USA, 2009, p. 3537.

## Acknowledgements

MRIToolkit partly builds on the codebase of [ExploreDTI](http://www.exploredti.com). Many thanks to Alexander Leemans and Ben Jeurissen for making this possible.

## License

MRIToolkit is distributed under the [GNU Lesser General Public License v3.0 (LGPLv3)](LICENSE).

---

<p align="center">
  &copy; 2019–2026 Alberto De Luca
</p>
