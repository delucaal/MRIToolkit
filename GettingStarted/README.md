# MRIToolkit - Getting started

Worked examples showing how to process diffusion MRI data with MRIToolkit, both with the [command line tools](../CommandLine) and with the MATLAB libraries.

## Before you start

1. Install MRIToolkit and configure Elastix as described in the [main README](../README.md#installation).
2. In MATLAB, add the toolbox to the path:
   ```matlab
   cd /path/to/MRIToolkit
   MRIToolkitInit
   ```
3. Download the [example dataset](https://surfdrive.surf.nl/files/index.php/s/kAYfZ0xugHKOC4t). Most examples expect its `RawNii` folder as working directory.

> [!NOTE]
> The example dataset is provided for testing only. **Do not publish or redistribute it without consent.**

## Examples

See [Diffusion](Diffusion) for the full list. A good starting point:

- **Command line:** [Example 0](Diffusion/0_CommandLine) runs a complete pipeline, from raw data to tractography, with one command per step.
- **MATLAB:** [Example 1](Diffusion/2_Preprocessing_DTI) (preprocessing and DTI), followed by [Example 2](Diffusion/3_SphericalDeconv) (spherical deconvolution and tractography).

Each script is split into `%%` sections, so it can be run step by step in the MATLAB editor. Use `help` on any function for all its options, e.g. `help MRTTrack.PerformGRL`, or browse the [API reference](../docs/api/README.md).
