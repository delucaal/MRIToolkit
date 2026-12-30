Unreleased:
- Fix: MRTQuant.PerformMPPCADenoising (also used by mrtd_preproc -denoise 1) could
  silently drop slices when the number of slices was not a multiple of the
  number of parallel workers, failed on volumes with few slices, and slightly
  under-weighted the slices at the boundaries between workers. The result is
  now identical for any number of workers. Denoised data from earlier
  versions should be checked (number of slices) and re-processed if affected.
- NIfTI files can be given as .nii or .nii.gz everywhere. Output names given
  explicitly are used as they are; outputs named by MRIToolkit (prefixes,
  defaults) are compressed if the input was, or with MRTQuant.EnforceNiiGz.
  New helpers: MRTQuant.NiiBaseName, MRTQuant.FindNii, MRTQuant.NiiOutputExt.
  Fixes SelectVolumesWithBvals/WithIndices and Gibbs ringing correction on
  .nii.gz inputs, and "x.ni.json" sidecar names.
- JSON sidecars: named after their output (x.nii.gz -> x.json) and with the
  same fields everywhere (CallFunction, Description, ReferenceFile,
  ProcessingType, Parameters). Method options are now under "Parameters"
  (tracking options under "Parameters.Tracking"). New sidecars for MP-PCA
  denoising, GRL/mFOD outputs, IVIM/free-water fits, spectral deconvolution,
  RestoreSpatialDimensions, EDTI_Data_2_Nii, tract termination/filtering and
  mrtd_preproc. MatMetrics2Nii sidecars now match the exported files and
  describe the right metric.
- Fix: the DTI/DKI fit no longer leaves a "_FPtemp" copy next to the input.
- Fix: mrtd_preproc -out with a .nii extension produced "name..nii".
- Documentation of the remaining public methods (NiftiIO_basic, MRTTrack
  deconvolution object, masking and b-matrix helpers).
- API reference in docs/api, generated from the help text with
  docs/make_api_reference.m (one page per public class).
- Unknown (e.g. misspelled) options given to MATLAB methods are reported with
  a warning instead of being silently ignored; options not given as
  name/value pairs give an error.
- Fix: whole brain FOD tractography in parallel mode ignored
  MRIToolkit.fibertracker.type/parameters (any custom tracker became
  DistProbSHTracker with fixed settings). Serial and parallel tracking now
  build the tracker the same way; DistProbSHTracker keeps its previous
  parallel defaults, which can be changed with MRIToolkit.fibertracker.parameters.
- MRTTrack.PerformCSD, PerformMocoEPI and the MRTTrack deconvolution setup
  stop with a clear error when they fail, instead of printing a message and
  letting the next step fail with an unrelated error.

New in this version [1.7]:
- Initial support for calculating structural connectivity (based on tools from EDTI)

Update 11-12-2024:
- Bug fixes 
- Updated compatibility to the latest version of WhiteMatterAnalysis
- Initial support for tractography with Scilpy tools

Update 17-02-2023:
- This is the last stable release before a major change in structure. From the next release, all main functionalities will be come available as standalone commands and be designed to fully rely on Niftis only.
- Fixes to the handling of Nifti headers
- Automated brain extraction using image registration
- added new class MRT_Library that will collect all own methods currently in MRTTrack and MRTQuant (transition in progress). This will clean MRTTrack and MRTQuant which are meant as documented interfaces.
- Dramatic speed up of GRL and mFOD (major revision of MRTTrack.PerformDeconv)
- Changes to MRTQuant.LoadNifti and SaveNifti, which now allows to preserve the original header of NIFTIs (if required). In future releases, no modifications of the headers will be required.
- Update of Neuro.m to support the latest version of Elastix
- Compressed niftis are now (un)compressed in a temporary folder
- Added functions to track multiple FODs simultaneously
- Changes to the automatic handling of Q-S form of NIFTIs
- New mFOD fiber tracking
- New TerminateTractsWithFraction approach with 1 voxel tolerance
- Moved Trackers to aanother location
- Fixes to SHPrecomp
- Fixes to MRIToolkitInit
- Tractography can now use parallel computing
- Handling of NIFTI scaling factors
- Failsafe mode for registration
- Support for FSL Eddy
- Support for FOD normalization
- One call command to run GRL
- Fix for MSCSD (probably still needs amendment on the detection of data shells)
- Fix fot CAT12 processing
- command line fixes
- standardized preproc includes conformation
- fixes to conformation
- support for offset in DKI for GRL
- fixes to DKI export


Update 09-2021:
- [NEW] Checkout the [tutorial](https://github.com/delucaal/MRIToolkit/tree/master/GettingStarted/Diffusion/7_WMA) on how to install/use automated tractography clustering (WMA) algorithm with CSD/GRL/mFOD
- Fixes to MSCSD-related functions
- Fixes to WM automated clustering
- Support for Q-form in MRTTrack.ConformSpatialDimensions() 
- New FOD scaling mode for GRL/mFOD
- Renaming of some command line functions
- Added an option to customise the number of dRL iterations
- New functions to estimate SNR from b=0s/mm2 images (MRTQuant)


Update 17-02-2021:
- Run the CAT12 automatic pipeline for T1 images
- Code re-organization into two main classes: MRTQuant (preprocessing/DTI/DKI) and MRTrack (Tractography related)
- Support for automatic fiber clustering (see below for reference)
- Early support for integration with Python (needed for the point above)
- Support for VTK poly data 4.2 and 5.1 (also needed for the clustering)
- Added a robust option to GRL/mFOD deconvolution
- Initial support for storing the NIFTI Q/S form (to improve interoperability with other tools, not implemented yet)
- Integration with CAT12