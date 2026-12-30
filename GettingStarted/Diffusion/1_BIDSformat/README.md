# Organizing DICOM data in a BIDS-like structure

The Brain Imaging Data Structure ([BIDS](https://bids.neuroimaging.io)) makes large studies easy to organize and simplifies the scripting of complex pipelines.

To start, create a root folder for the project with a subfolder `DICOM`. In `DICOM`, copy (or link) the DICOM folders of all subjects, as in this example:

<img src="../../../img/img_bids.png" width="300">

Then run:

```matlab
addpath(path_to_mritoolkit)
MRIToolkitInit

cd(path_to_root_of_project)
NiftiIO_basic.OrganizeDataBIDSLike('DICOM',pwd)
```

This creates:

- `RawNii`, with one subfolder per subject and the images sorted into `anat` (T1, T2, FLAIR) and `dwi` (diffusion) subfolders;
- `derivatives`, for the processing results.

**Requirements:** the DICOM conversion uses [dcm2niix](https://github.com/rordenlab/dcm2niix) (also included in MRIcroGL). Set its location in `MRIToolkitDefineLocalVars.m`:

```matlab
MRIToolkit.dcm2niix = '/path/to/dcm2niix';
```
