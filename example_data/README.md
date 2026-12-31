# Example data

The files in this folder are **not** part of the BasisREMY code and its terms. They come from
public datasets and keep the terms of their sources, given below. They are not part of the
`basisremy` package on PyPI.

## Big GABA (`BigGABA_G1P_S01/`, `BigGABA_P1P_S01/`, `BigGABA_S1P_S01/`)

Short-TE PRESS scans (TE 35 ms) of one subject (S01) at a GE, a Philips and a Siemens site of the
Big GABA multi-site study: unchanged copies of the files of subject S01 in the PRESS releases
`G1_P`, `P1_P` and `S1_P` of the Big GABA repository on NITRC (de-identified by the Big GABA
authors), https://www.nitrc.org/projects/biggaba/

The GE and Siemens files are large and stored with Git LFS, so a ZIP download of BasisREMY
leaves their folders out: take them from GitHub (open the file, then **Download**) or run
`git lfs pull` in a clone. The Philips files are in every download.

License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0),
https://creativecommons.org/licenses/by-nc/4.0/ . The data may be shared and adapted for
non-commercial purposes with attribution.

If you use these data, the Big GABA repository asks you to cite

- Mikkelsen M et al. Big GABA: Edited MR spectroscopy at 24 research sites. NeuroImage
  2017;159:32-45. doi: 10.1016/j.neuroimage.2017.07.021
- Mikkelsen M et al. Big GABA II: Water-referenced edited MR spectroscopy at 25 research sites.
  NeuroImage 2019;191:537-548. doi: 10.1016/j.neuroimage.2019.02.059
- Povazan M et al. Comparison of multivendor single-voxel MR spectroscopy data acquired in healthy
  brain at 26 sites. Radiology 2020;295:171-180. doi: 10.1148/radiol.2020191037

and to acknowledge NIH grant R01 EB016089, which allowed the data to be made available.

## Pulseq tutorial (`pulseq_tutorial/`)

A PRESS sequence file and the Siemens raw data of the same phantom scan from the Pulseq tutorials
(https://github.com/pulseq/tutorials), released under CC0 1.0. See `pulseq_tutorial/README.md`.
