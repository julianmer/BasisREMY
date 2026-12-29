# Data formats

BasisREMY reads the header of a scan, not its signal: the acquisition parameters are all it
needs. It opens the file through [MIOX](https://pypi.org/project/pymiox/) and, for what MIOX
does not read, through the readers of [REMY](https://github.com/agudmundson/mrs_in_mrs).

| Vendor | Format | File |
|---|---|---|
| Siemens | TWIX | `.dat` |
| Siemens | RDA | `.rda` |
| Siemens | DICOM | `.ima`, `.dcm` |
| Philips | SPAR / SDAT | `.spar` |
| Philips | DICOM | `.dcm` |
| GE | P-file | `.7` |
| Bruker | method file | `method` |
| Bruker | reconstructed data | `2dseq` |
| any | NIfTI-MRS | `.nii`, `.nii.gz` |

A NIfTI-MRS file is read from its header extension, or from a `.json` file of the same name
next to it.

## What is read

| Value | On the sheet as |
|---|---|
| Echo time | TE |
| Field strength and transmitter frequency | Field strength, Center frequency |
| Number of points and spectral width | Points, Spectral width |
| Nucleus | Nucleus |
| Vendor | Scanner vendor |
| Protocol or sequence name | the **Sequence**, where the name tells it |

Where the header gives the transmitter frequency, the field strength follows from it, so
the two agree.

Some headers also hold values of the sequence's design. BasisREMY takes them where it knows
how they are stored:

| Header | Design values |
|---|---|
| Siemens, the `mgs_svs_ed` family (`svs_edit_mgs_univ`, `smm_svs_herc`) | the editing frequencies, and for MEGA the editing pulse's duration; the names of the RF pulses |
| GE, MEGA-PRESS (psd `gaba`) | the editing frequencies and the editing pulse's duration |
| Bruker method | the mixing time, the gradient system, and each pulse's duration, bandwidth, flip angle, shape name, and waveform where the method stores it |
| Siemens RDA | the mixing time |
| NIfTI-MRS | the mixing time (`MixingTime`) and the editing pulses (`EditPulse`) |

## What no header holds

A value the file does not give stays empty; BasisREMY never fills one in silently. Where a
standard choice exists, such as a symmetric echo split, it is offered as *recommended* and
marked as such. The simulation starts only once nothing is *missing*.

## Sequence and pulse files

Next to the scan, BasisREMY takes a Pulseq `.seq` file, an FSL-MRS sequence `.json`, and RF
pulse files in several formats; see [Sequence designer and pulses](designer.md).
