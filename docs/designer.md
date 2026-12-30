# Sequence designer and pulses

The wand next to **Sequence file** in the Parameters step opens the sequence designer. It is
the same for every engine: pick the sequence, set its timings, choose a pulse for each role,
and save the design as a Pulseq `.seq` file, which is selected in the sheet straight away.

![The sequence designer: PRESS at TE 35 ms with a sinc refocusing pulse](images/gui/designer.png#only-light)
![The sequence designer: PRESS at TE 35 ms with a sinc refocusing pulse](images/gui/designer-dark.png#only-dark)

## What a design holds

| Part | In the designer |
|---|---|
| Sequence | PRESS, sLASER, STEAM, Spin Echo, LASER, MEGA-PRESS, MEGA-sLASER, MEGA-SPECIAL, HERMES, HERCULES, HERMES (sLASER), and HERCULES (sLASER) |
| TE | the scan's echo time, from the data file or typed |
| Timings | TE1 and TE2 for PRESS and MEGA-PRESS; TE1, TE2, and TE3 for sLASER and MEGA-sLASER; TM for STEAM; HERMES and HERCULES take those of their MEGA layout |
| Pulses | one for each role: excitation, refocusing, and, in an edited sequence, editing |
| Editing | ON and OFF in ppm for the MEGA sequences; the targets of the sub-experiments A to D for HERMES and HERCULES, where two targets make a dual-lobe pulse |
| Voxel | the three sizes in cm, once the excitation or the refocusing pulse is not ideal: left-right, anterior-posterior, and cranio-caudal, selected in PRESS by the excitation, the first, and the second refocusing pulse (sLASER: the excitation and the two refocusing pairs; STEAM: the three excitations) |

The designer opens with a recommended design: ideal excitation and refocusing (the scan's own
pulses where the header stores their waveforms), a shaped editing pulse in an edited sequence,
and a recommended timing where the header does not hold the scan's own: a symmetric split, or,
for MEGA-PRESS, HERMES, and HERCULES, the split of the universal sequences (Saleh et al.,
2019). Values the scan or the sheet gave are kept. Each value carries the same marks as on
the sheet, and hovering a recommended one names its source.

HERMES and HERCULES start from these targets, in MRSCloud's order:

| | A | B | C | D |
|---|---|---|---|---|
| HERMES | 4.56 | 1.90 | 4.56 and 1.90 | 7.50 |
| HERCULES | 4.58 | 4.18 | 4.58 and 1.90 | 4.18 and 1.90 |

## Choosing a pulse

Each role has a list with four kinds of entry:

- **Ideal (instantaneous)**, for excitation and refocusing;
- **Standard: …**, a pulse BasisREMY generates itself (below);
- **Pulse file…**, a waveform of your own;
- **From header: …**, the scan's own pulse, where the header stores its waveform (Bruker).

A pulse that is not ideal has a **Duration [ms]** next to it. The designer plots the pulse
and gives the bandwidth it has at that duration.

### Standard pulses

BasisREMY generates these, so no vendor file is needed. The durations are the ones a pulse
starts with.

| Role | Name | Pulse |
|---|---|---|
| Excitation | `sinc-exc` | sinc, 2 ms |
| | `universal-exc` | BasisREMY's universal excitation pulse, 7.2 ms, 2.25 kHz |
| Refocusing | `sinc-ref` | sinc, 5 ms |
| | `universal-ref` | BasisREMY's universal refocusing pulse, 7.0 ms, 1.34 kHz |
| | `hs4-ref` | adiabatic HS4, 3.5 ms, time-bandwidth product 25 |
| | `hs1-inv` | adiabatic HS1, 5 ms, time-bandwidth product 15 |
| | `goia-wurst` | gradient-modulated GOIA-WURST, 4.5 ms, 10 kHz |
| | `goia-hs` | gradient-modulated GOIA-HS, 4.5 ms, 10 kHz |
| | `foci` | gradient-modulated FOCI, 4.5 ms, 10 kHz |
| Editing | `gauss-edit` | Gaussian, 14 ms, 88 Hz |
| | `gauss-edit-20ms` | Gaussian, 20 ms, 62 Hz |
| | `sincgauss-edit` | sinc-Gaussian, 15 ms, 80 Hz |
| | `sincgauss-edit-20ms` | sinc-Gaussian, 20 ms, 62 Hz |
| | `sincgauss-edit-22ms` | sinc-Gaussian, 22 ms, 55 Hz |

The universal pulses and the sinc-Gaussian editing pulses are BasisREMY's own designs to the
targets Saleh et al. published for the universal edited sequences (2019); they are not the
vendors' waveforms.

In a script, a standard pulse is the value `standard:<name>` of `Path to Pulse` or
`Edit Pulse Path`, for instance `"standard:sinc-ref"`
(`basisremy.core.pulse_library.STANDARD`).

### Pulse files

| Format | Extension |
|---|---|
| Siemens | `.pta` |
| Varian / Agilent | `.RF` |
| FID-A text (amplitude, phase, time step) | `.txt` |
| Bruker JCAMP-DX shapes | `.exc`, `.rfc`, `.inv` |
| MATLAB file with an FID-A RF structure | `.mat` |

**Load file** in the designer takes any of them and asks which role the pulse plays. It also
takes a whole sequence, a Pulseq `.seq` or an FSL-MRS sequence `.json`, and shows it as a
design. The **Sequence file** field of the sheet takes the same files, by a drop, the folder
button, or its list.

## Which engines run it

The engine chips under the timeline answer for the design as it stands: filled, the engine
runs it as designed; ≈, it runs it with differences, which hovering names; gray, it cannot
run it. [Engines](engines.md) has the table behind this.

## Saving

**Save** writes the design as a Pulseq `.seq` file into `~/BasisREMY/sequences/`
(`BASISREMY_SEQUENCES_DIR` names another folder), named after the sequence, the TE, and the
pulses, for instance `PRESS_TE35_sinc-ref.seq`. An earlier design is never overwritten: the
new one gets a number. The saved design is selected in **Sequence file**, the timings on the
sheet then come from it, and a line under the field says how the engine runs it. Saved
designs stay in the list of **Sequence file** for later scans.

## A scan acquired with Pulseq

Such a scan holds placeholders for its TE and its protocol name. In the Data step, **Add
Pulseq sequence (.seq)** takes the scan's own `.seq` file: the echo times, the pulses, and the
slabs then come from the sequence itself. The file names no sequence, so BasisREMY reads it
from the RF pulses: one excitation with two refocusing pulses is PRESS, with four semi-LASER,
three excitations are STEAM, and PRESS with two non-selective inversions is MEGA-PRESS. The
field strength comes from the data file.
