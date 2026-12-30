# GUI

```bash
basisremy
```

The GUI opens in a window of its own (pywebview), or in the browser with `--browser`. It walks
through three steps, shown as a stepper at the top: **Data**, **Parameters**, and **Simulate**.
A finished step can be clicked to go back to it. The light or dark theme follows the system,
and the toggle in the top-right corner changes it. **Run in Docker**, next to it, runs the
engines in Docker instead of the installed Octave, R, and PyGAMMA; it needs Docker running
and says so when it is not. FSL-MRS always runs in Python.

![BasisREMY's workflow](https://raw.githubusercontent.com/julianmer/BasisREMY/main/basisremy/assets/imgs/basisremy_workflow_v2.png)

## Data

Drop a scan onto the upload area, or click it to browse. **Continue** reads the file and fills
in the acquisition parameters; **Skip** leaves them to you. BasisREMY reads the headers
through [MIOX](https://pypi.org/project/pymiox/) and REMY: Philips SPAR, Siemens TWIX and RDA,
DICOM, GE P-files, Bruker method and 2dseq, and NIfTI-MRS ([Data formats](data.md)). Unless
you chose an engine, it picks the fastest one that runs the scan's sequence.

![The Data step before a scan is chosen](images/gui/data.png#only-light)
![The Data step before a scan is chosen](images/gui/data-dark.png#only-dark)

A scan acquired with Pulseq holds placeholders for its TE and its protocol name, so BasisREMY
leaves both empty and asks for the scan's `.seq` file. **Add Pulseq sequence (.seq)** takes
it: the timing, the pulses, and the slabs then come from the sequence itself.

## Parameters

One layout for every engine: the **Engine** and the **Sequence**, optionally a **Sequence
file** (a pulse file, or a whole sequence), then the timings, the acquisition values, and the
metabolites. Each value is marked by where it comes from:

| Mark | Meaning |
|---|---|
| from the data file | read from the scan |
| recommended / default | a design value no header holds (the echo split, for instance) or the engine's own default; hovering names the source |
| set by you | changed by hand |
| missing | not in the file and with no default: **Simulate basis set** stays blocked until it is filled |

![The Parameters step for a Big GABA PRESS scan at 3 T, on FSL-MRS](images/gui/parameters.png#only-light)
![The Parameters step for a Big GABA PRESS scan at 3 T, on FSL-MRS](images/gui/parameters-dark.png#only-dark)

*The Parameters step for a Big GABA PRESS scan (TE 35 ms, 3 T): the engine BasisREMY picked,
the values read from the file, and the echo split and linewidth it recommends.*

Every input has a **(?)** that explains it; [Parameters](parameters.md) lists them all. The
**Engine settings** card holds what is particular to an engine, its numerical settings folded
under **Advanced**. An engine that
cannot run the chosen sequence says why, and which engines can; see [Engines](engines.md).

## Simulate

A progress bar follows the simulation, then an interactive plot shows the spectra.

![The basis set of that scan, simulated by FSL-MRS](images/gui/simulate.png#only-light)
![The basis set of that scan, simulated by FSL-MRS](images/gui/simulate-dark.png#only-dark)

*The basis set of that scan, simulated by FSL-MRS; each metabolite can be shown or hidden.*

**Export basis…** writes the basis set, by default into `~/BasisREMY/output/`, in one of:

| Format | Written as |
|---|---|
| LCModel | one `.basis` file, or a folder of `.RAW` files |
| jMRUI | a folder of `.txt` files |
| FSL-MRS | a folder of `.json` files |
| Osprey | one `.mat` file |
| FID-A | a folder of `.mat` files |
| INSPECTOR | one `.mat` file |
| ProFit | one `.mat` file |
| MARSS | a folder of `.mat` files |
| MRSCloud | a folder of `.mat` files |
| SpinWizard / JET | a folder of two-column text files |

The [MRS Basis Set Conversion Toolbox](https://github.com/igweckay/MRS-Basis-Set-Conversion-Toolbox)
writes the formats. A sidecar JSON file with the parameters the basis set was simulated with
goes with every export; see [Export](export.md).

## The sequence designer

The wand next to **Sequence file** opens the designer: the sequence, its timings, and a pulse
for each role (excitation, refocusing, editing), each ideal, a standard shape, or a pulse file
in any format, or the scan's own pulse where the header stores it. The timeline shows the
design, which is saved as a Pulseq `.seq` file into `~/BasisREMY/sequences/` and selected
straight away. The engine chips say which engines run the design as it is, which with
differences, and which not at all. [Sequence designer and pulses](designer.md) has the
details.

![The sequence designer: PRESS at TE 35 ms with a sinc refocusing pulse](images/gui/designer.png#only-light)
![The sequence designer: PRESS at TE 35 ms with a sinc refocusing pulse](images/gui/designer-dark.png#only-dark)

*PRESS at TE 35 ms with ideal excitation and BasisREMY's standard sinc refocusing pulse; the
chips show the engines that run it.*
