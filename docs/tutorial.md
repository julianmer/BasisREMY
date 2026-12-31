# Your first basis set

From a scan to a basis set a fitting program reads, with one of BasisREMY's example scans: a
PRESS acquisition at TE 35 ms and 3 T from the Big GABA study.

## 1. Install

Run the installer for your system ([Install](install.md)) and open BasisREMY.

## 2. Get the example scan

The Philips example is in the folder you downloaded for the installer, under
`example_data/BigGABA_P1P_S01/`. Without that folder, download its two files into one folder:

- [S01_PRESS_35_act.SPAR](https://github.com/julianmer/BasisREMY/raw/main/example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SPAR)
- [S01_PRESS_35_act.SDAT](https://github.com/julianmer/BasisREMY/raw/main/example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SDAT)

!!! note
    The Big GABA files are CC BY-NC 4.0; `example_data/README.md` has their terms and the
    citations their source asks for. The larger GE and Siemens examples are not in a ZIP
    download; that file says where to get them.

## 3. Read the scan

In the **Data** step, click the upload area and pick `S01_PRESS_35_act.SPAR` (in the desktop
window, you can also drop it there). **Continue** reads the header and opens the
**Parameters** step.

![The Data step before a scan is chosen](images/gui/data.png#only-light)
![The Data step before a scan is chosen](images/gui/data-dark.png#only-dark)

## 4. Check the parameters

BasisREMY picked the engine and the sequence, and filled in what the file holds. The marks
say where each value comes from:

- TE, the field strength, the number of points, and the spectral width come *from the data
  file*;
- the echo split (TE1 and TE2) and the linewidth are *recommended*, because no header holds
  them; hover one to see its source;
- a value marked *missing* must be filled in before the simulation can start.

![The Parameters step for this scan](images/gui/parameters.png#only-light)
![The Parameters step for this scan](images/gui/parameters-dark.png#only-dark)

Tick the metabolites your fit model uses in the list on the right, then click **Simulate
basis set**.

## 5. Export

When the simulation is done, the plot shows every basis spectrum. **Export basis…** asks for
the format and the place: by default `~/BasisREMY/output/`, with a name made of the sequence,
the TE, and the field, here `PRESS_TE35_3T`. [Export](export.md) lists the formats.

## 6. Fit

Give the exported basis set to your fitting program:

=== "LCModel"

    Export as **LCModel .basis (single file)** and name the file in the control file:

    ```
    filbas='/home/me/BasisREMY/output/PRESS_TE35_3T.basis'
    ```

=== "FSL-MRS"

    Export as **FSL-MRS .json basis directory** and pass the folder to `fsl_mrs`:

    ```bash
    fsl_mrs --data metab.nii.gz --basis ~/BasisREMY/output/PRESS_TE35_3T --output fit
    ```

=== "Osprey"

    Export as **Osprey .mat (BASIS struct)** and name the file in the job file:

    ```matlab
    opts.fit.basisSetFile = '/home/me/BasisREMY/output/PRESS_TE35_3T.mat';
    ```

## Next

- Another engine or sequence: [Engines](engines.md).
- The scan's real pulses in place of ideal ones: [Sequence designer and pulses](designer.md).
- The same from a script: [Python](python.md).
