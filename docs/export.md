# Export

**Export basis…** in the Simulate step, or `export()` in a script, writes the basis set in
the format of a fitting program. The
[MRS Basis Set Conversion Toolbox](https://github.com/igweckay/MRS-Basis-Set-Conversion-Toolbox)
writes the files; the installer brings it, and otherwise BasisREMY fetches it the first time
you export.

| Format | In the GUI | In a script | Written as |
|---|---|---|---|
| LCModel | LCModel .basis (single file) | `lcmodel_basis` | one `.basis` file |
| LCModel | LCModel .RAW (one file per metabolite) | `lcmodel_raw` | a folder of `.RAW` files |
| jMRUI | jMRUI .txt (one file per metabolite) | `jmrui_txt` | a folder of `.txt` files |
| FSL-MRS | FSL-MRS .json basis directory | `fsl_json` | a folder of `.json` files |
| Osprey | Osprey .mat (BASIS struct) | `osprey_mat` | one `.mat` file |
| FID-A | FID-A .mat (one file per metabolite) | `fida_mat` | a folder of `.mat` files |
| INSPECTOR | INSPECTOR .mat (single file) | `inspector_mat` | one `.mat` file |
| ProFit | ProFit .mat (single file) | `profit_mat` | one `.mat` file |
| MARSS | MARSS .mat (one file per metabolite) | `marss_mat` | a folder of `.mat` files |
| MRSCloud | MRSCloud .mat (one file per metabolite) | `mrscloud_mat` | a folder of `.mat` files |
| SpinWizard / JET | SpinWizard / JET (folder) | `spinwizard` | a folder of two-column text files |

## Where it goes

The GUI proposes `~/BasisREMY/output/` and a name made of the sequence, the TE, and the
field, such as `PRESS_TE35_3T`; after an export it proposes the folder you used last. It asks
before it overwrites a file, and before it replaces the files an earlier export left in a
folder. Other files in that folder are kept.

## Edited sequences

An edited basis set holds several sub-spectra for each metabolite, such as ON, OFF, and DIFF,
or A to D for HERMES and HERCULES. Each sub-spectrum is written as a basis set of its own,
with its tag at the end of the name: `MEGA-PRESS_TE68_3T_DIFF.basis`, `MEGA-PRESS_TE68_3T_ON.basis`,
and so on. The GUI exports all of them or the one you choose; in a script, that is
`export_subspectra(basis, path, fmt, params, which="All")`.

## The sidecar

Every export comes with a JSON file that records how the basis set was made:

| Field | Holds |
|---|---|
| `tool`, `tool_version`, `git_sha` | BasisREMY, its version, and the commit of a source checkout |
| `timestamp_utc` | when the export was written |
| `export_format`, `output_path` | the format and the file or folder written |
| `metabolites`, `n_points` | the basis functions and their length |
| `parameters` | every parameter the simulation ran with |
| `parameter_descriptions` | what each of them means |
| `pulse_file_sha256` | the checksum of the refocusing pulse file, where one was used |
| `extra` | for an edited sequence, the sub-spectrum |

A single file gets `<name>_sidecar.json` next to it. A folder holds `basis_sidecar.json`
inside, except an FSL-MRS folder, whose sidecar sits next to it as `<folder>_sidecar.json`:
FSL-MRS reads every `.json` in a basis folder as a basis function.

## Other nuclei

The conversion toolbox at the version BasisREMY uses writes 1H basis sets only. A 31P basis
set can be simulated and plotted, and the export says that it is not available yet.
