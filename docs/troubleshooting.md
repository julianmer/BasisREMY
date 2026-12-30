# Troubleshooting

Start with

```bash
basisremy --check
```

which says what BasisREMY finds on this machine (Python, the GUI, Docker, a local Octave with
the signal package, a local R with spant) and starts nothing.

## Reading a scan

**"Unknown file format"**
:   BasisREMY goes by the file's extension, or by the name `method` or `2dseq` for Bruker
    data. [Data formats](data.md) lists what it reads.

**"No header could be read from …"**
:   The file was opened, but no reader found a header in it. A file from the `example_data/`
    folder of a ZIP download is a Git LFS placeholder, not a scan: take the scan from GitHub
    itself, as the [tutorial](tutorial.md#2-get-the-example-scan) does.

**The Sequence is empty after reading**
:   The protocol name does not tell the sequence. Pick it in **Sequence**: the list marks
    the sequences the chosen engine does not run, and the **Engine** list the engines that
    do not run the chosen sequence.

**TE is empty and BasisREMY asks for a `.seq` file**
:   The scan was acquired with Pulseq, and its header holds placeholders. Give the scan's
    `.seq` file with **Add Pulseq sequence (.seq)** in the Data step.

**Dropping a file does nothing**
:   Drops work in the desktop window. In a browser, click the upload area and browse.

## Before simulating

**Simulate basis set stays blocked**
:   The line next to the button names the inputs that are missing or not a number, or asks
    for at least one metabolite. Missing inputs carry the *missing* mark on the sheet.

**"The scan's nucleus is 31P; … simulates 1H only."**
:   Only spant has 31P spin systems, and it simulates them with Pulse-acquire and Spin Echo.
    Choose spant as the engine.

**"Bfield (…) and Center Freq (…) disagree"**
:   The field strength and the center frequency belong to different fields. Set both to the
    same one; for 1H the frequency is 42.577 MHz per tesla.

**"Tau 1 (…) + Tau 2 (…) must equal TE (…)"**
:   The two echo times of PRESS add up to TE. Empty both for a symmetric split.

**An engine does not offer the sequence**
:   Each engine runs its own set of sequences. The **(i)** next to **Sequence** says what
    the chosen engine runs; [Engines](engines.md) has the table for all of them.

## Simulating

**"Octave Runtime Not Available"**
:   FID-A, Spinach, MRSCloud, and BasisSetSimulation run in Octave. BasisREMY found neither
    a local Octave that loads the signal package nor Docker. The installer brings Octave; with
    the Python package alone, install Octave and its signal package, or start Docker. See
    [Runtimes](install.md#runtimes). FSL-MRS and Vespa need neither.

**An engine fails with the installed Octave, R, or PyGAMMA**
:   Start Docker and switch on **Run in Docker** at the top of the GUI: the engines then run
    in BasisREMY's own Docker images instead of the runtimes installed on this machine.

**"Docker is not running"**
:   **Run in Docker** is on, and no Docker answers. Start Docker, or switch it off.

**"git is required to fetch simulation backends but was not found on PATH."**
:   The code of FID-A, Spinach, MRSCloud, BasisSetSimulation, and the conversion toolbox is
    fetched with git: by the installer, or, with the Python package alone, the first time it
    is used. Install git and try again; `basisremy --fetch-engines` fetches all of it at once.
    This also needs the network once.

**"Failed to fetch …" or "The pinned commit … could not be fetched"**
:   The network was down, or the repository could not be reached. Try again later: BasisREMY
    runs each engine only at the version it pins.

**The first run of an engine takes long**
:   On first use BasisREMY fetches the engine's code, and where a runtime is missing it
    builds a Docker image or, for Vespa, an environment of its own. Later runs start at once.

**"BasisREMY's simulation engines run from its runtime folder …"** (in a script)
:   Call `basisremy.prepare_runtime()` at the start of the script and give file paths as
    absolute paths; see [Python](python.md#the-runtime-folder).

**"Spant worker timed out"**, **"PyGAMMA worker failed"**, or an Octave error
:   The message holds the engine's own output. `BASISREMY_VERBOSE=1` shows more of the Octave
    runtime's messages, and `BASISREMY_OCTAVE_TIMEOUT` raises the time limit of one Octave
    call in Docker.

## Exporting

**"Export of 31P basis sets is not available yet"**
:   The conversion toolbox at the version BasisREMY uses writes 1H basis sets only.

**A folder "already holds … file(s) of an earlier export"**
:   BasisREMY found the sidecar of an earlier export there. **Replace** removes that
    export's files and keeps every other file in the folder.

## Still stuck

Open an issue at [github.com/julianmer/BasisREMY](https://github.com/julianmer/BasisREMY/issues)
with the output of `basisremy --check`, the engine and the sequence, and the message. Please
do not attach scans that are not public.
