<div align="center">
  <img src="https://raw.githubusercontent.com/julianmer/BasisREMY/main/basisremy/assets/imgs/basisremy_logo_round.png" alt="BasisREMY Logo" width="120" style="margin-bottom: -10px;"/>
  <h1 style="margin-top: 5px; margin-bottom: 5px;">BasisREMY</h1>
  <p style="margin-top: 0px;"><em>A Unified Framework for Study-Specific Basis Set Generation in MR Spectroscopy</em></p>

  [![PyPI](https://img.shields.io/pypi/v/basisremy.svg)](https://pypi.org/project/basisremy/)
  [![Python](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/)
  [![Tests](https://github.com/julianmer/BasisREMY/actions/workflows/tests.yml/badge.svg)](https://github.com/julianmer/BasisREMY/actions/workflows/tests.yml)
  [![Docs](https://img.shields.io/badge/docs-julianmer.github.io%2FBasisREMY-blue.svg)](https://julianmer.github.io/BasisREMY/)
  [![ISMRM 2026](https://img.shields.io/badge/ISMRM-Abstract%20%2301716-lightgrey.svg)](https://archive.ismrm.org)
</div>

---

A tool for generating study-specific basis sets directly from raw MRS data, integrating real pulse shapes and acquisition parameters. This project is in its early development stages, and contributions, testing, and feedback are highly welcomed!

<div align="center">
  <img src="https://raw.githubusercontent.com/julianmer/BasisREMY/main/basisremy/assets/imgs/basisremy_workflow_v2.png" alt="BasisREMY Workflow" width="750"/>
</div>

---

## Installation

Download this repository, unpack it and double-click `Install BasisREMY.command` (Mac),
`Install BasisREMY.bat` (Windows) or `Install BasisREMY.sh` (Linux). Each installs BasisREMY
with Python, Octave and R into a folder of its own (`~/.basisremy`), without a password or an
administrator, and Docker is not needed. BasisREMY then opens from Applications, the Start
menu and the desktop, or the app menu.

For the Python package alone, BasisREMY needs Python 3.11 or newer:

```bash
pip install basisremy
```

and with [uv](https://docs.astral.sh/uv/), `uvx basisremy` opens the GUI without installing
anything first. Simulating then needs an Octave for FID-A, Spinach, MRSCloud and jbss, and R
for spant, or Docker in their place; FSL-MRS and Vespa need neither. The simulation engines'
own code is fetched on first use, at the version BasisREMY pins.
[Install](https://julianmer.github.io/BasisREMY/install/) has the details, and
`basisremy --check` says what this machine has.


## The GUI

```bash
basisremy
```

Three steps: **Data** (drop a scan, and BasisREMY reads its header), **Parameters** (the
engine, the sequence and every value, each marked by where it comes from: the data file, a
recommended value, you, or missing) and **Simulate** (the basis set, plotted, and exported
in LCModel, jMRUI, FSL-MRS, Osprey, FID-A, INSPECTOR, ProFit, MARSS, MRSCloud or
SpinWizard/JET format).

![The Parameters step for a Big GABA PRESS scan at 3 T](https://raw.githubusercontent.com/julianmer/BasisREMY/main/docs/images/gui/parameters.png)

*The Parameters step for a Big GABA PRESS scan (TE 35 ms, 3 T): the values read from the
file, and the echo split and linewidth BasisREMY recommends.*

![The basis set of that scan, simulated by FSL-MRS](https://raw.githubusercontent.com/julianmer/BasisREMY/main/docs/images/gui/simulate.png)

*The basis set of that scan, simulated by FSL-MRS.*

The wand next to the sequence file opens the sequence designer: the sequence, its timings
and a pulse for each role, saved as a Pulseq `.seq` file that the engines run.

![The sequence designer: PRESS at TE 35 ms with a sinc refocusing pulse](https://raw.githubusercontent.com/julianmer/BasisREMY/main/docs/images/gui/designer.png)

*PRESS at TE 35 ms with BasisREMY's standard sinc refocusing pulse; the chips show the
engines that run it.* See [GUI](https://julianmer.github.io/BasisREMY/gui/).


## Python

```python
import os
import basisremy
from basisremy.core.basisremy import BasisREMY
from basisremy.core.exporters import export

scan = os.path.abspath("S01_PRESS_35_act.SPAR")       # paths first, absolute
basisremy.prepare_runtime()                            # the engines run from here

br = BasisREMY()
br.runREMY(import_fpath=scan)                          # read the header
br.set_backend("FidaIdeal")                            # FID-A with ideal pulses

params = dict(br.backend.mandatory_params)             # what the scan gave
params.update({"Sequence": "PRESS", "Linewidth": 1,
               "Metabolites": ["NAA", "Cr", "PCr", "Glu", "Gln", "Ins", "GABA"]})

basis = br.backend.run_simulation(params)              # {metabolite: complex FID}
export(basis, "./output/PRESS_TE35_3T", "lcmodel_basis", params)
```

[examples/basic_usage.py](https://github.com/julianmer/BasisREMY/blob/main/examples/basic_usage.py)
runs it end to end; see [Python](https://julianmer.github.io/BasisREMY/python/).


## Engines

FID-A, FSL-MRS, spant, Spinach, Vespa, MRSCloud and jbss, each run as its authors published
it, so that a basis set from BasisREMY is the one the engine gives when used on its own.
[Engines](https://julianmer.github.io/BasisREMY/engines/) lists what each runs, the version
BasisREMY pins, and where BasisREMY differs on purpose.

---

## Related References
The project builds upon the methodologies used in existing tools. Some references include:
- [REMY](https://github.com/agudmundson/mrs_in_mrs) and related literature ([nbm.70039](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/nbm.70039))
- [FID-A](https://github.com/CIC-methods/FID-A) and related literature ([mrm.26091](https://doi.org/10.1002/mrm.26091))
- [FSL-MRS](https://github.com/wtclarke/fsl_mrs) and related literature ([mrm.28630](https://doi.org/10.1002/mrm.28630))
- [MRSCloud](https://github.com/shui5/MRSCloud) and related literature ([mrm.29370](https://doi.org/10.1002/mrm.29370))
- [Vespa](https://github.com/vespa-mrs/vespa) and related literature ([mrm.29686](https://doi.org/10.1002/mrm.29686))
- [Spant](https://github.com/martin3141/spant) and related literature ([mrm.28385](https://doi.org/10.1002/mrm.28385))
- [Spinach](https://github.com/IlyaKuprov/Spinach) and related literature ([jmr.2010.11.008](https://doi.org/10.1016/j.jmr.2010.11.008))
- [MRS Basis Set Conversion Toolbox](https://github.com/igweckay/MRS-Basis-Set-Conversion-Toolbox)
- [Custom Basis Set Simulation](https://github.com/arcj-hub/BasisSetSimulation/tree/main)

## Example data

The example scans under `example_data/` come from public datasets and keep the terms of their
sources: the Big GABA files are CC BY-NC 4.0 (non-commercial use, with the citations their source
asks for) and the Pulseq tutorial files are CC0. See [example_data/README.md](https://github.com/julianmer/BasisREMY/blob/main/example_data/README.md).

---

<div align="center">
  <sub>Built with ❤️ for the MRS community</sub>
</div>