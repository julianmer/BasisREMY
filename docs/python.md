# Python

Everything the GUI does can be scripted: read a scan, choose an engine, complete the
parameters, simulate and export. `examples/basic_usage.py` does it end to end:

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
export(basis, "./output/PRESS_TE35_3T", "lcmodel_basis", params)  # in the runtime folder
```

## The runtime folder

The simulation engines run from BasisREMY's runtime folder, where their code is fetched (see
[Install](install.md#what-comes-on-first-use)). `basisremy.prepare_runtime()` makes it the
working directory, as the `basisremy` command does, and returns it: call it first, after
turning your file paths into absolute ones.

## Backends

`br.available_backends` lists every backend; `br.set_backend(name)` picks one and fills its
parameters from what the scan gave. A backend is one way an engine runs a sequence, for
instance:

| Backend | Engine | What it runs |
|---|---|---|
| `FidaIdeal` | FID-A | Spin Echo, PRESS, STEAM and LASER with ideal pulses |
| `FidaPressShaped`, `FidaSemiLaserShaped`, `FidaSteamShaped`, `FidaSpinEchoShaped` | FID-A | the same with pulse waveforms |
| `FidaMegaPressShaped`, `FidaMegaSpecialShaped` | FID-A | edited sequences with an editing waveform |
| `FSL-MRS` | FSL-MRS | PRESS, sLASER, STEAM, LASER and the edited sequences, or a sequence file |
| `Spinach`, `SpinachPressShaped`, `SpinachSemiLaserShaped` | Spinach | ideal and shaped |
| `Vespa` | Vespa | PRESS, shaped PRESS, STEAM and Spin Echo |
| `Spant` | spant | PRESS, shaped PRESS, sLASER, STEAM, Spin Echo, MEGA-PRESS, pulse-acquire |
| `MRSCloud` | MRSCloud | its own sequences and pulse sets |
| `CustomSLaser` | BasisSetSimulation (experimental) | semi-LASER with a refocusing waveform |

[Engines](engines.md) has the full table. `br.backend.mandatory_params` must all be set
before simulating; `br.backend.optional_params` hold the rest with the engine's defaults. A
parameter the scan did not give stays empty: BasisREMY never fills it in silently.

## Export

`export(basis, path, fmt, params)` writes one of `basisremy.core.exporters.SUPPORTED_FORMATS`:

```
lcmodel_basis  lcmodel_raw  jmrui_txt  fsl_json  osprey_mat  fida_mat
inspector_mat  profit_mat   marss_mat  mrscloud_mat  spinwizard
```

and a `_sidecar.json` with the parameters and provenance next to it.
