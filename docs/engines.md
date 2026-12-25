# Engines

BasisREMY does not simulate itself. It hands the scan's parameters to one of six published
simulation engines, or to an experimental seventh, and runs it with its own settings, so its
basis sets match what the engine gives when used directly. Where BasisREMY differs, this page
says so.

| Engine | Runs in | Version | Code |
|---|---|---|---|
| [FID-A](https://github.com/CIC-methods/FID-A) | Octave | commit `bc9edd2` (master, 4 Dec 2026) | fetched on first use |
| [Spinach](https://github.com/IlyaKuprov/Spinach) | Octave | commit `d56ab3b` (main, 20 Dec 2026), patched for Octave | fetched on first use |
| [MRSCloud](https://github.com/shui5/MRSCloud) | Octave | commit `5718fec` (main, 18 Aug 2026) | fetched on first use |
| [spant](https://github.com/martin3141/spant) | R | 4.5.0 | installed into R |
| [FSL-MRS](https://git.fmrib.ox.ac.uk/fsl/fsl_mrs) | Python | denmatsim 2.0.0 | in the package |
| [Vespa](https://github.com/vespa-mrs/vespa) | Python (PyGAMMA) | Vespa's spin systems; PyGAMMA from PyPI | in the package; PyGAMMA on first use |
| [BasisSetSimulation](https://github.com/arcj-hub/BasisSetSimulation) (Custom, experimental) | Octave | commit `d3d6288` (main, 11 Dec 2026) | fetched on first use |

The experimental one is Jessica Archibald's
[BasisSetSimulation](https://github.com/arcj-hub/BasisSetSimulation): semi-LASER basis sets
with a shaped refocusing pulse, built on FID-A's and Osprey's functions. The GUI lists it as
*Custom*.

The Octave engines run on Octave 11.3, locally or in BasisREMY's Docker image. Each release of
BasisREMY moves to the newest version of every engine.

## What each engine runs

As the GUI offers it (`basisremy.core.sequence_setup.ROUTES`). *ideal*: ideal pulses; *shaped*:
a pulse waveform for at least one role; *own pulses*: MRSCloud's own pulse sets. In the edited
sequences marked *ideal*, the editing pulse is the engine's own.

| Sequence | FID-A | FSL-MRS | spant | Spinach | Vespa | MRSCloud | Custom |
|---|---|---|---|---|---|---|---|
| PRESS | ideal, shaped | ideal | ideal, shaped | ideal, shaped | ideal, shaped | own pulses |  |
| sLASER | shaped | ideal | ideal | shaped |  | own pulses | shaped |
| STEAM | ideal, shaped | ideal | ideal | ideal | ideal | own pulses (7 T) |  |
| Spin Echo | ideal, shaped |  | ideal | ideal | ideal |  |  |
| LASER | ideal | ideal |  | ideal |  |  |  |
| MEGA-PRESS | shaped | ideal | ideal |  |  | own pulses |  |
| MEGA-sLASER |  | ideal |  |  |  | own pulses |  |
| MEGA-SPECIAL | shaped |  |  |  |  |  |  |
| HERMES |  | ideal |  |  |  | own pulses |  |
| HERCULES |  | ideal |  |  |  | own pulses |  |
| HERMES (sLASER) |  |  |  |  |  | own pulses |  |
| HERCULES (sLASER) |  |  |  |  |  | own pulses |  |
| Pulse-acquire | ideal, shaped |  | ideal |  |  |  |  |
| Spin Echo train | ideal |  |  |  |  |  |  |

Two engines also take a whole sequence file: FID-A a Pulseq `.seq` (PRESS, sLASER, STEAM and
MEGA-PRESS), and FSL-MRS its own sequence description, for any of its sequences. The sequence
designer writes `.seq` files; see [GUI](gui.md#the-sequence-designer).

## Defaults and levels

- **Defaults** are each engine's published ones: its own carrier, spatial grid, linewidth and
  pulse sampling. FID-A's functions have none of their own, so BasisREMY takes the values of
  FID-A's run script for each sequence; Spinach, which publishes no ready MRS sequences of
  these kinds, takes FID-A's. The GUI marks these as *recommended* and names the source.
- **Levels** are each engine's own. BasisREMY does not scale the engines to one another, so
  basis sets from two engines can differ by a constant factor.
- **Pulses**: where an engine plays a waveform, BasisREMY gives it its own standard pulses (or
  yours) rather than the engine's example files.

## Where BasisREMY differs

Each of these is kept on purpose; the reason is in the code next to it.

**FID-A**

- Shaped STEAM and pulse-acquire: FID-A's `sim_shapedRF` takes a loaded excitation pulse as
  calibrated for 180°, so a 90° pulse would play at 45°. BasisREMY doubles the pulse's `tw1`.
- Semi-LASER, *Standard*: FID-A's fast spatial method with coherence-order filtering in place
  of the phase cycle; *Phase cycled* keeps FID-A's own 4-step cycle.
- Fully shaped MEGA-PRESS: `sim_megapress_shaped`'s chain with coherence-order filters in
  place of its phase cycle.
- Semi-LASER does not call FID-A's `sim_semiLASER_shaped`, which ignores its centre frequency
  and flip angle arguments.

**FSL-MRS**

- *Simple* mode runs sequence descriptions BasisREMY writes; FSL-MRS publishes none for them.
- Editing pulses: by default, the coherence order is kept across them (**Edit Filter**: *Keep
  order*); *None* is FSL-MRS's own setting.
- A designed excitation slab is rephased from the pulse's reference point. The generators of
  the WIN basis sets take half the pulse's area, which is the same for their symmetric pulses
  but not for asymmetric ones.

**Vespa**

- Shaped PRESS: the refocusing pulses are flanked by emulated crusher gradients, and each
  pulse's propagator is built step by step, because the one PyGAMMA builds showed no
  dependence on the offset.
- STEAM: the mixing-time spoiler is emulated by averaging over z rotations, in place of
  Vespa's `zero_mqc` call, which left transverse magnetisation of coupled spins.
- The carrier sits at 4.65 ppm; Vespa itself simulates in a frame at 0 ppm.

**MRSCloud**

- HERMES and HERCULES run at the scan's TE; MRSCloud's own runner fixes 80 ms.
- MRSCloud simulates at its own carrier, 3.0 ppm; BasisREMY moves the result to 4.65 ppm.
- *Universal* is the default mode.

**spant**

- spant's signals rotate the other way round; BasisREMY conjugates them so that every
  resonance sits at its own shift.
