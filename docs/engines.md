# Engines

BasisREMY does not simulate itself. It hands the scan's parameters to one of six published
simulation engines, or to an experimental seventh, and runs it with its own settings, so its
basis sets match what the engine gives when used directly. Where BasisREMY differs, this page
says so.

--8<-- "build/docs/versions.md"

The experimental one is Jessica Archibald's
[BasisSetSimulation](https://github.com/arcj-hub/BasisSetSimulation): semi-LASER basis sets
with a shaped refocusing pulse, built on FID-A's and Osprey's functions. The GUI lists it as
*Custom*.

The Octave engines run on Octave 11.3, locally or in BasisREMY's Docker image. Each release of
BasisREMY moves to the newest version of every engine.

## What each engine runs

As the GUI offers it (`basisremy.core.sequence_setup.ROUTES`). *ideal*: ideal pulses; *shaped*:
a pulse waveform for at least one role; *own pulses*: MRSCloud's own pulse sets. In the edited
sequences marked *ideal*, the editing pulse is a Gaussian: spant's own, and on FSL-MRS the one
BasisREMY's sequence description writes.

--8<-- "build/docs/routes.md"

A sequence file, such as a design saved by the [sequence designer](designer.md), reaches the
engines in three ways:

- **FSL-MRS** runs the whole file: every pulse, the timing, and the slabs. It takes a Pulseq
  `.seq`, its own sequence description (`.json`), or the example sequence that comes with its
  simulator (STEAM, 11 ms, 7 T).
- **MRSCloud** takes a design for PRESS and sLASER and their MEGA, HERMES, and HERCULES
  variants: the design's refocusing and editing pulses, its timing, and its slab. The
  excitation stays ideal.
- **The other engines** take the design's pulses and timings one by one, through the routes of
  the table above.

In a script, `BasisREMY.load_sequence` reads a Pulseq `.seq` into FID-A's shaped routes
(PRESS, sLASER, STEAM, and MEGA-PRESS).

## Defaults and levels

- **Defaults** are each engine's published ones: its own carrier, spatial grid, linewidth, and
  pulse sampling. FID-A's functions have none of their own, so BasisREMY takes the values of
  FID-A's run script for each sequence; Spinach, which publishes no ready MRS sequences of
  these kinds, takes FID-A's. The GUI marks these as *recommended* and names the source.
- **Levels** are each engine's own. BasisREMY does not scale the engines to one another, so
  basis sets from two engines can differ by a constant factor.
- **Pulses**: where an engine plays a waveform, BasisREMY gives it its own standard pulses (or
  yours) rather than the engine's example files. MRSCloud is the exception: without a
  design, it plays its own pulse sets.

## Where BasisREMY differs

Each of these is kept on purpose; the reason is in the code next to it.

**FID-A**

- Shaped STEAM and pulse-acquire: FID-A's `sim_shapedRF` takes a loaded excitation pulse as
  calibrated for 180°, so a 90° pulse would play at 45°. BasisREMY doubles the pulse's `tw1`.
- Semi-LASER, *Fast (Zhang 2017)*: FID-A's fast spatial method with coherence-order filtering
  in place of the phase cycle; *4-step phase cycle* keeps FID-A's own cycle.
- Fully shaped MEGA-PRESS: `sim_megapress_shaped`'s chain with coherence-order filters in
  place of its phase cycle.
- Semi-LASER does not call FID-A's `sim_semiLASER_shaped`, which ignores its center frequency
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
  Vespa's `zero_mqc` call, which left transverse magnetization of coupled spins.
- The carrier sits at 4.65 ppm; Vespa itself simulates in a frame at 0 ppm.

**MRSCloud**

- HERMES and HERCULES with PRESS run at the scan's TE; MRSCloud's own runner fixes 80 ms.
  With sLASER, the edited sequences keep MRSCloud's fixed 80 ms timing, unless a design
  brings its own.
- sLASER: MRSCloud's GOIA-WURST refocusing files are not part of its public code. Unless you
  give the file, BasisREMY's generated GOIA-WURST stands in (100 points, 4.5 ms, 10 kHz).
- MRSCloud simulates at its own carrier, 3.0 ppm; BasisREMY moves the result to 4.65 ppm.
- *Universal* is the default mode.

**spant**

- spant's signals rotate the other way round; BasisREMY conjugates them so that every
  resonance sits at its own shift.

**Spinach**

- Spinach publishes no ready MRS sequences of these kinds. The sequences are BasisREMY's,
  written with Spinach's functions, on FID-A's spin systems and with FID-A's timings.
- Spinach is written for MATLAB. BasisREMY runs it on Octave with a source patch and a few
  stand-in functions, and with Spinach's start-up checks switched off.

**BasisSetSimulation (Custom)**

- Its pulse loader shows the inversion point it suggests and lets you pick another in a
  dialog. BasisREMY keeps the suggested point, unless **B1max** is set.
- No 0 ppm reference singlet is added to a basis function; BasisSetSimulation's LCModel
  workflow adds one.
