# Parameters

Every input of the **Parameters** step, with the explanation behind its **(?)** in the GUI.
The tables are read from the code (`basisremy.core.parameter_registry`), so they say what the
GUI says. A sheet shows only the inputs its engine and sequence use.

*Input* is the label on the sheet and *In a script* the parameter's name in Python, as in
`params["Tau 1"] = 17.5`; see [Python](python.md).

The top of the sheet holds the **Engine**, the **Sequence**, and the **Sequence file**;
[Engines](engines.md) says which engine runs which sequence, and
[Sequence designer and pulses](designer.md) covers the file. The metabolite list on the right
has **Default**, **None**, and **All** above it.

## Timings

When a sequence file is selected, the timings come from it and cannot be edited here.

--8<-- "build/docs/parameters_timings.md"

## Acquisition

--8<-- "build/docs/parameters_acquisition.md"

## Engine settings

What is particular to an engine. *Engines* names the engines whose sheet shows the input.

--8<-- "build/docs/parameters_engine.md"

Three engine options keep the same pulses and sit in this card as a choice:

| Engine | Option | Choices |
|---|---|---|
| MRSCloud | Pulse set | Universal (open, bundled); Vendor's product pulses |
| FID-A, semi-LASER | Coherence selection | Fast (Zhang 2017); 4-step phase cycle |
| FID-A, pulse-acquire | Variant | Plain; ADC delay; Arbitrary phase |

### Advanced

The engines' numerical settings, folded under **Advanced**. With a Pulseq `.seq` file, FSL-MRS
shows **Spatial points** here too.

--8<-- "build/docs/parameters_advanced.md"

## Pulses and slabs

These are not on the sheet. The sequence designer sets the pulse of each role, its duration,
the slabs, and the editing values; a script sets each directly.

--8<-- "build/docs/parameters_pulses.md"
