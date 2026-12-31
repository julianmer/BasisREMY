####################################################################################################
#                                       parameter_registry.py                                      #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Purpose: Centralized registry mapping every parameter name used in any backend to a              #
#          human-readable description, units, typical range, and aliases. Used by:                 #
#            - gui/help_widget.py to populate "?" tooltips next to every parameter                 #
#            - core/exporters.py to write reproducibility sidecars                                 #
#                                                                                                  #
# TODO: Check and improve the descriptions for all parameters.                                     #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any


# Sentinel marking parameters that still need a human-written description
TODO = "TODO_PLACEHOLDER"


@dataclass
class ParamInfo:
    label: str                      # short display name
    description: str                # tooltip body
    units: str = ""                 # e.g. "Hz", "ms", "T", "ppm"
    typical: str = ""               # e.g. "1024 - 8192", "30 - 288 ms"
    aliases: tuple = field(default_factory=tuple)
    widget_hint: str = "entry"      # one of {"entry", "combobox", "checkbox", "file", "directory", "metabolites"}


# ---- Registry ---------------------------------------------------------------
# Keyed by canonical parameter name (matches keys in backends' mandatory_params /
# optional_params / dropdown / file_selection). Pre-filled with descriptions
# for parameters whose meaning is unambiguous from the MRS literature; ambiguous
# / backend-specific ones use TODO_PLACEHOLDER and should be filled by the user.

REGISTRY: dict[str, ParamInfo] = {
    # --- Acquisition ---------------------------------------------------------
    "Bandwidth": ParamInfo(
        label="Bandwidth",
        description="Spectral width of the acquisition: its sampling rate.",
        units="Hz",
        typical="2000 - 6000 Hz",
        aliases=("SpectralWidth", "sw", "Rx_SW"),
    ),
    "Samples": ParamInfo(
        label="Samples",
        description="Number of points in the FID.",
        units="points",
        typical="1024 - 8192",
        aliases=("NumberOfDatapoints", "n", "Rx_Points", "Npts"),
    ),
    "Bfield": ParamInfo(
        label="B0 field strength",
        description="Field strength of the scanner.",
        units="T",
        typical="1.5 / 3 / 7 T",
        aliases=("B0",),
    ),
    "Center Freq": ParamInfo(
        label="Center frequency",
        description=(
            "Spectrometer frequency of the scan. For 1H, about 42.577 MHz per "
            "tesla."
        ),
        units="MHz",
        typical="63 / 127 / 297 MHz",
        aliases=("centreFreq", "SpectrometerFrequency", "lFrequency", "MRFrequency"),
    ),
    "Sim Centre (ppm)": ParamInfo(
        label="Simulation center (ppm)",
        description="Chemical shift the shaped pulses are centered on.",
        units="ppm",
        typical="2.0 - 3.0 ppm",
    ),
    "Nucleus": ParamInfo(
        label="Nucleus",
        description=(
            "Observed nucleus. Every engine simulates 1H; spant also 31P, with "
            "Pulse-acquire and Spin Echo."
        ),
        typical="1H",
    ),
    "Linewidth": ParamInfo(
        label="Linewidth",
        description=(
            "Width of the simulated lines (FWHM). On spant, 'per molecule' gives "
            "each molecule its own width, as spant has it."
        ),
        units="Hz",
        typical="1 - 5 Hz",
        aliases=("Rx_LW", "lb", "fwhm"),
    ),

    # --- Sequence timing -----------------------------------------------------
    "TE": ParamInfo(
        label="Echo time (TE)",
        description="Echo time: from the excitation to the echo.",
        units="ms",
        typical="20 - 288 ms",
    ),
    "TE2": ParamInfo(
        label="Second echo time (PRESS)",
        description=(
            "Time from the first to the second PRESS echo. TE = TE1 + TE2. 0 or "
            "blank: TE/2 for each echo."
        ),
        units="ms",
        typical="0 (symmetric) or the vendor's TE2",
    ),
    "sLASER TE1": ParamInfo(
        label="sLASER TE1",
        description=(
            "First echo time of semi-LASER, over the first refocusing pair. TE = "
            "TE1 + TE2 + TE3."
        ),
        units="ms",
        typical="TE/4 (symmetric) or spant's 8/28 TE",
    ),
    "sLASER TE2": ParamInfo(
        label="sLASER TE2",
        description=(
            "Second echo time of semi-LASER, between the two refocusing pairs. TE "
            "= TE1 + TE2 + TE3."
        ),
        units="ms",
        typical="TE/2 (symmetric) or spant's 11/28 TE",
    ),
    "sLASER TE3": ParamInfo(
        label="sLASER TE3",
        description=(
            "Third echo time of semi-LASER, over the second refocusing pair. TE = "
            "TE1 + TE2 + TE3."
        ),
        units="ms",
        typical="TE/4 (symmetric) or spant's 9/28 TE",
    ),
    "TM": ParamInfo(
        label="Mixing time (TM)",
        description="STEAM mixing time, between the second and the third 90° pulse.",
        units="ms",
        typical="10 - 50 ms",
    ),
    "Edit Bandwidth (ppm)": ParamInfo(
        label="Edit bandwidth",
        description=(
            "Inversion band of the ideal editing pulse: spins within "
            "± bandwidth/2 of 'Edit On' are fully inverted, spins outside are "
            "untouched. Approximates the finite bandwidth of a real editing "
            "pulse. 0.5 ppm reproduces FID-A's own GABA example (only the 1.89 ppm "
            "spins flipped)."
        ),
        units="ppm",
        typical="0.5 - 1.0 ppm",
    ),
    "TR": ParamInfo(
        label="Repetition time (TR)",
        description="Time between successive excitations. Affects T1-weighting; not used for basis simulation directly.",
        units="ms",
        typical="1500 - 4000 ms",
    ),
    "Tau 1": ParamInfo(
        label="Tau 1",
        description=(
            "Time from the excitation to the first PRESS echo. TE = TE1 + TE2. "
            "Custom uses it only for its reference run."
        ),
        units="ms",
        typical="TE/2 (e.g. 17.5 ms at TE 35 ms)",
    ),
    "Tau 2": ParamInfo(
        label="Tau 2",
        description=(
            "Time from the first to the second PRESS echo. TE = TE1 + TE2. Custom "
            "uses it only for its reference run."
        ),
        units="ms",
        typical="TE/2 (e.g. 17.5 ms at TE 35 ms)",
    ),

    "Tau": ParamInfo(
        label="Echo time per echo",
        description="Echo time of each echo in the spin echo train.",
        units="ms",
        typical="10 - 40 ms",
    ),
    "Nechoes": ParamInfo(
        label="Number of echoes",
        description="Number of echoes in the spin echo train.",
        typical="2 - 10",
    ),
    "Delay": ParamInfo(
        label="ADC onset delay",
        description="Time between the excitation pulse and the start of the acquisition.",
        units="ms",
        typical="0 - 1 ms",
    ),
    "Pulse Phase": ParamInfo(
        label="Excitation pulse phase",
        description="Phase of the excitation pulse: 0 is x, 90 is y.",
        units="deg",
        typical="0 - 360",
    ),
    # --- Sequence / mode -----------------------------------------------------
    "Sequence": ParamInfo(
        label="Sequence",
        description=(
            "Localization sequence used for acquisition. Each backend exposes a "
            "different sub-set (PRESS, STEAM, sLASER, LASER, MEGA-PRESS, HERMES, "
            "HERCULES, …)."
        ),
        widget_hint="combobox",
    ),
    "System": ParamInfo(
        label="Vendor / system",
        description="Scanner manufacturer. Some engines choose their pulse files by it.",
        widget_hint="combobox",
    ),
    "Edit Bandwidth (Hz)": ParamInfo(
        label="Editing pulse bandwidth",
        description="Bandwidth of spant's Gaussian editing pulse.",
        units="Hz",
        typical="80 - 140 Hz",
    ),
    "STEAM Variant": ParamInfo(
        label="STEAM simulation variant",
        description=(
            "How spant treats the mixing time of STEAM: its standard sequence, a "
            "coherence filter, or z-rotations (Young)."
        ),
        widget_hint="combobox",
    ),
    "Edit Frequency": ParamInfo(
        label="Editing frequency",
        description=(
            "Chemical-shift offset (ppm) of the editing pulse for J-difference "
            "edited MRS (e.g. 1.9 ppm targets GABA, 4.56 ppm targets GSH)."
        ),
        units="ppm",
        typical="1.9 (GABA), 4.56 (GSH)",
    ),

    # --- Pulse / RF ---------------------------------------------------------
    "B1max": ParamInfo(
        label="B1 max",
        description=(
            "Peak B1 of the refocusing pulse. 'suggested point' is the one "
            "BasisSetSimulation suggests."
        ),
        units="µT",
        typical="suggested point",
    ),
    "Flip Angle": ParamInfo(
        label="Flip angle",
        description="Flip angle of the shaped pulse.",
        units="degrees",
        typical="180°",
        aliases=("ExcitationFlipAngle",),
    ),
    "RefTp": ParamInfo(
        label="Refocusing pulse duration",
        description="How long the pulse is played.",
        units="ms",
        typical="3 - 6 ms",
    ),
    "Path to Pulse": ParamInfo(
        label="Path to pulse waveform",
        description=(
            "File of the pulse shape, or a standard pulse written as "
            "'standard:<name>'."
        ),
        widget_hint="file",
    ),
    "Edit Pulse Path": ParamInfo(
        label="Editing pulse waveform",
        description=(
            "File of the editing pulse shape, or a standard pulse written as "
            "'standard:<name>'."
        ),
        widget_hint="file",
    ),
    "Vendor Pulse File": ParamInfo(
        label="Vendor pulse file",
        description=(
            "Vendor-confidential RF waveform that MRSCloud needs but does not "
            "ship in its public repo. Only required when a non-Universal_* "
            "vendor is selected."
        ),
        widget_hint="file",
    ),

    # --- Voxel geometry -----------------------------------------------------
    "thkX": ParamInfo(
        label="Slice thickness X",
        description="Thickness of the slab selected along x.",
        units="cm",
        typical="1.5 - 3 cm",
    ),
    "thkY": ParamInfo(
        label="Slice thickness Y",
        description="Thickness of the slab selected along y.",
        units="cm",
        typical="1.5 - 3 cm",
    ),
    "fovX": ParamInfo(
        label="FOV X",
        description="Width of the simulation grid along x. Keep it larger than the slab.",
        units="cm",
        typical="1.5 - 2.4 x the slab",
    ),
    "fovY": ParamInfo(
        label="FOV Y",
        description="Width of the simulation grid along y. Keep it larger than the slab.",
        units="cm",
        typical="1.5 - 2.4 x the slab",
    ),
    "nX": ParamInfo(
        label="Spatial points X",
        description="Number of grid points along x. More is more accurate and slower.",
        typical="8 - 64",
    ),
    "nY": ParamInfo(
        label="Spatial points Y",
        description="Number of grid points along y. More is more accurate and slower.",
        typical="8 - 64",
    ),

    # --- Output / I-O -------------------------------------------------------
    "Output Path": ParamInfo(
        label="Output directory",
        description="Folder where basis files, sequence JSON, and the reproducibility sidecar will be written.",
        widget_hint="directory",
    ),
    "Output Format": ParamInfo(
        label="Output format",
        description=(
            "File format for the generated basis. "
            "LCModel `.basis` and `.RAW`, jMRUI `.txt`, FSL-MRS `.json`/`.basis` "
            "directory, and Osprey `.mat` are supported via the unified Exporter."
        ),
        widget_hint="combobox",
    ),
    "Basis Name": ParamInfo(
        label="Basis name",
        description="File name for the basis set, without extension.",
    ),
    "Add Ref.": ParamInfo(
        label="Add reference peak",
        description=(
            "If 'Yes', a 0-ppm reference singlet (e.g. TMS / DSS surrogate) is "
            "added to the basis. Useful for LCModel referencing."
        ),
        widget_hint="combobox",
    ),
    "Add Reference": ParamInfo(
        label="Add reference peak",
        description="Same as 'Add Ref.' — adds a 0-ppm reference singlet to the basis (FSL-MRS backend naming).",
        widget_hint="checkbox",
    ),
    "Make .raw": ParamInfo(
        label="Write LCModel .RAW per metabolite",
        description=(
            "Write one LCModel-compatible `.RAW` file per metabolite into the output "
            "directory (in addition to whatever the selected Output Format produces). "
            "Currently required by some FID-A scripts to run."
        ),
        widget_hint="combobox",
    ),
    "Template File": ParamInfo(
        label="Template sequence file",
        description=(
            "Pre-bundled FSL-MRS sequence JSON containing real RF pulse shapes "
            "for a specific scanner / TE. Accurate only if your acquisition "
            "parameters match the template's B0 and TE."
        ),
        widget_hint="combobox",
    ),
    "Custom Sequence": ParamInfo(
        label="Custom sequence JSON",
        description="Path to a user-supplied FSL-MRS sequence JSON (real pulses, custom timings).",
        widget_hint="file",
    ),
    "Parallel": ParamInfo(
        label="Parallel processing",
        description="Use multi-process parallelism when simulating metabolites (Python-only backends).",
        widget_hint="checkbox",
    ),
    "Metabolites": ParamInfo(
        label="Metabolites",
        description="Subset of spin-system files to include in the generated basis. At least one must be selected.",
        widget_hint="metabolites",
    ),

    # --- MRSCloud-specific --------------------------------------------------
    "Localization": ParamInfo(
        label="Localization",
        description=(
            "Voxel localization scheme used by MRSCloud. PRESS uses two refocusing "
            "pulses, sLASER uses adiabatic AFP refocusing, STEAM_7T is the 7-T "
            "STEAM variant bundled with MRSCloud."
        ),
        typical="PRESS / sLASER / STEAM_7T",
        widget_hint="combobox",
    ),
    "Spatial Points": ParamInfo(
        label="Spatial points",
        description=(
            "Number of grid points in each direction. More is more accurate and "
            "slower."
        ),
        typical="MRSCloud 41 / 101, FSL-MRS 40",
        widget_hint="entry",
    ),
    # --- Engines' numerical settings (Advanced) -----------------------------
    "Pulse Step": ParamInfo(
        label="Pulse sampling",
        description=(
            "Time step spant plays the refocusing pulse at. Smaller is more "
            "accurate and slower."
        ),
        units="µs",
        typical="1 - 100 µs",
        widget_hint="entry",
    ),
    "Carrier Positions": ParamInfo(
        label="Carrier positions",
        description=(
            "Number of carrier offsets spant averages each refocusing pulse over. "
            "More is more accurate and slower."
        ),
        units="points",
        typical="10 - 40",
        widget_hint="entry",
    ),
    "Points per Pulse": ParamInfo(
        label="Points per pulse",
        description=(
            "Number of points each pulse is reduced to before it is played. 'all' "
            "plays every sample; fewer run faster."
        ),
        units="",       # 'all' or a number: not checked as numeric
        typical="100 - 7000, or all",
        widget_hint="entry",
    ),
    "Lineshape": ParamInfo(
        label="Lineshape",
        description=(
            "Shape of the simulated lines on Vespa: Gaussian (Vespa's default), "
            "Lorentzian, or None."
        ),
        widget_hint="combobox",
    ),
    "Edit Filter": ParamInfo(
        label="Filter after editing pulses",
        description=(
            "Coherence filter after each editing pulse on FSL-MRS. 'Keep order' "
            "acts like the scanner's crusher gradients; 'None' is FSL-MRS's own "
            "setting."
        ),
        widget_hint="combobox",
    ),
    "Edit On": ParamInfo(
        label="Edit-ON frequency",
        description=(
            "Frequency of the editing pulse in the ON sub-spectrum, for instance "
            "1.9 ppm for GABA."
        ),
        units="ppm",
        typical="1.9 - 4.56 ppm",
        widget_hint="entry",
    ),
    "Edit Off": ParamInfo(
        label="Edit-OFF frequency",
        description=(
            "Frequency of the editing pulse in the OFF sub-spectrum, for instance "
            "7.5 ppm."
        ),
        units="ppm",
        typical="7.5 ppm",
        widget_hint="entry",
    ),
    "Edit Tp": ParamInfo(
        label="Editing pulse duration",
        description=(
            "How long the editing pulse is played. Without a design, MRSCloud's "
            "HERMES and HERCULES use 20 ms."
        ),
        units="ms",
        typical="14 ms (MEGA at TE 68)  ·  20 ms (HERCULES)",
        widget_hint="entry",
    ),

    # --- Misc REMY-extracted ------------------------------------------------
    "Model": ParamInfo(label="Scanner model", description="Scanner model string (REMY)."),
    "SoftwareVersion": ParamInfo(label="Software version", description="Scanner software version (REMY)."),
    "BodyPart": ParamInfo(label="Body part", description="Anatomy scanned (REMY)."),
    "VOI": ParamInfo(label="VOI", description="Volume-of-interest descriptor (REMY)."),
    "AnteriorPosteriorSize": ParamInfo(label="A-P voxel size", description="Voxel size in the anterior-posterior direction.", units="mm"),
    "LeftRightSize": ParamInfo(label="L-R voxel size", description="Voxel size in the left-right direction.", units="mm"),
    "CranioCaudalSize": ParamInfo(label="C-C voxel size", description="Voxel size in the cranio-caudal direction.", units="mm"),
    "NumberOfAverages": ParamInfo(label="Averages", description="Number of acquisitions averaged."),
    "WaterSuppression": ParamInfo(label="Water suppression", description="Water-suppression scheme reported by the scanner (REMY)."),
}


# ----------- helpers ---------------------------------------------------------

def get(param: str) -> ParamInfo:
    """Return the registry entry for `param`, or a TODO placeholder if missing."""
    if param in REGISTRY:
        return REGISTRY[param]
    return ParamInfo(
        label=param,
        description=TODO + f" (no registry entry for '{param}' — please add one in core/parameter_registry.py).",
    )


# ----------- metabolite display names ---------------------------------------
# Full names for the abbreviations the backends use. Display-only — the keys
# passed to the simulation engines stay each library's own convention.
METABOLITE_NAMES: dict[str, str] = {
    "AcAc": "Acetoacetate",
    "AcO": "Acetate",
    "Ace": "Acetate",
    "Acn": "Acetone",
    "Ala": "Alanine",
    "Asc": "Ascorbate (vitamin C)",
    "Asp": "Aspartate",
    "Bet": "Betaine",
    "Ch": "Choline",
    "Cit": "Citrate",
    "Cr": "Creatine",
    "Cystat": "Cystathionine",
    "EA": "Ethanolamine",
    "EtOH": "Ethanol",
    "GABA": "γ-Aminobutyric acid",
    "GABA_gov": "γ-Aminobutyric acid (Govindaraju values)",
    "GABA_govind": "γ-Aminobutyric acid (Govindaraju values)",
    "GPC": "Glycerophosphocholine",
    "GSH": "Glutathione",
    "GSH_v2": "Glutathione (alternative spin system)",
    "Glc": "Glucose",
    "Gln": "Glutamine",
    "Glu": "Glutamate",
    "Gly": "Glycine",
    "Gua": "Guanidinoacetate",
    "H2O": "Water",
    "HCar": "Homocarnosine",
    "Hypotau": "Hypotaurine",
    "Ins": "myo-Inositol",
    "Lac": "Lactate",
    "Lip": "Lipids",
    "Lip09": "Lipid (0.9 ppm)",
    "Lip13a": "Lipid (1.3 ppm, a)",
    "Lip13b": "Lipid (1.3 ppm, b)",
    "Lip20": "Lipid (2.0 ppm)",
    "Lys": "Lysine",
    "MSM": "Methylsulfonylmethane",
    "NAA": "N-Acetylaspartate",
    "NAAG": "N-Acetylaspartylglutamate",
    "PCh": "Phosphocholine",
    "PCr": "Phosphocreatine",
    "PE": "Phosphorylethanolamine",
    "Phenyl": "Phenylalanine",
    "Pyr": "Pyruvate",
    "Pyruv": "Pyruvate",
    "Ref0ppm": "Reference singlet at 0 ppm",
    "Scyllo": "scyllo-Inositol",
    "Ser": "Serine",
    "Suc": "Succinate",
    "Tau": "Taurine",
    "Tau_govind": "Taurine (Govindaraju values)",
    "Thr": "Threonine",
    "Tryp": "Tryptophan",
    "Tyros": "Tyrosine",
    "Val": "Valine",
    "bHB": "β-Hydroxybutyrate",
    "bHG": "2-Hydroxyglutarate",
    "hTau": "Hypotaurine",
    "iLe": "Isoleucine",
    "mI": "myo-Inositol",
    "sI": "scyllo-Inositol",
    # spant names (get_mol_names) that differ from the other libraries
    "sins": "scyllo-Inositol",
    "peth": "Phosphorylethanolamine",
    "2hg": "2-Hydroxyglutarate",
    "a_glc": "α-Glucose",
    "b_glc": "β-Glucose",
    "mm09": "Macromolecule (0.9 ppm)",
    "mm12": "Macromolecule (1.2 ppm)",
    "mm14": "Macromolecule (1.4 ppm)",
    "mm17": "Macromolecule (1.7 ppm)",
    "mm20": "Macromolecule (2.0 ppm)",
    "mm_3t": "Macromolecule signal at 3 T",
    "cho": "Choline",
    "glyc": "Glycerol",
    "naa2": "N-Acetylaspartate (with the 7.82 ppm resonance)",
    "naa_rt": "N-Acetylaspartate (room-temperature phantom values)",
    "gaba_rt": "γ-Aminobutyric acid (room-temperature phantom values)",
    "gaba_jn": "γ-Aminobutyric acid (Near et al. 2013 values)",
    "glu_rt": "Glutamate (room-temperature phantom values)",
    "lac_rt": "Lactate (room-temperature phantom values)",
    "ins_rt": "myo-Inositol (room-temperature phantom values)",
    "cr_ch2_rt": "Creatine CH2 group",
    "cr_ch3_rt": "Creatine CH3 group",
    "naag_ch3": "N-Acetylaspartylglutamate (acetyl group only)",
    "m_cr_ch2": "Inverted creatine CH2 group",
    # spant's 31P molecules, with spant's own full names
    "atp_31p": "Adenosine triphosphate (31P)",
    "gpc_31p": "Glycerophosphocholine (31P)",
    "gpe_31p": "Glycerol phosphorylethanolamine (31P)",
    "nadh_31p": "Nicotinamide adenine dinucleotide, reduced (31P)",
    "nadp_31p": "Nicotinamide adenine dinucleotide, oxidized (31P)",
    "pch_31p": "Phosphorylcholine (31P)",
    "pcr_31p": "Phosphocreatine (31P)",
    "pe_31p": "Phosphorylethanolamine (31P)",
    "pi_31p": "Inorganic phosphate (31P)",
}


_METABOLITE_NAMES_CI = {k.lower(): v for k, v in METABOLITE_NAMES.items()}

# Abbreviations that mean another compound in one engine, keyed by the backend's category.
# 'Ace' resonates at 2.22 ppm in MRSCloud's and spant's own spin systems (acetone; MRSCloud's
# acetate is 'AcO') and at 1.90 ppm in FID-A's and FSL-MRS's (acetate).
_ENGINE_METABOLITE_NAMES: dict[str, dict[str, str]] = {
    "MRSCloud": {"Ace": "Acetone"},
    "Spant": {"ace": "Acetone"},
}


def metabolite_full_name(abbr: str, engine: "str | None" = None) -> "str | None":
    """Full display name for a metabolite abbreviation, or None if unknown
    (case-insensitive: spant uses lower-case keys such as 'naa'). `engine` is the backend's
    category: an abbreviation can name another compound there."""
    own = _ENGINE_METABOLITE_NAMES.get(engine, {}).get(str(abbr))
    if own is not None:
        return own
    name = METABOLITE_NAMES.get(str(abbr))
    if name is None:
        name = _METABOLITE_NAMES_CI.get(str(abbr).lower())
    return name


def tooltip_text(param: str) -> str:
    """Tooltip body: the description, then a line with the units and the typical range where
    the entry has them."""
    info = get(param)
    parts = [info.description]
    meta = []
    if info.units:
        meta.append(f"Units: {info.units}")
    if info.typical:
        meta.append(f"Typical: {info.typical}")
    if meta:
        parts.append("")
        parts.append("  •  ".join(meta))
    return "\n".join(parts)


def missing_descriptions() -> list[str]:
    """Parameters whose description is still a TODO placeholder."""
    return [k for k, v in REGISTRY.items() if TODO in v.description]


def to_dict() -> dict[str, dict[str, Any]]:
    """The whole registry as plain dicts, ready for JSON."""
    return {k: asdict(v) for k, v in REGISTRY.items()}

