####################################################################################################
#                                            exporters.py                                          #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Purpose: Unified basis-set exporter. Backends only need to return a                              #
#          { metabolite_name: complex_FID_array } dictionary; this module turns that               #
#          dict into any of the formats commonly used in the MRS community:                        #
#                                                                                                  #
#            - LCModel  .basis              (single combined file)                                 #
#            - LCModel  .RAW (per metab)    (folder of individual FIDs)                            #
#            - jMRUI    .txt (per metab)                                                           #
#            - FSL-MRS  .json (per metab)   (FSL-MRS basis directory)                              #
#            - Osprey   .mat                (BASIS struct compatible with Osprey)                  #
#                                                                                                  #
#          A reproducibility sidecar JSON is always written alongside the export,                  #
#          containing the BasisREMY version, git SHA (if available), backend +                     #
#          mode, and every parameter from core.parameter_registry.                                 #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import datetime as _dt
import hashlib as _hashlib
import json as _json
import os
import re
import subprocess
from typing import Any

import numpy as np


# ----------------------------- public surface --------------------------------

SUPPORTED_FORMATS = (
    "lcmodel_basis",   # single .basis file
    "lcmodel_raw",     # folder of <metab>.raw files (basic naming)
    "jmrui_txt",       # folder of <metab>.txt files
    "fsl_json",        # folder of <metab>.json files (FSL-MRS basis dir)
    "osprey_mat",      # single .mat with Osprey-style BASIS struct
    "fida_mat",        # folder of <metab>.mat files (FID-A structs)
    "inspector_mat",   # single .mat (INSPECTOR lcmBasis struct)
    "profit_mat",      # single .mat (ProFit basis struct)
    "marss_mat",       # folder of <metab>.mat files (MARSS exptDat structs)
    "mrscloud_mat",    # folder of <metab>.mat files (MRSCloud structs)
    "spinwizard",      # folder of SpinWizard/JET two-column ASCII files
)

# Human-friendly labels for the GUI dropdown
FORMAT_LABELS = {
    "lcmodel_basis": "LCModel .basis (single file)",
    "lcmodel_raw":   "LCModel .RAW (one file per metabolite)",
    "jmrui_txt":     "jMRUI .txt (one file per metabolite)",
    "fsl_json":      "FSL-MRS .json basis directory",
    "osprey_mat":    "Osprey .mat (BASIS struct)",
    "fida_mat":      "FID-A .mat (one file per metabolite)",
    "inspector_mat": "INSPECTOR .mat (single file)",
    "profit_mat":    "ProFit .mat (single file)",
    "marss_mat":     "MARSS .mat (one file per metabolite)",
    "mrscloud_mat":  "MRSCloud .mat (one file per metabolite)",
    "spinwizard":    "SpinWizard / JET (folder)",
}

FORMAT_EXTENSIONS = {
    "lcmodel_basis": ".basis",
    "lcmodel_raw":   "",            # directory
    "jmrui_txt":     "",            # directory
    "fsl_json":      "",            # directory
    "osprey_mat":    ".mat",
    "fida_mat":      "",            # directory
    "inspector_mat": ".mat",
    "profit_mat":    ".mat",
    "marss_mat":     "",            # directory
    "mrscloud_mat":  "",            # directory
    "spinwizard":    "",            # directory
}


def export(basis: dict[str, np.ndarray],
           path: str,
           fmt: str,
           params: dict[str, Any] | None = None,
           *,
           extra_metadata: dict | None = None) -> str:
    """Export a basis dict to the requested format.

    Args:
        basis: { metabolite_name -> 1-D complex FID }.
        path: Output file (for single-file formats) or directory.
        fmt: One of SUPPORTED_FORMATS.
        params: Simulation parameters. 'Bandwidth' (or 'SpectralWidth') and a
                field strength ('Bfield' / 'B0', 'Field Strength', or 'Center Freq')
                are required; 'TE', 'Sequence', and 'Nucleus' are optional.
        extra_metadata: Free-form dict written verbatim into the sidecar JSON.

    Edited bases (entries named '<metab> (ON)' / '(OFF)' / '(DIFF)') should
    go through :func:`export_subspectra`, which writes one output per
    sub-spectrum with plain metabolite names.

    Returns:
        Absolute path of the primary output (file or directory).
    """
    if fmt not in SUPPORTED_FORMATS:
        raise ValueError(f"Unknown export format '{fmt}'. Supported: {SUPPORTED_FORMATS}")
    params = dict(params or {})
    from basisremy.core.field import nucleus_of
    if nucleus_of(params) != "1H":     # the writers label every set 1H, at 1H's 4.65 ppm
        raise ValueError(f"Export of {nucleus_of(params)} basis sets is not available yet: "
                         f"the conversion toolbox in this version writes 1H only.")

    basis = _normalize_basis(basis)
    hdr = _make_header(params, basis)

    out = os.path.abspath(path)
    # Normalize the extension up front so the returned path (and the sidecar's
    # output_path) always name the file actually written — some writers append
    # their extension internally when it is missing.
    _ext = FORMAT_EXTENSIONS.get(fmt, "")
    if _ext and not out.lower().endswith(_ext):
        out += _ext

    if fmt == "lcmodel_basis":
        _write_lcmodel_basis(basis, out, hdr, params)
    elif fmt == "lcmodel_raw":
        _ensure_dir(out)
        _write_lcmodel_raw_folder(basis, out, hdr, params)
    elif fmt == "jmrui_txt":
        _ensure_dir(out)
        _write_jmrui_folder(basis, out, hdr, params)
    elif fmt == "fsl_json":
        _ensure_dir(out)
        _write_fsl_json_folder(basis, out, hdr, params)
    elif fmt == "osprey_mat":
        _write_osprey_mat(basis, out, hdr, params)
    elif fmt == "fida_mat":
        _ensure_dir(out)
        _write_fida_folder(basis, out, hdr, params)
    elif fmt == "inspector_mat":
        _write_inspector_mat(basis, out, hdr, params)
    elif fmt == "profit_mat":
        _write_profit_mat(basis, out, hdr, params)
    elif fmt == "marss_mat":
        _ensure_dir(out)
        _write_marss_folder(basis, out, hdr, params)
    elif fmt == "mrscloud_mat":
        _ensure_dir(out)
        _write_mrscloud_folder(basis, out, hdr, params)
    elif fmt == "spinwizard":
        _ensure_dir(out)
        _write_spinwizard_folder(basis, out, hdr, params)

    # Always emit a reproducibility sidecar. Folder formats keep the generic
    # name inside their directory; single-file exports get a sidecar named
    # after the output so two exports into one folder don't clobber each
    # other's provenance record. FSL-MRS reads every .json in a basis folder
    # as a basis function, so its sidecar goes beside the folder.
    if os.path.isdir(out) and fmt != "fsl_json":
        sidecar_dir, sidecar_name = out, "basis_sidecar.json"
    else:
        sidecar_dir = os.path.dirname(out)
        stem = os.path.basename(os.path.normpath(out))
        ext = FORMAT_EXTENSIONS[fmt]             # not splitext: 'PRESS_TE30_2.9T' lost its '.9T'
        if ext and stem.lower().endswith(ext):
            stem = stem[:-len(ext)]
        sidecar_name = f"{stem}_sidecar.json"
    _ensure_dir(sidecar_dir)
    sidecar_path = os.path.join(sidecar_dir, sidecar_name)
    _write_sidecar(sidecar_path, fmt, out, basis, params, extra_metadata)

    return out


def sequence_label(params: dict) -> str:
    """Human-facing sequence name for filenames/metadata.

    MRSCloud splits the acquisition into Sequence ('UnEdited'/'MEGA'/…) and
    Localization ('PRESS'/'sLASER'/…): 'UnEdited' collapses to the
    localization alone, edited schemes get it appended (MEGA-PRESS,
    HERMES-sLASER). Backends with a combined Sequence pass through unchanged.
    """
    seq = str(params.get("Sequence") or "").strip()
    loc = str(params.get("Localization") or "").strip()
    if seq.lower() in ("", "none"):
        seq = ""
    if seq.lower() == "unedited":
        return loc
    if loc and loc.lower() not in seq.lower():
        return f"{seq}-{loc}"
    return seq


# ----------------------------- edited sub-spectra ----------------------------
# Edited backends return flat '<metab> (TAG)' entries — ON / OFF / DIFF for
# MEGA, A / B / C / D / SUM (and the difference combinations) for the
# Hadamard schemes. Fitting tools expect one basis set per sub-spectrum with
# plain metabolite names (LCModel: separate DIFF and edit-OFF .basis files;
# FSL-MRS: one basis directory per condition, combined with `basis_tools
# diff`; Osprey: separate files per sub-experiment), so an edited basis is
# written as one output per sub-spectrum, tagged '_<TAG>' in the file or
# folder name.

# Display / export order of the known tags; any other ' (TAG)' suffix made of
# upper-case letters and digits is recognised as well.
SUBSPECTRA = ("DIFF", "DIFF1", "DIFF2", "SUM", "ON", "OFF", "A", "B", "C", "D")
_SUB_RE = re.compile(r"^(.*) \(([A-Z][A-Z0-9]*)\)$")


def subspectrum_tag(name: Any) -> tuple[str, str | None]:
    """('NAA', 'ON') for 'NAA (ON)'; ('NAA', None) for a plain entry."""
    m = _SUB_RE.match(str(name))
    return (m.group(1), m.group(2)) if m else (str(name), None)


def subspectra_present(basis: dict[str, Any]) -> list[str]:
    """The sub-spectrum tags used in a basis, in SUBSPECTRA order."""
    tags = {tag for _, tag in (subspectrum_tag(k) for k in basis) if tag}
    return [t for t in SUBSPECTRA if t in tags] + sorted(tags - set(SUBSPECTRA))


def split_subspectra(basis: dict[str, Any]) -> dict[str | None, dict[str, Any]]:
    """Group a flat edited basis by sub-spectrum, stripping the name suffix.

    Entries without a recognized suffix are returned under the key ``None``.
    """
    groups: dict[str | None, dict[str, Any]] = {}
    for name, fid in basis.items():
        stem, tag = subspectrum_tag(name)
        groups.setdefault(tag, {})[stem] = fid
    return groups


def subspectrum_path(path: str, fmt: str, sub: str) -> str:
    """'MEGA_TE68_3T.basis' + 'DIFF' -> 'MEGA_TE68_3T_DIFF.basis' (folder
    formats get the same tag on the folder name)."""
    ext = FORMAT_EXTENSIONS.get(fmt, "")
    if ext and path.lower().endswith(ext):
        path = path[:-len(ext)]
    return f"{path}_{sub}{ext}"


def export_subspectra(basis: dict[str, Any], path: str, fmt: str,
                      params: dict[str, Any] | None = None,
                      which: str = "All", *,
                      extra_metadata: dict | None = None) -> list[str]:
    """Export an edited basis as one output per sub-spectrum.

    ``which`` is 'All' or one sub-spectrum tag. Entries without a
    sub-spectrum suffix (e.g. a reference singlet) go into every output.
    Returns the written paths in SUBSPECTRA order.
    """
    groups = split_subspectra(basis)
    common = groups.pop(None, {})
    subs = subspectra_present(basis) if which == "All" else [which]
    if not subs or any(s not in groups for s in subs):
        raise ValueError(
            f"No {which} sub-spectrum entries in this basis — names must end "
            f"in a tag such as ' (ON)', ' (OFF)', ' (DIFF)' or ' (A)'.")
    outs = []
    for sub in subs:
        outs.append(export({**groups[sub], **common},
                           subspectrum_path(path, fmt, sub), fmt, params,
                           extra_metadata={**(extra_metadata or {}),
                                           "sub_spectrum": sub}))
    return outs


# ----------------------------- internals -------------------------------------

def _normalize_basis(basis: dict[str, Any]) -> dict[str, np.ndarray]:
    """Coerce every entry to a 1-D complex64/128 numpy array."""
    norm = {}
    for name, fid in basis.items():
        arr = np.asarray(fid)
        if arr.dtype.kind != "c":
            arr = arr.astype(np.complex128)
        if arr.ndim > 1:
            arr = arr.flatten()
        norm[str(name)] = arr
    return norm


def _b0_from_params(params: dict[str, Any]) -> float:
    """Resolve B0 [T] from any of the parameter spellings backends use.

    Priority: explicit `Bfield`/`B0` → `Field Strength` string ('3T') →
    derive from `Center Freq` (MHz) via 1H Larmor. Raises when none is
    present: a header must not carry a guessed field strength.
    """
    for key in ("Bfield", "B0"):
        v = params.get(key)
        if v not in (None, "", "missing input", "Select option"):
            try:
                return float(v)
            except (TypeError, ValueError):
                pass
    fs = params.get("Field Strength")
    if fs not in (None, "", "missing input", "Select option"):
        try:
            return float(str(fs).replace("T", "").strip())
        except (TypeError, ValueError):
            pass
    cf = params.get("Center Freq") or params.get("centralFrequency")
    if cf not in (None, "", "missing input", "Select option"):
        try:
            cf_f = float(cf)
            cf_mhz = cf_f / 1e6 if cf_f > 1000 else cf_f
            return cf_mhz / 42.577
        except (TypeError, ValueError):
            pass
    raise ValueError(
        "Export needs the field strength: set 'Bfield' (T) or 'Center Freq' "
        "(MHz) — the simulation parameters carry no usable value.")


def _make_header(params: dict[str, Any], basis: dict[str, np.ndarray]) -> dict[str, Any]:
    """Build a canonical header used by every writer."""
    if not basis:
        raise ValueError("Cannot build export header from an empty basis dict")

    bw_raw = params.get("Bandwidth") or params.get("SpectralWidth")
    try:
        bw = float(bw_raw)
    except (TypeError, ValueError):
        raise ValueError(
            "Export needs the spectral width: set 'Bandwidth' (Hz) — the "
            "simulation parameters carry no usable value.") from None

    # Central / Larmor frequency in MHz.  Priority:
    #   1. Explicit 'Center Freq' (MHz or Hz — heuristic by magnitude)
    #   2. 'Bfield' / 'B0' in Tesla
    #   3. 'Field Strength' string ('1.5T' / '3T' / '7T') — used by MRSCloud
    cf = None
    cf_raw = params.get("Center Freq") or params.get("centralFrequency")
    if cf_raw not in (None, "", "missing input", "Select option"):
        try:
            cf_f = float(cf_raw)
            if cf_f > 1000:
                cf = cf_f / 1e6          # Hz → MHz
            elif cf_f >= 20:
                cf = cf_f                # already MHz
            # cf_f < 20 is a ppm centre (FID-A shaped backends), not a Larmor
            # frequency — leave cf as None so the B0 fallback below applies
        except (TypeError, ValueError):
            cf = None
    if cf is None:
        cf = 42.577 * _b0_from_params(params)   # γ·B₀ [MHz]

    # The header describes the data actually written, so the point count
    # comes from the FIDs themselves rather than from the 'Samples' setting.
    npts = int(next(iter(basis.values())).size)

    nucleus = str(params.get("Nucleus") or "1H")
    te = params.get("TE")
    try:
        te = float(te) if te not in (None, "") else None
    except (TypeError, ValueError):
        te = None

    try:
        fwhm = float(params.get("Linewidth", 1.0))
    except (TypeError, ValueError):
        fwhm = 1.0

    return {
        "bandwidth": bw,                # Hz
        "dwelltime": 1.0 / bw if bw else None,
        "centralFrequency": cf,         # MHz
        "points": npts,
        "nucleus": nucleus,
        "echotime": te,
        "fwhm": fwhm,
    }


def _ensure_dir(p: str) -> None:
    if p and not os.path.isdir(p):
        os.makedirs(p, exist_ok=True)


# ---- basic conversion toolbox bridge ---------------------------------------
# All on-disk format writing is delegated to the MRS Basis Set Conversion
# Toolbox (vendored as the ``basic`` git submodule under ``externals/``).
# BasisREMY only adapts its ``{name: complex FID}`` representation into the
# toolbox's per-metabolite "core" struct and calls the toolbox's tested writers,
# so the exported files match that community-validated implementation.

_BASIC_WRITER_FILES = {
    "lcmodel":   "write_lcmodel.py",
    "jmrui":     "write_jmrui.py",
    "fslmrs":    "write_fsLmrs.py",
    "osprey":    "write_osprey.py",
    "fida":      "write_fida.py",
    "inspector": "write_inspector.py",
    "profit":    "write_profit.py",
    "marss":     "write_marss.py",
    "mrscloud":  "write_mrscloud.py",
    "spinwizard": "write_spinwizard.py",
}

_BASIC_MODULE_CACHE: dict[str, Any] = {}


def _basic_writers_dir() -> str:
    """Locate the toolbox ``writers/`` directory, fetching it if needed."""
    from basisremy.core.externals import ensure
    root = ensure("basic")
    preferred = os.path.join(root, "basis_converter", "writers")
    if os.path.isfile(os.path.join(preferred, "write_lcmodel.py")):
        return preferred
    # Layout-robust fallback: locate the writers package anywhere in the
    # checkout so an upstream reorganisation doesn't break the export.
    for dirpath, _dirs, files in os.walk(root):
        if os.path.basename(dirpath) == "writers" and "write_lcmodel.py" in files:
            return dirpath
    raise RuntimeError(f"Could not find the basic 'writers' directory under {root}.")


def _basic(module_key: str):
    """Import a basic writer module by file path (cached)."""
    mod = _BASIC_MODULE_CACHE.get(module_key)
    if mod is not None:
        return mod
    import importlib.util
    import sys
    writers_dir = _basic_writers_dir()
    # the writers import each other as ``writers.<module>`` (e.g. writers.centre)
    pkg_root = os.path.dirname(writers_dir)
    if pkg_root not in sys.path:
        sys.path.insert(0, pkg_root)
    fpath = os.path.join(writers_dir, _BASIC_WRITER_FILES[module_key])
    spec = importlib.util.spec_from_file_location(f"basic_{module_key}", fpath)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load basic writer module at {fpath}.")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _BASIC_MODULE_CACHE[module_key] = mod
    return mod


def _to_core_list(basis: dict[str, np.ndarray], hdr: dict[str, Any],
                  params: dict | None = None) -> list[dict]:
    """Adapt a BasisREMY basis dict into basic 'core' structs.

    Each core carries the keys the toolbox writers expect:
    ``fid`` (complex FID), ``sw`` (spectral width, Hz), ``sf`` (Larmor
    frequency, MHz), ``n`` (points) and ``name``; and ``te`` (ms),
    ``linewidth`` (Hz) and ``seq`` where the run states them (a writer
    otherwise uses its own default: a None would be written as 'None').
    """
    sw = float(hdr["bandwidth"])
    sf = float(hdr["centralFrequency"])   # Larmor frequency in MHz
    n = int(hdr["points"])
    extra = {}
    if hdr.get("echotime") is not None:
        extra["te"] = hdr["echotime"]
    try:
        extra["linewidth"] = float((params or {})["Linewidth"])
    except (KeyError, TypeError, ValueError):
        pass
    seq = sequence_label(params or {})
    if seq:
        extra["seq"] = seq
    return [
        {"fid": np.asarray(fid).ravel(), "sw": sw, "sf": sf, "n": n, "name": str(name), **extra}
        for name, fid in basis.items()
    ]


# ---- LCModel .RAW per metabolite -------------------------------------------

def _write_lcmodel_raw_folder(basis, out_dir, hdr, params):
    _basic("lcmodel").write_lcmodel_raw_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- LCModel .basis (single file) ------------------------------------------

def _write_lcmodel_basis(basis, out_file, hdr, params):
    if not out_file.lower().endswith(".basis"):
        out_file = out_file + ".basis"
    seq = sequence_label(params)
    named = {"seq": seq} if seq else {}               # else the writer's own 'unedited'
    _basic("lcmodel").write_lcmodel_basis(
        _to_core_list(basis, hdr, params), out_file,
        te=hdr["echotime"], description=f"BasisREMY {seq + ' ' if seq else ''}basis", **named,
    )


# ---- jMRUI text format -----------------------------------------------------

def _write_jmrui_folder(basis, out_dir, hdr, params):
    _basic("jmrui").write_jmrui_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- FSL-MRS JSON basis directory ------------------------------------------

def _write_fsl_json_folder(basis, out_dir, hdr, params):
    _basic("fslmrs").write_fsLmrs_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- Osprey .mat ------------------------------------------------------------
# Note: the toolbox's Osprey writer is not a 1:1 dump — it applies metabolite
# name-mapping, DC-correction, proton-equivalent rescaling and adds a synthetic
# H2O peak to produce an Osprey-compatible BASIS struct. ``add_mm=False`` keeps
# it from also injecting parametric MM/Lip basis functions.

def _write_osprey_mat(basis, out_file, hdr, params):
    if not out_file.lower().endswith(".mat"):
        out_file = out_file + ".mat"
    _ensure_dir(os.path.dirname(out_file))
    _basic("osprey").write_osprey(
        _to_core_list(basis, hdr, params), out_file,
        target_n=0, add_mm=False,
        te=float(hdr["echotime"] or 0.0),
        sequence=sequence_label(params) or "unedited",
    )


# ---- FID-A .mat (one file per metabolite) ----------------------------------

def _write_fida_folder(basis, out_dir, hdr, params):
    _basic("fida").write_fida_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- INSPECTOR .mat (single file) ------------------------------------------

def _write_inspector_mat(basis, out_file, hdr, params):
    if not out_file.lower().endswith(".mat"):
        out_file = out_file + ".mat"
    _basic("inspector").write_inspector(_to_core_list(basis, hdr, params), out_file)


# ---- ProFit .mat (single file) ---------------------------------------------

def _write_profit_mat(basis, out_file, hdr, params):
    if not out_file.lower().endswith(".mat"):
        out_file = out_file + ".mat"
    _basic("profit").write_profit(_to_core_list(basis, hdr, params), out_file)


# ---- MARSS .mat (one file per metabolite) ----------------------------------

def _write_marss_folder(basis, out_dir, hdr, params):
    _basic("marss").write_marss_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- MRSCloud .mat (one file per metabolite) -------------------------------

def _write_mrscloud_folder(basis, out_dir, hdr, params):
    _basic("mrscloud").write_mrscloud_folder(_to_core_list(basis, hdr, params), out_dir)


# ---- SpinWizard / JET (folder of two-column ASCII files) -------------------

def _write_spinwizard_folder(basis, out_dir, hdr, params):
    _basic("spinwizard").write_spinwizard(_to_core_list(basis, hdr, params), out_dir)


# ---- Reproducibility sidecar -----------------------------------------------

def _git_sha() -> str | None:
    try:
        sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
            stderr=subprocess.DEVNULL,
        ).decode().strip()
        return sha or None
    except Exception:
        return None


def _hash_file(path: str) -> str | None:
    try:
        h = _hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception:
        return None


def _write_sidecar(path: str, fmt: str, output_path: str,
                   basis: dict[str, np.ndarray], params: dict, extra: dict | None) -> None:
    from basisremy.core import parameter_registry as _pr
    sidecar = {
        "tool": "BasisREMY",
        "tool_version": _basisremy_version(),
        "git_sha": _git_sha(),
        "timestamp_utc": _dt.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "export_format": fmt,
        "output_path": output_path,
        "metabolites": list(basis.keys()),
        "n_points": int(next(iter(basis.values())).size) if basis else 0,
        "parameters": {k: _json_safe(v) for k, v in params.items()},
        "parameter_descriptions": {
            k: _pr.get(k).description for k in params.keys()
        },
        "pulse_file_sha256": (
            _hash_file(params["Path to Pulse"])
            if params.get("Path to Pulse") and os.path.isfile(params["Path to Pulse"]) else None
        ),
    }
    if extra:
        sidecar["extra"] = _json_safe(extra)
    with open(path, "w") as f:
        _json.dump(sidecar, f, indent=2, default=str)


def _basisremy_version() -> str:
    from basisremy import __version__
    return __version__


def _json_safe(v):
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    if isinstance(v, dict):
        return {str(k): _json_safe(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, set)):
        return [_json_safe(x) for x in v]
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.integer, np.floating)):
        return v.item()
    return str(v)

