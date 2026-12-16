####################################################################################################
#                                          export_dialog.py                                        #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 26/06/26                                                                                #
#                                                                                                  #
# Purpose: NiceGUI dialog for exporting a generated basis set in any of the formats                #
#          supported by core.exporters (LCModel .basis, LCModel .RAW per metab,                    #
#          jMRUI .txt, FSL-MRS .json directory, Osprey .mat).                                      #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import json
import re
import traceback

from nicegui import run, ui

from basisremy.core.exporters import (
    export as _export,
    export_subspectra as _export_subspectra,
    subspectra_present,
    subspectrum_path,
    sequence_label,
    SUPPORTED_FORMATS,
    FORMAT_LABELS,
    FORMAT_EXTENSIONS,
)
from basisremy.gui.help_widget import help_icon
from basisremy.gui.local_file_picker import LocalFilePicker
from basisremy.gui.ui_state import get_state, set_state


_ACCENT = "var(--br-primary)"


# the extension of the files each folder format writes ('' = none: SpinWizard)
_FOLDER_FILES = {'lcmodel_raw': '.raw', 'jmrui_txt': '.txt', 'fsl_json': '.json',
                 'fida_mat': '.mat', 'marss_mat': '.mat', 'mrscloud_mat': '.mat',
                 'spinwizard': ''}


def _old_basis_files(folder: str) -> list[str]:
    """What an earlier export left in ``folder``: the files its sidecar names, then the sidecar
    (FSL-MRS reads every .json in the folder as a basis function). Only those: the folder's other
    files of that extension (notes.txt, a MATLAB .mat) are not an export's (they used to be
    removed with it). A folder without a sidecar is left as it is."""
    folder = os.path.normpath(folder)
    beside = folder + '_sidecar.json'                          # FSL-MRS: beside its folder
    files, sidecars = [], []
    for side in (os.path.join(folder, 'basis_sidecar.json'), beside):
        try:
            with open(side) as f:
                info = json.load(f)
            fmt, names = info.get('export_format'), info.get('metabolites') or []
        except (OSError, ValueError, AttributeError):
            continue
        if fmt not in _FOLDER_FILES or (side == beside and fmt != 'fsl_json'):
            continue                                           # beside: a single file's sidecar
        found = [os.path.join(folder, str(n) + _FOLDER_FILES[fmt]) for n in names
                 if os.path.basename(str(n)) == str(n)]        # a name, never a path
        found = [f for f in found if os.path.isfile(f)]
        if found:
            files += found
            sidecars.append(side)
    return sorted(set(files)) + sidecars


def _with_extension(path: str, ext: str) -> str:
    """``path`` with a format's extension ('' for a folder format): only a format extension is
    replaced ('PRESS_TE30_2.9T' keeps its '.9T', which splitext takes for one)."""
    known = {e.lower() for e in FORMAT_EXTENSIONS.values() if e}
    root, old = os.path.splitext(path)
    base = root if old.lower() in known else path
    return base + ext if ext else base


def _default_basename(params: dict) -> str:
    """Descriptive default file name, e.g. 'PRESS_TE35_3T' (Osprey-style)."""
    parts = []
    seq = sequence_label(params)
    if seq:
        parts.append(seq)
    te = params.get("TE")
    try:
        parts.append(f"TE{float(te):g}")
    except (TypeError, ValueError):
        pass
    b0 = params.get("Bfield") or str(params.get("Field Strength") or "").replace("T", "")
    try:
        parts.append(f"{round(float(b0), 1):g}T")     # 2.894812 T -> 2.9T
    except (TypeError, ValueError):
        pass
    name = "_".join(parts) or "basis"
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def default_export_dir() -> str:
    """Where exports go unless the user picked a folder: ~/BasisREMY/output (next to the saved
    designs in ~/BasisREMY/sequences), not the hidden runtime root the GUI runs in."""
    return os.path.join(os.path.expanduser('~'), 'BasisREMY', 'output')


def open_export_dialog(basis: dict, params: dict) -> None:
    """Open the unified export dialog (LCModel / jMRUI / FSL-MRS / Osprey)."""
    if not basis:
        ui.notify("Nothing to export yet.", type="warning")
        return

    params = dict(params or {})
    remembered = get_state("last_export_dir")
    default_dir = (remembered
                   if isinstance(remembered, str) and os.path.isdir(remembered)
                   else default_export_dir())

    dialog = ui.dialog()
    with dialog, ui.card().classes("w-[600px] max-w-full gap-3"):
        ui.label("Export basis set").classes("text-lg font-bold").style(
            f"color:{_ACCENT}"
        )

        # ---- format ----
        with ui.row().classes("items-center w-full no-wrap gap-2"):
            fmt_select = ui.select(
                {k: FORMAT_LABELS[k] for k in SUPPORTED_FORMATS},
                value="lcmodel_basis",
                label="Format",
            ).classes("grow")
            help_icon("Output Format")

        # ---- sub-spectra (edited sequences only) ----
        present = subspectra_present(basis)
        subspec_select = None
        if present:
            subspec_select = ui.select(
                ['All'] + [f'{s} only' for s in present],
                value='All', label='Sub-spectra',
            ).classes("w-full")

        # ---- output path ----
        path_input = ui.input(
            "Output path",
            value=os.path.join(default_dir,
                               _default_basename(params)
                               + FORMAT_EXTENSIONS["lcmodel_basis"]),
        ).classes("w-full")

        async def browse() -> None:
            fmt = fmt_select.value
            ext = FORMAT_EXTENSIONS[fmt]
            cur = path_input.value or default_dir
            if ext:  # single file -> save picker
                start_dir = os.path.dirname(cur) or default_dir
                chosen = await LocalFilePicker(
                    start_dir,
                    save_mode=True,
                    default_name=os.path.basename(cur) or ("basis" + ext),
                    title="Save basis as…",
                )
            else:    # directory output
                chosen = await LocalFilePicker(
                    cur if os.path.isdir(cur) else default_dir,
                    dirs_only=True,
                    title="Select output directory",
                )
            if chosen:
                path_input.value = chosen
                set_state("last_export_dir",
                          chosen if os.path.isdir(chosen)
                          else os.path.dirname(chosen))

        with ui.row().classes("w-full justify-end"):
            ui.button("Browse…", icon="folder_open", on_click=browse).props("flat")

        # keep the suggested filename extension in sync with the format
        def on_fmt_change() -> None:
            fmt = fmt_select.value
            cur = path_input.value or os.path.join(default_dir, "basis")
            path_input.value = _with_extension(cur, FORMAT_EXTENSIONS[fmt])
        fmt_select.on_value_change(on_fmt_change)

        # ---- summary ----
        n_pts = next(iter(basis.values())).size if basis else 0

        def _summary(selection: str = "All") -> str:
            if subspec_select is None:
                n = f"{len(basis)} metabolites"
            elif selection == "All":
                n = (f"{len(basis)} entries, one basis set per sub-spectrum "
                     f"({' / '.join('_' + s for s in present)})")
            else:
                sub = selection.split()[0]
                n = (f"{sum(k.endswith(f'({sub})') for k in basis)} "
                     f"metabolites ({sub} sub-spectrum)")
            return (f"{n} · {n_pts} points · "
                    f"BW = {params.get('Bandwidth', '?')} Hz · "
                    f"TE = {params.get('TE', '?')} ms · "
                    f"Sequence = {sequence_label(params) or '?'}")

        info_label = ui.label(_summary()).classes("text-xs italic br-muted")
        if subspec_select is not None:
            subspec_select.on_value_change(
                lambda e: info_label.set_text(_summary(e.value)))

        status = ui.label("").classes("text-sm")

        async def confirm_overwrite(p: str, text: str | None = None, action: str = "Overwrite") -> bool:
            with ui.dialog() as confirm, ui.card().classes("gap-3"):
                ui.label(text or f"“{os.path.basename(p)}” already exists. Overwrite?"
                         ).classes("text-sm")
                with ui.row().classes("w-full justify-end gap-2"):
                    ui.button("Cancel",
                              on_click=lambda: confirm.submit(False)).props("flat")
                    ui.button(action,
                              on_click=lambda: confirm.submit(True)
                              ).props("color=primary")
            result = bool(await confirm)  # Esc/outside-click → None → False
            confirm.clear()  # closed dialogs are only hidden, not removed
            return result

        async def do_export() -> None:
            if getattr(do_export, "_busy", False):
                return  # second click during a slow write
            fmt = fmt_select.value
            path = (path_input.value or "").strip()
            if not path:
                ui.notify("Please choose an output path.", type="warning")
                return
            # normpath: a trailing separator must not dodge the overwrite
            # check that export() (which abspath-normalizes) would then hit
            path = os.path.normpath(path)
            ext = FORMAT_EXTENSIONS[fmt]
            final = path if (not ext or path.lower().endswith(ext)) else path + ext
            which = None
            targets = [final]
            if subspec_select is not None:
                # edited basis: one output per sub-spectrum, tagged in the name
                which = subspec_select.value.split()[0]   # All / DIFF / ON / A …
                subs = present if which == "All" else (which,)
                targets = [subspectrum_path(final, fmt, s) for s in subs]
            existing = [p for p in targets if ext and os.path.isfile(p)]
            if existing and not await confirm_overwrite(existing[0]):
                return
            # a folder that holds an earlier export: its files would mix with the new ones
            old = [f for p in targets if not ext for f in _old_basis_files(p)]
            if old:
                where = os.path.basename(os.path.dirname(old[0]))
                if not await confirm_overwrite(
                        old[0], f"“{where}” already holds {len(old)} file(s) of an earlier "
                                f"export. Replace them? Other files in it are kept.", "Replace"):
                    return
                for f in old:
                    os.remove(f)
            do_export._busy = True
            export_btn.props("loading")
            try:
                status.set_text(f"Writing {FORMAT_LABELS[fmt]}…")
                status.style("color:#607389")
                # slow formats must not freeze the dialog
                if which is not None:
                    outs = await run.io_bound(_export_subspectra, basis, path,
                                              fmt, params, which)
                    out = outs[0]
                    written = ", ".join(os.path.basename(o) for o in outs)
                else:
                    out = await run.io_bound(_export, basis, path, fmt, params)
                    written = out
                set_state("last_export_dir",
                          out if os.path.isdir(out)
                          else os.path.dirname(os.path.abspath(out)))
                ui.notify(f"Exported {written}", type="positive")
                dialog.close()
            except Exception as exc:  # noqa: BLE001
                traceback.print_exc()
                status.set_text(f"✗ {exc}")
                status.style("color:#c25450")
                ui.notify(f"Export failed: {exc}", type="negative")
            finally:
                do_export._busy = False
                export_btn.props(remove="loading")

        with ui.row().classes("w-full justify-end gap-2"):
            ui.button("Cancel", on_click=dialog.close).props("flat")
            export_btn = ui.button("Export", icon="save",
                                   on_click=do_export).props("color=primary")

    dialog.open()
