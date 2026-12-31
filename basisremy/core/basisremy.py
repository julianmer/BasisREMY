####################################################################################################
#                                            basisremy.py                                          #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 08/10/25                                                                                #
#                                                                                                  #
# Purpose: Defines the BasisREMY class for extracting REMY parameters from MRS data                #
#          and simulating a basis set using different backends.                                    #
#                                                                                                  #
####################################################################################################


#*************#
#   imports   #
#*************#
import json
import os
import re
import numpy as np
import pathlib

# own
from basisremy.backends.fslmrs_backend import FSLMRSBackend
from basisremy.backends.mrscloud_backend import MRSCloudBackend
from basisremy.backends.custom_backends import CustomSLaser
from basisremy.backends.fida_backends import FIDA_BACKENDS
from basisremy.backends.vespa_backend import VespaBackend
from basisremy.backends.spant_backend import SpantBackend
from basisremy.backends.spinach_backend import SPINACH_BACKENDS
from basisremy.core.metabolite_identity import metabolite_identity
from basisremy.core.field import reconcile_field
from basisremy.remy import design_fields
from basisremy.remy.MRSinMRS import DataReaders, Table, write_log
from basisremy.core import miox_reader


#**************************************************************************************************#
#                                            BasisREMY                                             #
#**************************************************************************************************#
#                                                                                                  #
# The BasisREMY class is the main class for the BasisREMY tool. It provides the functionality to   #
# extract REMY parameters from MRS data and simulate a basis.                                      #
#                                                                                                  #
#**************************************************************************************************#
class BasisREMY:
    # Display order for the top-level Category dropdown.
    CATEGORY_ORDER = ['MRSCloud', 'FID-A', 'FSL-MRS', 'Vespa', 'Spant', 'Spinach', 'Custom']

    def __init__(self, backend='MRSCloud'):
        self.DRead = DataReaders()
        self.Table = Table()

        # Cache the last REMY-extracted MRSinMRS dict so that switching
        # backends can re-parse it with the new backend's parseREMY().
        self._last_mrsinmrs = None
        # {backend name: {key: value}} the data file gave that backend (the GUI
        # shows them as "from file")
        self.from_file: dict[str, dict] = {}

        # Build the flat backend registry. The FID-A category contains many
        # entries (FidaIdeal = ex-LCModel, plus PRESS shaped, MEGA-PRESS
        # shaped, …); the other categories currently have a single backend.
        self.backends = {}
        for cls in FIDA_BACKENDS:
            inst = cls()
            self.backends[inst.name] = inst
        # Custom category
        custom = CustomSLaser()
        self.backends[custom.name] = custom
        # MRSCloud + FSL-MRS + Vespa top-level categories
        mc = MRSCloudBackend(); self.backends[mc.name] = mc
        fm = FSLMRSBackend();   self.backends[fm.name] = fm
        vp = VespaBackend();    self.backends[vp.name] = vp
        sp = SpantBackend();    self.backends[sp.name] = sp
        for cls in SPINACH_BACKENDS:
            inst = cls(); self.backends[inst.name] = inst

        # Snapshot each backend's pristine defaults so a new file import can
        # start clean instead of inheriting the previous file's values.
        import copy
        for inst in self.backends.values():
            inst._defaults = (copy.deepcopy(inst.mandatory_params),
                              copy.deepcopy(inst.optional_params))
            inst._default_metabs = dict(inst.metabs)

        # Group backends by their declared category. Order within a category
        # follows the registration order above.
        self.categories: dict[str, list[str]] = {c: [] for c in self.CATEGORY_ORDER}
        for name, inst in self.backends.items():
            cat = getattr(inst, 'category', 'Other')
            self.categories.setdefault(cat, []).append(name)

        self.set_backend(backend)

    @property
    def available_backends(self):
        return list(self.backends.keys())

    def set_backend(self, backend):
        """Switch to the named backend."""
        if backend not in self.backends:
            raise ValueError(
                f"Unknown backend: {backend}. Available backends: "
                f"{self.available_backends}"
            )
        old_backend = getattr(self, 'backend', None)
        self.backend = self.backends[backend]

        # Step 1 — if we have cached REMY data, let the NEW backend parse it
        # first so it gets the parameters it specifically needs (e.g. FID-A
        # needs Center Freq which MRSCloud doesn't expose, and MRSCloud needs
        # System which FID-A doesn't expose).
        if self._last_mrsinmrs is not None:
            try:
                self.apply_remy(self._last_mrsinmrs, reset=False)
            except Exception as e:
                print(f"Warning: could not re-parse REMY data for {backend}: {e}")

        # Step 2 — overlay user-modified physics values from the old backend
        # (e.g. TE, Samples, Bandwidth the user changed by hand) so manual
        # edits survive the switch.
        #
        # Rules:
        #   * Only copy keys that exist in the NEW backend (don't inject alien keys).
        #   * Skip Sequence and Metabolites — they are backend-specific.
        #   * ONLY copy non-None values — a None on the old backend means
        #     "REMY didn't find this / was never set", and we must not let it
        #     overwrite the freshly re-parsed step-1 value (e.g. Bfield, Center Freq).
        if old_backend is not None and old_backend is not self.backend:
            _skip = {'Sequence', 'Metabolites'}
            # only what differs from the old engine's own defaults (an edit or a file value):
            # an untouched default of one engine (FID-A PRESS's sinc-ref) is not the next one's
            old_m, old_o = getattr(old_backend, '_defaults', ({}, {}))
            _unset = object()
            self.backend.mandatory_params.update({
                k: v for k, v in old_backend.mandatory_params.items()
                if k in self.backend.mandatory_params
                and k not in _skip
                and v is not None
                and v != old_m.get(k, _unset)
            })
            self.backend.optional_params.update({
                k: v for k, v in old_backend.optional_params.items()
                if k in self.backend.optional_params
                and v is not None
                and v != old_o.get(k, _unset)
            })
            # Carry over the metabolite on/off state (e.g. user turned off GABA) —
            # by identity, so FID-A's 'Ins' lands on MRSCloud's 'mI' and spant's 'ins'.
            old, new = (getattr(b, 'category', None) for b in (old_backend, self.backend))
            carried = {metabolite_identity(k, old): v for k, v in old_backend.metabs.items()}
            for k in self.backend.metabs:
                if metabolite_identity(k, new) in carried:
                    self.backend.metabs[k] = carried[metabolite_identity(k, new)]
            if hasattr(self.backend, '_refresh_metab_list'):
                self.backend._refresh_metab_list()
            elif 'Metabolites' in self.backend.mandatory_params:
                self.backend.mandatory_params['Metabolites'] = [
                    k for k, v in self.backend.metabs.items() if v]

            # Sequence: translate old backend's sequence into the new backend's
            # vocabulary using map_sequence_in(). This preserves the user's
            # explicit sequence choice (e.g. FID-A 'STEAM' → MRSCloud
            # 'STEAM (7T only)') and takes priority over the REMY-parsed value
            # because it reflects what the user actually *wants* to simulate.
            old_seq = (old_backend.mandatory_params.get('Sequence') or '').strip()
            if old_seq:
                mapped = self.backend.map_sequence_in(old_seq)
                if mapped is not None and 'Sequence' in self.backend.mandatory_params:
                    self.backend.mandatory_params['Sequence'] = mapped
                # If no mapping (e.g. sLASER → FidaIdeal), leave whatever step 1
                # set so the user is shown the REMY value or None.

        # An engine that becomes active without a metabolite list (the first one, at start-up)
        # takes its own on/off selection, as a switch does ('None' clicked: all off, stays empty).
        b = self.backend
        if 'Metabolites' in b.mandatory_params and not b.mandatory_params['Metabolites']:
            if hasattr(b, '_refresh_metab_list'):
                b._refresh_metab_list()
            else:
                b.mandatory_params['Metabolites'] = [k for k, v in b.metabs.items() if v]

        print(f"Backend set to: {self.backend.name}")

    def set_category(self, category):
        """Select the first backend in the given category (the GUI's Engine)."""
        if category not in self.categories or not self.categories[category]:
            raise ValueError(
                f"Unknown / empty category: {category}. "
                f"Available: {list(self.categories.keys())}"
            )
        self.set_backend(self.categories[category][0])

    def get_current_category(self):
        return getattr(self.backend, 'category', 'Other')

    def apply_remy(self, MRSinMRS, reset=True):
        """Fill the active backend's sheet from REMY output (from clean defaults
        when ``reset``); None values leave the defaults, and what the file gave is
        kept in ``from_file``."""
        if reset:
            self.reset_backend_params()
        params, opt = self.backend.parseREMY(MRSinMRS)
        params.pop('Metabolites', None)           # a header holds no metabolite selection
        for k, v in self._design_values(MRSinMRS, params, opt).items():
            (params if k in self.backend.mandatory_params else opt)[k] = v
        given = {k: v for k, v in {**opt, **params}.items() if v is not None}
        self.backend.mandatory_params.update(
            {k: v for k, v in params.items() if v is not None})
        self.backend.optional_params.update(
            {k: v for k, v in opt.items() if v is not None})
        self.from_file[self.backend.name] = given
        self._cover_slab()
        self._set_nucleus()
        self._last_mrsinmrs = MRSinMRS

    def _set_nucleus(self):
        """An engine with molecules of several nuclei (spant) lists those of the sheet's nucleus."""
        b = self.backend
        if hasattr(b, 'set_nucleus'):
            b.set_nucleus({**b.optional_params, **b.mandatory_params}.get('Nucleus'))

    def _cover_slab(self, keep=()):
        """Set the simulated extent for the slab where it still is the engine's default, as the
        sheet recommends: without the sheet a 4 cm header slab ran on the 3 cm grid."""
        from basisremy.core.sequence_setup import grid_extent
        p = self.backend.mandatory_params
        defaults = getattr(self.backend, '_defaults', None) or ({}, {})
        for ax in 'XY':
            key, extent = f'fov{ax}', grid_extent(self.backend, p.get(f'thk{ax}'))[0]
            if extent and key in p and key not in keep and p[key] == defaults[0].get(key):
                p[key] = extent

    def _design_values(self, MRSinMRS, params, opt):
        """The header's design values (design_fields.SHEET_KEYS) for the keys the backend has and
        its parseREMY left unset; they go onto the sheet as values from the file."""
        b = self.backend
        return {k: MRSinMRS[k] for k in design_fields.SHEET_KEYS
                if MRSinMRS.get(k) is not None and params.get(k) is None and opt.get(k) is None
                and (k in b.mandatory_params or k in b.optional_params)}

    def reset_backend_params(self):
        """Restore every backend's parameter defaults (per new file), so that no engine
        keeps a value of the previous file that the new header does not hold.

        The metabolite selection is preserved — curating it is user work
        that a new import must not wipe.
        """
        import copy
        self.from_file = {}
        for backend in self.backends.values():
            defaults = getattr(backend, '_defaults', None)
            if defaults is None:
                continue
            mandatory, optional = defaults
            keep_metabs = backend.mandatory_params.get('Metabolites')
            backend.mandatory_params = copy.deepcopy(mandatory)
            backend.optional_params = copy.deepcopy(optional)
            if keep_metabs is not None and 'Metabolites' in backend.mandatory_params:
                backend.mandatory_params['Metabolites'] = list(keep_metabs)

    def run(self, import_fpath, export_fpath=None, method=None, userParams={}, optionalParams={}, plot=False):
        # run REMY on the selected file (starting from clean defaults)
        MRSinMRS = self.runREMY(import_fpath, method)
        self.reset_backend_params()
        params, opt = self.backend.parseREMY(MRSinMRS)
        for k, v in self._design_values(MRSinMRS, params, opt).items():
            (params if k in self.backend.mandatory_params else opt)[k] = v
        params['Output Path'] = export_fpath if export_fpath is not None else './'

        # update the mandatory parameters (drop None so REMY gaps don't
        # clobber sensible backend defaults; explicit userParams still win)
        self.backend.mandatory_params.update({k: v for k, v in params.items()
                                              if v is not None})
        self.backend.mandatory_params.update(userParams)
        self._cover_slab(keep=userParams)

        # update the optional parameters
        self.backend.optional_params.update({k: v for k, v in opt.items()
                                             if v is not None})
        self.backend.optional_params.update(optionalParams)
        self._set_nucleus()
        if 'Metabolites' in userParams:
            self.backend.mandatory_params['Metabolites'] = userParams['Metabolites']

        # run fidA simulation (mandatory params win on key clashes)
        sim_params = {**self.backend.optional_params, **self.backend.mandatory_params}
        self.backend.require_nucleus(sim_params)
        self.backend.require_one_field(sim_params)
        basis = self.backend.run_simulation(sim_params)

        # plot the basis set
        if plot:
            import matplotlib.pyplot as plt
            plt.figure()
            for key, value in basis.items():
                plt.plot(np.fft.fft(value), label=key)
            plt.legend()
            plt.show()

        return basis, params

    def runREMY(self, import_fpath, method=None):
        # run REMY datareader on the selected file
        if method is None: suf = pathlib.Path(import_fpath).suffix.lower()
        else: suf = method

        # check for bruker mehtod or 2dseq (no suffix)
        if suf == '':
            if 'method' in pathlib.Path(import_fpath).name.lower():
                suf = 'method'
            elif '2dseq' in pathlib.Path(import_fpath).name.lower():
                suf = '2dseq'

        if suf == '.gz':  # check for .nii.gz
            if pathlib.Path(import_fpath).name.lower().endswith('.nii.gz'):
                suf = '.nii.gz'

        # Fresh table per import: clean/populate failures must not leave the
        # previous file's values behind for the next one.
        self.Table = Table()

        log = None
        header = miox_reader.read(import_fpath, suf)     # MIOX opens the file; else REMY's reader
        if header is not None:
            MRSinMRS, vendor_selection, suf = header
        elif suf == '.dat':   # Siemens Twix file
            write_log(log, 'Data Read: Siemens Twix uses pyMapVBVD ')  # log - pyMapVBVD
            MRSinMRS, log = self.DRead.siemens_twix(import_fpath, log)
            vendor_selection = 'Siemens'
        elif suf == '.ima':  # Siemens Dicom file
            write_log(log, 'Data Read: Siemens Dicom uses pydicom ')  # log - pyDicom
            MRSinMRS, log = self.DRead.siemens_ima(import_fpath, log)
            vendor_selection = 'Siemens'
        elif suf == '.dcm':  # DICOM: Siemens (CSA or XA enhanced) reads like .IMA
            import pydicom
            maker = str(pydicom.dcmread(import_fpath, stop_before_pixels=True).get('Manufacturer', ''))
            if 'siemens' not in maker.lower():
                raise ValueError(f'DICOM MRS from {maker or "an unknown vendor"} could not be read: '
                                 f'{miox_reader.reason(import_fpath)}')
            write_log(log, 'Data Read: Siemens Dicom uses pydicom ')  # log - pyDicom
            MRSinMRS, log = self.DRead.siemens_ima(import_fpath, log)
            vendor_selection = 'Siemens'
            suf = '.ima'                                   # same header labels as .IMA
        elif suf == '.rda':  # Siemens RDA file
            write_log(log, 'Data Read: Siemens RDA directly read with RMY ')  # log - pyDicom
            MRSinMRS, log = self.DRead.siemens_rda(import_fpath,    log)
            vendor_selection = 'Siemens'
        elif suf == '.spar':  # Philips SPAR file
            write_log(log, 'Data Read: Philips SPAR uses spec2nii ')  # log - spec2nii
            MRSinMRS, log = self.DRead.philips_spar(import_fpath, log)
            vendor_selection = 'Philips'
        elif suf == '.7':  # GE Pfile
            write_log(log, 'Data Read: GE Pfile uses spec2nii ')  # log - spec2nii
            MRSinMRS, log = self.DRead.ge_7(import_fpath, log)
            vendor_selection = 'GE'
        elif suf == 'method':  # Bruker Method file
            write_log(log, 'Data Read: Bruker Method uses spec2nii ')  # log - spec2nii
            MRSinMRS, log = self.DRead.bruker_method(import_fpath, log)
            vendor_selection = 'Bruker'
        elif suf == '2dseq':  # Bruker 2dseq file
            write_log(log, 'Data Read: Bruker uses BrukerAPI ' +  # log - BrukerAPI
                      'developed by Tomáš Pšorn\n\t' +
                      'github.com/isi-nmr/brukerapi-python')
            MRSinMRS, log = self.DRead.bruker_2dseq(import_fpath, log)
            vendor_selection = 'Bruker'
        elif suf == '.nii' or suf == '.nii.gz':
            write_log(log, 'Data Read: NIfTI json side car')  # log - NIfTI JSON side car
            try:
                # replace only the suffix — a '.nii' elsewhere in the path
                # must not be rewritten
                sidecar = import_fpath[:-len(suf)] + '.json'
                with open(sidecar, 'r') as f:
                    MRSinMRS = json.load(f)
            except Exception:
                from nifti_mrs.nifti_mrs import NIFTI_MRS
                hdr = NIFTI_MRS(import_fpath).hdr_ext
                # nifti_mrs >= 1.x returns a Hdr_Ext object, not a dict
                MRSinMRS = hdr.to_dict() if hasattr(hdr, 'to_dict') else hdr

            # homogenize keys to be strings
            MRSinMRS = {str(k): str(v[0]) if isinstance(v, list) and len(v) == 1 else v for k, v in
                        dict(MRSinMRS).items()}
            miox_reader.protocol_fallback(MRSinMRS)

            # NIfTI-MRS stores times in seconds; BasisREMY works in
            # milliseconds like every vendor reader above.
            for key in ('EchoTime', 'RepetitionTime', 'InversionTime', 'MixingTime'):
                if key in MRSinMRS:
                    try:
                        MRSinMRS[key] = float(MRSinMRS[key]) * 1e3
                    except (TypeError, ValueError):
                        pass

            # The point count and the dwell time live in the image, not in the header
            # extension (which may or may not repeat the spectral width).
            try:
                from nifti_mrs.nifti_mrs import NIFTI_MRS
                image = NIFTI_MRS(import_fpath)
                MRSinMRS.setdefault('NumberOfDatapoints', int(image.shape[3]))
                MRSinMRS.setdefault('SpectralWidth', 1.0 / float(image.dwelltime))
            except Exception:
                pass
            MRSinMRS.update(self._nifti_voxel_and_averages(import_fpath))

            vendor_selection = 'NIfTI'
        else:
            raise ValueError(f'Unknown file format {suf}! Valid formats are:'
                             f' .dat, .ima, .dcm, .rda, .spar, .7, bruker_method, bruker_2dseq, .nii, .nii.gz')

        # REMY's readers log a failure and return nothing: a blank sheet would hide it
        if not MRSinMRS:
            raise ValueError(f"No header could be read from {os.path.basename(import_fpath)}.")

        dtype_selection = suf.replace('.', '')  # remove dot if present
        # NIfTI (either suffix) uses the sidecar-JSON labels; a plain '.nii'
        # would otherwise look up a nonexistent 's2nlabel_nifti_nii' column
        # and silently lose every extracted parameter.
        if suf in ('.nii', '.nii.gz'): dtype_selection = 'json'

        # sequence-design values the header holds (mixing time, editing, RF pulses)
        design = design_fields.extract(MRSinMRS, vendor_selection, dtype_selection)
        MRSinMRS.pop('_ascconv', None)
        pulseq = MRSinMRS.pop(miox_reader.PULSEQ, None)

        # check for missing MRSinMRS Values that might have different names across versions
        field_done = False
        try:
            MRSinMRS = self.Table.table_clean(vendor_selection, dtype_selection, MRSinMRS)
            field_done = bool(MRSinMRS.get('Nucleus'))
        except Exception as e:
            print(f"Warning: table_clean failed: {e}")
        if not field_done:
            # REMY turns the header frequency into tesla only for a nucleus it knows: otherwise
            # 'FieldStrength' still holds a frequency (400 'T' for a 9.4 T Bruker scan). Blank;
            # a header frequency (Center Freq) gives the field below where there is one.
            MRSinMRS.pop('FieldStrength', None)

        # populate MRS Table
        try:
            self.Table.populate(vendor_selection, dtype_selection, MRSinMRS)
        except Exception as e:
            print(f"Warning: populate table failed: {e}")

        # get unform MRSinMRS table
        MRSinMRS_unif = self.flatten_mrsinmrs_table(self.Table.MRSinMRS_Table)

        # extend with more info
        MRSinMRS_unif.update(self.extract_more(MRSinMRS, vendor_selection, dtype_selection))

        # Frequency and field as one consistent pair (frequency primary; REMY
        # rounds B0 to two decimals). See core/field.py.
        MRSinMRS_unif.update(reconcile_field(MRSinMRS_unif))

        # Protocol names that name no sequence: add what the header or the REMY
        # table knows, so the backends' sequence parsers see it.
        MRSinMRS_unif.update(self.resolve_protocol(MRSinMRS_unif, MRSinMRS, vendor_selection))
        MRSinMRS_unif.update(design)
        if pulseq:
            MRSinMRS_unif[miox_reader.PULSEQ] = pulseq

        # Cache for later backend switches
        self._last_mrsinmrs = MRSinMRS_unif

        return MRSinMRS_unif

    # protocol names whose sequence is known from the REMY paper's table (Protocol
    # Description column) but not from the name itself; matched on the whole name
    _PROTOCOL_ALIASES = {
        'herc': 'HERCULES', 'herc_acc': 'HERCULES',          # GE / Siemens / Philips HERCULES
        'mrs_dacc': 'sLASER', 'mrs_hippo': 'sLASER',          # Philips 7 T customised sLASER
        'te31_csi': 'sLASER',                                 # Philips 7 T sLASER-localised MRSI (Dataset_38)
    }
    _GE_PSD_ALIASES = {'gaba': 'MEGA-PRESS'}                  # GE MEGA-PRESS psd (Big GABA)
    # canonical sequence from a protocol name (first match wins); the product-name
    # patterns are the vendors' own: Siemens svs_se / svs_edit / eja_svs_mpress /
    # mslaser / csi_se, GE oslaser. (A fuller recogniser belongs to the loader project.)
    # CSI names its localisation (csi_slaser, csi_se, csi_fid): the basis of a CSI is that
    # of its localising sequence, phase encoding does not change the spin response.
    # 'mega' / 'mpress' only at the start of a word: not inside 'omega' / 'compressed'
    _SEQUENCE_PATTERNS = (
        ('MEGA-sLASER', r'(?=.*(?<![a-z])mega)(?=.*(slaser|semi.?laser))|mslaser'),
        ('HERMES', r'hermes'), ('HERCULES', r'hercules'),
        ('MEGA-PRESS', r'(?<![a-z])mega|(?<![a-z])mpress|meshcher|svs_edit'),
        ('sLASER', r'slaser|semi.?laser'),
        ('LASER', r'(?<!s)laser'), ('SPECIAL', r'special'), ('ISIS', r'isis'),
        ('STEAM', r'steam'), ('PRESS', r'(?<!sup)press|svs_se'),   # not 'unsuppressed'
        ('Spin Echo', r'spin.?echo|unedited|csi_se'), ('Pulse-acquire', r'csi.?fid'),
    )

    @classmethod
    def _canonical(cls, text):
        t = str(text or '').lower()
        return next((name for name, pat in cls._SEQUENCE_PATTERNS if re.search(pat, t)), None)

    @classmethod
    def resolve_protocol(cls, unif, raw, vendor):
        """'Protocol' with the sequence appended when the name does not spell it out.

        Vendor product names (Siemens svs_se, eja_svs_mpress ...) get their
        canonical sequence appended so every backend's parser sees it; a name that
        already spells it (GE oslaser) is left as it is. GE
        P-files whose psd name says nothing ('hbcd') use the series description
        (rhs_se_desc: 'PRESS HBCD', 'HERCULES HBCD'); Bruker methods that name no
        sequence (Bruker:CSI) use the method's LocalizationMode (Voxel_PRESS,
        Voxel_STEAM, Slice_FID); then the alias tables from the REMY table. The
        header's own name is kept in 'Protocol (header)'. PROBE-P is left alone:
        GE runs MEGA under it too.
        """
        proto = unif.get('Protocol')
        if proto in (None, '') or str(proto).lower() == 'nan':
            return {}
        p = str(proto).strip()
        low = p.lower()
        hint = cls._canonical(low)
        if hint is not None:
            return {} if hint.lower() in low else {'Protocol': f'{p} ({hint})', 'Protocol (header)': p}
        if vendor == 'GE':
            if 'probe-p' in low:                    # whatever its series description says
                return {}
            desc = raw.get('rhs_se_desc', '')
            desc = desc.decode(errors='ignore') if isinstance(desc, bytes) else str(desc or '')
            if cls._canonical(desc):
                hint = desc.strip()
            elif low in cls._GE_PSD_ALIASES:
                hint = cls._GE_PSD_ALIASES[low]
        elif vendor == 'Bruker':
            loc = str(raw.get('$LocalizationMode') or '').strip('; ').lower()
            hint = cls._canonical(loc) or ('Pulse-acquire' if 'fid' in loc else None)
        if hint is None:
            hint = cls._PROTOCOL_ALIASES.get(low)
        if hint is None:
            return {}
        return {'Protocol': f'{p} ({hint})', 'Protocol (header)': p}

    def load_sequence(self, seq_path):
        # Fill the sheet from a Pulseq (.seq) file of the acquisition: switch to the
        # FID-A shaped backend for its sequence (PRESS / semi-LASER / STEAM / MEGA-PRESS)
        # and take TE, the PRESS echo split, STEAM's TM, the shaped waveforms, their
        # durations, flip angle, slabs, MEGA's editing frequencies and the readout from the
        # file. B0 and the rest stay as read from the data header.
        from basisremy.core import pulseq
        info = pulseq.read_seq(seq_path)
        self.set_backend(pulseq.BACKENDS[pulseq.sequence_type(info)])
        _, params = pulseq.sheet_params(seq_path, self.backend.ensure_workdir(),
                                        bfield=self.backend.mandatory_params.get('Bfield'))
        self.backend.mandatory_params.update(params)
        return params

    @staticmethod
    def _freq_mhz(value):
        # Normalize a spectrometer frequency to MHz ('Center Freq' is MHz
        # everywhere in BasisREMY). Headers store Hz (e.g. 127736713) or
        # MHz (e.g. 127.7); non-numeric values pass through unchanged.
        if isinstance(value, list) and value:
            value = value[0]
        try:
            v = float(value)
        except (TypeError, ValueError):
            return value
        return v / 1e6 if v > 1e6 else v

    @staticmethod
    def _nifti_voxel_and_averages(fpath):
        # Voxel size and averages are not in the NIfTI-MRS header extension
        # but in the image: the spatial pixdims (mm), assigned to LR / AP / CC
        # by the affine's axis codes, and the length of the DIM_DYN dimension
        # (the transients stored). No DIM_DYN: averages stay blank.
        out = {}
        try:
            import nibabel as nib
            from nifti_mrs.nifti_mrs import NIFTI_MRS
            img = nib.load(fpath)
            axis = {'L': 'lr_size', 'R': 'lr_size', 'A': 'ap_size', 'P': 'ap_size',
                    'S': 'cc_size', 'I': 'cc_size'}
            for code, size in zip(nib.aff2axcodes(img.affine), img.header.get_zooms()[:3]):
                out[axis[code]] = round(float(size), 6)
            mrs = NIFTI_MRS(fpath)
            if 'DIM_DYN' in mrs.dim_tags:
                out['averages'] = int(mrs.shape[4 + mrs.dim_tags.index('DIM_DYN')])
        except Exception:
            pass
        return out

    def extract_more(self, MRSinMRS, vendor, dtype):
        # extract additional information from the raw MRSinMRS dict if possible
        add_info = {}

        if vendor == 'Philips':
            if dtype == 'spar': # Philips SPAR specific
                if 'synthesizer_frequency' in MRSinMRS:
                    add_info['Center Freq'] = self._freq_mhz(MRSinMRS['synthesizer_frequency'])

        elif vendor == 'Siemens':
            # can be 'lFrequency', 'Frequency', 'SpectrometerFrequency', 'MRFrequency'
            if 'lFrequency' in MRSinMRS:
                add_info['Center Freq'] = self._freq_mhz(MRSinMRS['lFrequency'])
            elif 'Frequency' in MRSinMRS:
                add_info['Center Freq'] = self._freq_mhz(MRSinMRS['Frequency'])
            elif 'SpectrometerFrequency' in MRSinMRS:
                add_info['Center Freq'] = self._freq_mhz(MRSinMRS['SpectrometerFrequency'])
            elif 'MRFrequency' in MRSinMRS:
                add_info['Center Freq'] = self._freq_mhz(MRSinMRS['MRFrequency'])
            if MRSinMRS.get('RFPulseNames'):  # twix only
                add_info['RFPulseNames'] = MRSinMRS['RFPulseNames']

        elif vendor == 'GE':
            if dtype == '7': # GE Pfile specific
                if 'rhr_rh_ps_mps_freq' in MRSinMRS:
                    # Pfiles store the frequency in 0.1 Hz units (≈1.28e9 at 3T)
                    freq = MRSinMRS['rhr_rh_ps_mps_freq']
                    try:
                        f = float(freq)
                        add_info['Center Freq'] = f / 1e7 if f > 1e8 else self._freq_mhz(f)
                    except (TypeError, ValueError):
                        pass

        elif vendor == 'Bruker':
            pass

        elif vendor == 'NIfTI':
            # SpectrometerFrequency is already MHz per the NIfTI-MRS spec
            # (and may be a list); ExcitationFlipAngle is optional.
            if 'SpectrometerFrequency' in MRSinMRS:
                add_info['Center Freq'] = self._freq_mhz(MRSinMRS['SpectrometerFrequency'])
            if 'ExcitationFlipAngle' in MRSinMRS:
                add_info['ExcitationFlipAngle'] = MRSinMRS['ExcitationFlipAngle']

        return add_info

    def flatten_mrsinmrs_table(self, df):
        flat_dict = {}

        # iterate over all rows
        for idx, row in df.iterrows():
            key = str(row['Generic']).strip()  # lower-level key
            val = row['Values']

            # skip empty keys
            if key != '' and key != 'nan':
                # if value is bytes, decode
                if isinstance(val, bytes):
                    val = val.decode(errors='ignore')
                flat_dict[key] = val

        return flat_dict
