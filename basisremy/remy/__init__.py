"""Third-party module: ``MRSinMRS`` from the *mrs_in_mrs* project.

This subpackage contains a modified copy of ``MRSinMRS.py`` (and its
``MRSinMRS.csv`` data file) from:

    Project : mrs_in_mrs  (REMY)
    Author  : Aaron Gudmundson, PhD
    Source  : https://github.com/agudmundson/mrs_in_mrs
    License : BSD 3-Clause (see the ``LICENSE`` file in this directory)

It is bundled here so BasisREMY's data readers work from an installed copy
without fetching the upstream repository. All credit for the original code
belongs to its author. BasisREMY has changed both files since June 2026: a
headless tkinter stub, reader fixes and additions (Siemens IMA / XA DICOM /
RDA, Philips SPAR, GE P-file, NIfTI-MRS), table entries, and calls into
``design_fields`` for the sequence-design values a header holds; ``git log``
on these files lists every change.
"""
