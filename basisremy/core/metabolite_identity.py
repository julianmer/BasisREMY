####################################################################################################
#                                     metabolite_identity.py                                       #
####################################################################################################
#                                                                                                  #
# Purpose: Say when two backend-native metabolite names mean the same compound, so a selection     #
#          made under one backend carries over to the next one. Nothing is renamed: engines and    #
#          exports keep their native keys; this table is only consulted when a selection moves     #
#          between backends (and can later back a uniform display naming).                         #
#                                                                                                  #
#          Rules:                                                                                  #
#            * names that differ only in case are one compound (spant writes 'naa', 'pcr', …);     #
#            * the explicit groups below join the remaining synonyms ('Ins' ≡ 'mI' ≡ 'ins');       #
#            * variant spin systems are NOT merged with their parent: 'GABA_gov', 'GSH_v2',        #
#              'Tau_govind', spant's '*_rt' / 'a_glc' / 'b_glc' / 'naa2', and FID-A's lumped       #
#              'Lip' versus spant's 'lip09'… stay separate entries;                                #
#            * a name that means another compound in one engine follows that engine: 'Ace' is      #
#              acetone in MRSCloud and spant, acetate elsewhere (see _ENGINE_IDENTITY).            #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

from collections.abc import Iterable

# Synonyms across the shipped backends (FID-A / FSL-MRS / Vespa / CustomSLaser share the
# first spelling, MRSCloud the second where present, spant the lower-case one).
IDENTITY_GROUPS = (
    ("Ins", "mI", "ins"),        # myo-inositol
    ("Scyllo", "sI", "sins"),    # scyllo-inositol
    ("PE", "peth"),              # phosphorylethanolamine
    ("bHG", "2hg"),              # 2-hydroxyglutarate
    ("Ch", "cho"),               # choline
)

_IDENTITY = {name.lower(): group[0].lower() for group in IDENTITY_GROUPS for name in group}

# Names that mean another compound in one engine, by the backend's category (lower-case name ->
# identity). Read from the engines' own spin systems: 'Ace' resonates at 2.22 ppm in MRSCloud
# and spant (acetone, 'acn' here) and at 1.90 ppm in FID-A, FSL-MRS, and BasisSetSimulation
# (acetate); MRSCloud's acetate is 'AcO'.
_ENGINE_IDENTITY = {
    'MRSCloud': {'ace': 'acn', 'aco': 'ace'},
    'Spant': {'ace': 'acn'},
}


def metabolite_identity(name: str, engine: "str | None" = None) -> str:
    """Identity of a native metabolite name (lower-case key), the same for every backend.
    `engine` is the category of the backend the name belongs to."""
    key = str(name).lower()
    own = _ENGINE_IDENTITY.get(engine, {}).get(key)
    return own if own is not None else _IDENTITY.get(key, key)


def same_metabolite(a: str, b: str) -> bool:
    return metabolite_identity(a) == metabolite_identity(b)


def translate_metabolites(names: Iterable[str], target_keys: Iterable[str],
                          source: "str | None" = None, target: "str | None" = None) -> list[str]:
    """Map native names of one backend onto the native keys of another.

    Names without a counterpart in `target_keys` are dropped; the order of
    `names` is kept. `source` and `target` are the two backends' categories.
    """
    by_identity = {metabolite_identity(k, target): k for k in target_keys}
    out = []
    for name in names:
        key = by_identity.get(metabolite_identity(name, source))
        if key is not None and key not in out:
            out.append(key)
    return out
