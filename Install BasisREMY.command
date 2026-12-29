#!/bin/sh
####################################################################################################
#                                    Install BasisREMY.command                                     #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 2026-12-23                                                                              #
#                                                                                                  #
# Purpose: BasisREMY on a Mac by a double-click: an environment of its own under ~/.basisremy with #
#          Python, Octave and R (environment.yml), BasisREMY from this folder in it, the engines'  #
#          code, and the GUI as an app in Applications. Nothing else on the Mac is touched, and no #
#          password is asked. Docker is not needed; BasisREMY uses it only where these runtimes    #
#          fail. Run again, it installs anew.                                                      #
#                                                                                                  #
####################################################################################################
set -eu
trap '[ $? -eq 0 ] || echo "
The installation stopped; the lines above say where. Open this file again to retry."' EXIT

cd "$(dirname "$0")"
HOME_BASISREMY="${BASISREMY_HOME:-$HOME/.basisremy}"
MAMBA="$HOME_BASISREMY/bin/micromamba"
ENVIRONMENT="$HOME_BASISREMY/env"
CONTROL=4.3.0                       # Octave's packages as in basisremy/docker/dockerfile's Debian
SIGNAL=1.4.9
SPANT=$(sed -n "s/^SPANT_VERSION = '\(.*\)'/\1/p" basisremy/core/spant_manager.py)
run() { "$MAMBA" run --root-prefix "$HOME_BASISREMY/micromamba" --prefix "$ENVIRONMENT" "$@"; }

# Octave builds its packages and R builds spant: both need Apple's compilers' headers
if ! xcode-select -p > /dev/null 2>&1; then
    echo "BasisREMY needs Apple's Command Line Tools. macOS asks to install them now:"
    echo "choose Install, and open this file again once that is done."
    xcode-select --install
    exit 1
fi

echo "1/7  micromamba, which fetches the environment"
case "$(uname -m)" in arm64) PLATFORM=osx-arm64 ;; *) PLATFORM=osx-64 ;; esac
mkdir -p "$HOME_BASISREMY/bin"
curl -fL --progress-bar -o "$MAMBA" \
    "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-$PLATFORM"
chmod +x "$MAMBA"

echo "2/7  Python, Octave and R, into $ENVIRONMENT"
# with clang's activation packages (CC, CXX, their flags and the SDK), which conda-forge's
# compilers no longer bring: without them mkoctfile takes its own flags, cut off as below
"$MAMBA" create --yes --root-prefix "$HOME_BASISREMY/micromamba" --prefix "$ENVIRONMENT" \
    --file environment.yml "clang_$PLATFORM" "clangxx_$PLATFORM"

echo "3/7  Octave's control $CONTROL and signal $SIGNAL packages, built by Octave"
# conda-forge's macOS Octave keeps NUL bytes after its Fortran flags, which cut mkoctfile's
# commands off before the file name: the flags without them, which mkoctfile takes from here
run env FFLAGS="$(run mkoctfile -p FFLAGS 2>/dev/null)" octave-cli --no-gui --quiet --eval "
    pkg install -global https://github.com/gnu-octave/pkg-control/releases/download/control-$CONTROL/control-$CONTROL.tar.gz
    pkg install -global https://github.com/gnu-octave/octave-signal/releases/download/$SIGNAL/signal-$SIGNAL.tar.gz
    pkg load signal control
    assert(strcmp(pkg('list', 'control'){1}.version, '$CONTROL'))
    assert(strcmp(pkg('list', 'signal'){1}.version, '$SIGNAL'))"

echo "4/7  spant $SPANT, built by R (a few minutes)"
# conda's R links Fortran from the folder of the gfortran it was built with, which a newer
# gfortran names otherwise: the folder this environment has, in its place
GFORTRAN="$(basename "$(ls -d "$ENVIRONMENT"/lib/gcc/*/*)")"
run R CMD config FLIBS | sed "s|\\(/lib/gcc/[^/]*\\)/[^ ]*|\\1/$GFORTRAN|; s|^|FLIBS = |" \
    > "$HOME_BASISREMY/Makevars"
R_MAKEVARS_USER="$HOME_BASISREMY/Makevars" run Rscript -e "
    remotes::install_version('spant', version = '$SPANT', upgrade = 'never',
                             repos = 'https://cloud.r-project.org')
    stopifnot(packageVersion('spant') == '$SPANT')"     # R warns where a build fails; this stops

echo "5/7  BasisREMY"
run pip install .

echo "6/7  the engines' code, at the versions BasisREMY pins"
run basisremy --fetch-engines || echo "
Not all of it could be fetched (see above): BasisREMY fetches the rest when it is first used."

echo "7/7  the app"
run basisremy --install-shortcut
run basisremy --check

echo "
BasisREMY is installed: open it from Applications, as any app."
