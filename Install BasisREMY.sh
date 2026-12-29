#!/bin/sh
####################################################################################################
#                                       Install BasisREMY.sh                                       #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 2026-12-24                                                                              #
#                                                                                                  #
# Purpose: BasisREMY on Linux by one command (sh "Install BasisREMY.sh" in this folder): an        #
#          environment of its own under ~/.basisremy with Python, Octave, its compilers and R      #
#          (environment.yml), BasisREMY from this folder in it, the engines' code, and the GUI in  #
#          the app menu. Nothing else on the machine is touched, and no sudo is asked. Docker is   #
#          not needed; BasisREMY uses it only where these runtimes fail. Run again, it installs    #
#          anew.                                                                                   #
#                                                                                                  #
####################################################################################################
set -eu
trap '[ $? -eq 0 ] || echo "
The installation stopped; the lines above say where. Run this file again to retry."' EXIT

cd "$(dirname "$0")"
HOME_BASISREMY="${BASISREMY_HOME:-$HOME/.basisremy}"
MAMBA="$HOME_BASISREMY/bin/micromamba"
ENVIRONMENT="$HOME_BASISREMY/env"
CONTROL=4.3.0                       # Octave's packages as in basisremy/docker/dockerfile's Debian
SIGNAL=1.4.9
SPANT=$(sed -n "s/^SPANT_VERSION = '\(.*\)'/\1/p" basisremy/core/spant_manager.py)
run() { "$MAMBA" run --root-prefix "$HOME_BASISREMY/micromamba" --prefix "$ENVIRONMENT" "$@"; }

echo "1/7  micromamba, which fetches the environment"
case "$(uname -m)" in aarch64|arm64) PLATFORM=linux-aarch64 ;; *) PLATFORM=linux-64 ;; esac
mkdir -p "$HOME_BASISREMY/bin"
curl -fL --progress-bar -o "$MAMBA" \
    "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-$PLATFORM"
chmod +x "$MAMBA"

echo "2/7  Python, Octave and R, into $ENVIRONMENT"
"$MAMBA" create --yes --root-prefix "$HOME_BASISREMY/micromamba" --prefix "$ENVIRONMENT" \
    --file environment.yml

echo "3/7  Octave's control $CONTROL and signal $SIGNAL packages, built by Octave"
run octave-cli --no-gui --quiet --eval "
    pkg install -global https://github.com/gnu-octave/pkg-control/releases/download/control-$CONTROL/control-$CONTROL.tar.gz
    pkg install -global https://github.com/gnu-octave/octave-signal/releases/download/$SIGNAL/signal-$SIGNAL.tar.gz
    pkg load signal control
    assert(strcmp(pkg('list', 'control'){1}.version, '$CONTROL'))
    assert(strcmp(pkg('list', 'signal'){1}.version, '$SIGNAL'))"

echo "4/7  spant $SPANT, built by R"
run Rscript -e "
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
BasisREMY is installed: open it from the app menu, or in a terminal with
  ${XDG_DATA_HOME:-$HOME/.local/share}/basisremy/basisremy
(add --browser on a server without a display, and reach it through SSH port forwarding)."
