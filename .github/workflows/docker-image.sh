#!/bin/bash
# For docker-image.yml: writes the dockerfile of the image named in $1 (octave, spant or pygamma)
# to $RUNNER_TEMP/dockerfile and puts IMAGE, VERSION, ARCHS (the machines it is built for), CHECK
# (a command the built image must run) and PUBLISHED (yes where a push finds the version on the
# registry already) into the job's environment.
set -euo pipefail

manager() { python3 -c "import sys; sys.path.insert(0, '.'); from basisremy.core import $1_manager as m; print($2, end='')"; }
archs="amd64 arm64"
if [ "$1" = octave ]; then
  cp basisremy/docker/dockerfile "$RUNNER_TEMP/dockerfile"
  version=$(sed -n 's/^LABEL org.basisremy.octave-image="\(.*\)"$/\1/p' basisremy/docker/dockerfile)
  check='octave-cli --quiet --eval "pkg load signal control; disp(version())"'
elif [ "$1" = spant ]; then
  manager spant m._DOCKERFILE > "$RUNNER_TEMP/dockerfile"
  version=$(manager spant m.SPANT_VERSION)
  check="Rscript -e 'stopifnot(packageVersion(\"spant\") == \"$version\")'"
else
  manager pygamma m._DOCKERFILE > "$RUNNER_TEMP/dockerfile"
  version=$(manager pygamma m.PYGAMMA_VERSION)
  check="python -c 'import pygamma, numpy; from importlib.metadata import version as v; assert v(\"pygamma\") == \"$version\"'"
  archs="amd64"                 # PyGAMMA has wheels for Intel only; ARM machines emulate it
fi
test -n "$version"
image="ghcr.io/julianmer/basisremy-$1"

published=no
if [ "$2" = push ] && docker manifest inspect "$image:$version" > /dev/null 2>&1; then
  published=yes
  echo "$image:$version is published already: nothing to build"
fi

{
  echo "IMAGE=$image"
  echo "VERSION=$version"
  echo "ARCHS=$archs"
  echo "CHECK=$check"
  echo "PUBLISHED=$published"
} >> "$GITHUB_ENV"
