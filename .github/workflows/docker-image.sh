#!/bin/bash
# For docker-image.yml: writes the dockerfile of the image named in $1 (octave or spant) to
# $RUNNER_TEMP/dockerfile and puts IMAGE, VERSION, CHECK (a command the built image must run) and
# PUBLISHED (yes where a push finds the version on the registry already) into the job's environment.
set -euo pipefail

if [ "$1" = octave ]; then
  cp basisremy/docker/dockerfile "$RUNNER_TEMP/dockerfile"
  version=$(sed -n 's/^LABEL org.basisremy.octave-image="\(.*\)"$/\1/p' basisremy/docker/dockerfile)
  check='octave-cli --quiet --eval "pkg load signal control; disp(version())"'
else
  spant() { python3 -c "import sys; sys.path.insert(0, '.'); from basisremy.core import spant_manager as m; print($1, end='')"; }
  spant m._DOCKERFILE > "$RUNNER_TEMP/dockerfile"
  version=$(spant m.SPANT_VERSION)
  check="Rscript -e 'stopifnot(packageVersion(\"spant\") == \"$version\")'"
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
  echo "CHECK=$check"
  echo "PUBLISHED=$published"
} >> "$GITHUB_ENV"
