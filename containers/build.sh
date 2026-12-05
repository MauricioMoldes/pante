#!/bin/sh
# Build the PanTE image on an online machine (HP Z640) and convert it to a
# Singularity/Apptainer .sif for the offline cluster.
#
# Usage: sh containers/build.sh [version] [tetools_tag]
#   defaults: version=0.2.0, tetools_tag=2.01
#
# Produces in containers/singularity/:
#   pante_<version>.sif
#   pante_<version>.sif.sha256
#   pante_<version>.environment.lock.txt   (exact conda package versions)

set -eu

VERSION=${1:-0.2.0}
TETOOLS_TAG=${2:-2.01}
TAG="pante:${VERSION}"

HERE=$(cd "$(dirname "$0")" && pwd)
OUT="${HERE}/singularity"
mkdir -p "${OUT}"

if command -v apptainer >/dev/null 2>&1; then SING=apptainer
elif command -v singularity >/dev/null 2>&1; then SING=singularity
else echo "need apptainer or singularity to build the .sif" >&2; exit 1
fi

echo "== docker build ${TAG} (dfam/tetools:${TETOOLS_TAG})"
docker build \
  --build-arg TETOOLS_TAG="${TETOOLS_TAG}" \
  -t "${TAG}" \
  "${HERE}"

echo "== lock file"
docker run --rm "${TAG}" cat /opt/pante/environment.lock.txt \
  > "${OUT}/pante_${VERSION}.environment.lock.txt"

echo "== docker save -> ${SING} build"
ARCHIVE="${OUT}/pante_${VERSION}.docker.tar"
docker save -o "${ARCHIVE}" "${TAG}"
"${SING}" build --force "${OUT}/pante_${VERSION}.sif" "docker-archive://${ARCHIVE}"
rm -f "${ARCHIVE}"

echo "== smoke test inside the .sif"
"${SING}" exec "${OUT}/pante_${VERSION}.sif" sh /opt/pante/smoke_test.sh

( cd "${OUT}" && sha256sum "pante_${VERSION}.sif" > "pante_${VERSION}.sif.sha256" )

echo "== done"
ls -lh "${OUT}"
