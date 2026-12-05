#!/bin/sh
# Pack everything the offline cluster needs into one tarball (run on the Z640).
#
# Usage: sh scripts/make_offline_bundle.sh <databases_dir> <bundle_dir> [--with-jre]
#
# Bundle layout (unpack on the cluster under /ngc/projects2/gm/people/mauqua/):
#   pante_bundle/
#     pante/                 pipeline (git archive of HEAD)
#     pante_<ver>.sif        container
#     databases/             output of prepare_databases.sh
#     bin/nextflow           self-contained Nextflow (no internet needed)
#     jre/                   Java 21 runtime (only with --with-jre)
#     SHA256SUMS
#
# Transfer: the tarball + its .sha256, then on the cluster:
#   sha256sum -c pante_bundle.tar.sha256 && tar tvf pante_bundle.tar > /dev/null && tar xf pante_bundle.tar

set -eu

DBS=${1:?usage: make_offline_bundle.sh <databases_dir> <bundle_dir> [--with-jre]}
DEST=${2:?usage: make_offline_bundle.sh <databases_dir> <bundle_dir> [--with-jre]}
WITH_JRE=${3:-}

NXF_VERSION=25.10.2
VERSION=0.2.0

HERE=$(cd "$(dirname "$0")/.." && pwd)
SIF="${HERE}/containers/singularity/pante_${VERSION}.sif"
B="${DEST}/pante_bundle"

[ -s "${SIF}" ] || { echo "missing ${SIF}: run containers/build.sh first" >&2; exit 1; }
[ -s "${DBS}/SHA256SUMS" ] || { echo "missing ${DBS}/SHA256SUMS: run scripts/prepare_databases.sh first" >&2; exit 1; }

mkdir -p "${B}/bin"

echo "== pipeline (git HEAD $(git -C "${HERE}" rev-parse --short HEAD))"
rm -rf "${B}/pante"
mkdir -p "${B}/pante"
git -C "${HERE}" archive --format=tar HEAD | tar -x -C "${B}/pante"
git -C "${HERE}" rev-parse HEAD > "${B}/pante/GIT_COMMIT"

echo "== container"
cp "${SIF}" "${B}/"

echo "== databases"
rm -rf "${B}/databases"
mkdir -p "${B}/databases"
( cd "${DBS}" && find . -type f ! -name '*.gz' ! -name '*.part' -print0 | xargs -0 -I {} cp --parents {} "${B}/databases/" )

echo "== nextflow ${NXF_VERSION} (dist, offline-capable)"
if [ ! -s "${B}/bin/nextflow" ]; then
  curl -fL -o "${B}/bin/nextflow" \
    "https://github.com/nextflow-io/nextflow/releases/download/v${NXF_VERSION}/nextflow-${NXF_VERSION}-dist"
  chmod 755 "${B}/bin/nextflow"
fi

if [ "${WITH_JRE}" = "--with-jre" ] && [ ! -d "${B}/jre" ]; then
  echo "== Java 21 runtime (Temurin)"
  curl -fL -o "${DEST}/jre.tar.gz" \
    "https://api.adoptium.net/v3/binary/latest/21/ga/linux/x64/jre/hotspot/normal/eclipse"
  mkdir -p "${B}/jre"
  tar -xzf "${DEST}/jre.tar.gz" -C "${B}/jre" --strip-components=1
  rm -f "${DEST}/jre.tar.gz"
fi

echo "== checksums + tarball"
( cd "${B}" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
( cd "${DEST}" && tar -cf pante_bundle.tar pante_bundle && tar tvf pante_bundle.tar > /dev/null \
  && sha256sum pante_bundle.tar > pante_bundle.tar.sha256 )

ls -lh "${DEST}/pante_bundle.tar" "${DEST}/pante_bundle.tar.sha256"
