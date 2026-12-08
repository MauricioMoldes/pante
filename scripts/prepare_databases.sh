#!/bin/sh
# Download and prepare every database PanTE needs, on an online machine
# (HP Z640). The cluster is offline, so the pipeline never downloads.
#
# Usage: sh scripts/prepare_databases.sh <outdir> [seed|full]
#   seed (default): Pfam seed alignments via the InterPro API (small)
#   full          : Pfam full alignments extracted from Pfam-A.full.gz (large
#                   download; the per-family "full" API endpoint no longer works)
#
# Produces:
#   <outdir>/rfam/Rfam.cm  Rfam.clanin  rfam2go  VERSION
#   <outdir>/pfam/PFxxxxx.stk  (one per id in data/pfam_ids.txt)  + missing.txt
#   <outdir>/gydb/*.sto        (if gydb.org is still reachable)
#   <outdir>/SHA256SUMS
#
# The species library for --rm_species_lib (curated Dfam Homo sapiens) is
# exported from the container with famdb.py; see the end of this script.

set -eu

OUT=${1:?usage: prepare_databases.sh <outdir> [seed|full]}
PFAM_ALN=${2:-seed}

HERE=$(cd "$(dirname "$0")" && pwd)
IDS="${HERE}/../data/pfam_ids.txt"

RFAM_URL=https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT
INTERPRO_URL=https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam
PFAM_FULL_URL=https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.full.gz
# GyDB moved the zip from /gydbModules/collection/... (404 by Dec 2026). Layout is
# unchanged: GyDB_collection/alignments/*.sto (131 Stockholm files, no #=GF AC lines)
GYDB_URL=https://gydb.org/extensions/Collection/collection/db/GyDB_collection.zip

mkdir -p "${OUT}/rfam" "${OUT}/pfam" "${OUT}/gydb"

# fetch URL DEST : resumable, skips files already downloaded
fetch() {
  if [ -s "$2" ]; then
    echo "  have $2"
    return 0
  fi
  echo "  get  $1"
  curl -fL --retry 5 --retry-delay 10 --retry-connrefused --retry-all-errors -C - -o "$2.part" "$1" && mv "$2.part" "$2"
}


echo "== Rfam"
fetch "${RFAM_URL}/Rfam.cm.gz"      "${OUT}/rfam/Rfam.cm.gz"
fetch "${RFAM_URL}/Rfam.clanin"     "${OUT}/rfam/Rfam.clanin"
fetch "${RFAM_URL}/rfam2go/rfam2go" "${OUT}/rfam/rfam2go"
fetch "${RFAM_URL}/README"          "${OUT}/rfam/README"
[ -s "${OUT}/rfam/Rfam.cm" ] || gzip -dc "${OUT}/rfam/Rfam.cm.gz" > "${OUT}/rfam/Rfam.cm"
grep -m1 -iE 'release|version' "${OUT}/rfam/README" > "${OUT}/rfam/VERSION" || true
echo "  $(cat "${OUT}/rfam/VERSION" 2>/dev/null)"


echo "== Pfam (${PFAM_ALN} alignments, $(grep -c . "${IDS}") ids)"
: > "${OUT}/pfam/missing.txt"

if [ "${PFAM_ALN}" = "seed" ]; then
  while read -r id; do
    [ -n "${id}" ] || continue
    dest="${OUT}/pfam/${id}.stk"
    [ -s "${dest}" ] && continue
    if curl -fsL --retry 5 --retry-delay 10 --retry-connrefused --retry-all-errors -o "${dest}.part" "${INTERPRO_URL}/${id}/?annotation=alignment:seed&download" \
       && [ -s "${dest}.part" ]; then
      # The API returns gzipped Stockholm; accept plain text too
      if gzip -t "${dest}.part" 2>/dev/null; then
        gzip -dc "${dest}.part" > "${dest}"
        rm -f "${dest}.part"
      else
        mv "${dest}.part" "${dest}"
      fi
    else
      rm -f "${dest}.part"
      echo "${id}" >> "${OUT}/pfam/missing.txt"
    fi
  done < "${IDS}"

elif [ "${PFAM_ALN}" = "full" ]; then
  fetch "${PFAM_FULL_URL}" "${OUT}/pfam/Pfam-A.full.gz"
  # Stream through the archive once; write each wanted family to its own file.
  # A block's accession (#=GF AC) comes before its sequences, so blocks are
  # buffered only until the AC line.
  gzip -dc "${OUT}/pfam/Pfam-A.full.gz" \
  | LC_ALL=C awk -v ids="$(tr '\n' ' ' < "${IDS}")" -v dir="${OUT}/pfam" '
      BEGIN { n = split(ids, a, " "); for (i = 1; i <= n; i++) want[a[i]] = 1 }
      /^# STOCKHOLM/ { head = $0 ORS; out = ""; decided = 0; next }
      !decided && /^#=GF AC/ {
        acc = $3; sub(/\..*/, "", acc)
        decided = 1
        if (acc in want) { out = dir "/" acc ".stk"; printf "%s", head > out; found[acc] = 1 }
      }
      !decided { head = head $0 ORS; next }
      out != "" { print > out }
      /^\/\/$/ { if (out != "") close(out); out = ""; decided = 0 }
      END { for (k in want) if (!(k in found)) print k > (dir "/missing.txt") }
    '
else
  echo "second argument must be seed or full" >&2
  exit 1
fi

n_ok=$(ls "${OUT}"/pfam/PF*.stk 2>/dev/null | wc -l)
n_miss=$(grep -c . "${OUT}/pfam/missing.txt" || true)
echo "  ${n_ok} families written, ${n_miss} missing (retired or renamed ids, see pfam/missing.txt)"


echo "== GyDB"
if fetch "${GYDB_URL}" "${OUT}/gydb/GyDB_collection.zip" 2>/dev/null; then
  ( cd "${OUT}/gydb" \
    && unzip -oq GyDB_collection.zip \
    && for f in GyDB*/alignments/*.sto; do mv "$f" .; done \
    && rm -rf GyDB*/ )
  echo "  $(ls "${OUT}"/gydb/*.sto 2>/dev/null | wc -l) alignments"
else
  rm -f "${OUT}/gydb/GyDB_collection.zip.part"
  echo "  gydb.org not reachable: run without --gypsydb (Pfam + PanTE families still cover LTR domains)"
fi


echo "== checksums"
( cd "${OUT}" && find . -type f ! -name SHA256SUMS ! -name '*.gz' -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
echo "  ${OUT}/SHA256SUMS"

cat <<EOF

== species library for --rm_species_lib
Export the curated Dfam 4.0 Homo sapiens library from the PanTE image
(dfam/tetools 2.01 ships curated Dfam 4.0), or reuse the one you exported
for the T2T RepeatMasker run:

  singularity exec containers/singularity/pante_0.2.0.sif \\
    famdb.py -i /opt/RepeatMasker/Libraries/famdb families \\
      --format fasta_name --ancestors --descendants --curated \\
      --include-class-in-name 'Homo sapiens' \\
    > ${OUT}/dfam40_homo_sapiens_curated.fa

(check the flags with: famdb.py -i /opt/RepeatMasker/Libraries/famdb families --help)
EOF
