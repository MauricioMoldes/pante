#!/bin/sh
# Check that every tool PanTE calls is present and runs.
# Runs at the end of the Docker build, and can be run on any built image:
#   singularity exec pante.sif sh /opt/pante/smoke_test.sh

fail=0

check() {  # name, command...
  name=$1; shift
  if out=$("$@" 2>&1); then
    printf '  ok    %-22s %s\n' "$name" "$(printf '%s\n' "$out" | grep -m1 -iE '[0-9]+\.[0-9]+' | cut -c1-60)"
  else
    printf '  FAIL  %-22s (%s)\n' "$name" "$*"
    fail=1
  fi
}

# A small random genome, so tools that only print usage on --help are really run
T=$(mktemp -d)
printf '>s1\n' > "$T/t.fa"
awk 'BEGIN { srand(1); for (i = 0; i < 2000; i++) { printf "%s", substr("ACGT", int(rand() * 4) + 1, 1); if (i % 60 == 59) print "" } print "" }' >> "$T/t.fa"

echo "== PanTE container tools =="
check RepeatMasker      RepeatMasker -v
check RepeatModeler     sh -c 'RepeatModeler -version 2>&1 || RepeatModeler 2>&1 | head -3'
check RepeatClassifier  sh -c 'command -v RepeatClassifier'
check BuildDatabase     sh -c 'command -v BuildDatabase'
check famdb             famdb.py --help
check rmblastn          rmblastn -version
check genometools       gt -version
check tRNAscan-SE       sh -c 'tRNAscan-SE -h 2>&1 | head -3'
check infernal          cmscan -h
check mmseqs            sh -c 'mmseqs version'
check vsearch           vsearch --version
check bedtools          bedtools --version
check python            python3 -c 'import Bio, intervaltree, gffpal; print("biopython", Bio.__version__)'
check gffpal            gffpal --help
check R-DECIPHER        Rscript -e 'suppressMessages(library(DECIPHER)); library(optparse); cat("DECIPHER", as.character(packageVersion("DECIPHER")), "\n")'
check miteFinder        sh -c "cd '$T' && miteFinder -input t.fa -output mite.fa -pattern_scoring \"\$MITEFINDER_PROFILE\" -threshold 0.5 > /dev/null && echo 'ran on test genome'"
check EAHelitron        sh -c "cd '$T' && EAHelitron -o eah t.fa > /dev/null && test -e eah.5.fa && echo 'ran on test genome'"
check gawk              gawk --version
check perl-system       sh -c 'perl -e "use Text::Soundex; use JSON; print qq(perl \$^V\n)"'

rm -rf "$T"

if [ "$fail" -ne 0 ]; then
  echo "== smoke test FAILED =="
  exit 1
fi
echo "== all tools present =="
