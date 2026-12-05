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
check miteFinder        sh -c 'test -x "$(command -v miteFinder)" && test -s "${MITEFINDER_PROFILE}" && echo miteFinder ok'
check EAHelitron        sh -c 'EAHelitron 2>&1 | head -5; command -v EAHelitron'
check gawk              gawk --version
check perl-system       sh -c 'perl -e "use Text::Soundex; use JSON; print qq(perl \$^V\n)"'

if [ "$fail" -ne 0 ]; then
  echo "== smoke test FAILED =="
  exit 1
fi
echo "== all tools present =="
