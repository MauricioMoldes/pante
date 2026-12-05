# PanTE

A Nextflow pipeline that predicts and masks transposable elements (TEs) and
non-coding RNAs across a population of genomes.

Originally written by [Darcy Jones](https://github.com/darcyabjones/pante) (2019)
for fungal genomes. This fork brings it up to date (Nextflow DSL2, a single
modern container, offline-ready) and tunes it for human haplotype assemblies
such as HPRC.


## What it does

For each genome:

1. **ncRNAs**: tRNAscan-SE, and Infernal `cmscan` against Rfam.
2. **TE candidates**: RepeatModeler2, LTRharvest/LTRdigest, EAHelitron,
   MITE-Finder II, and MMseqs2 profile searches of TE protein domains
   (selected Pfam families, GyDB, PanTE's own protein families).

Then, across the population:

3. Combine the TE candidates (except LTRdigest, whose large nested elements
   merge unrelated families) and cluster them with vsearch.
4. Keep families that are frequent within genomes (`--min_intra_frequency`) and
   present in enough genomes (`--min_inter_proportion`).
5. Align each family (DECIPHER), build consensi, classify with RepeatClassifier.

And back per genome:

6. RepeatMasker with the PanTE family library, plus an optional second pass
   with a species library (e.g. curated Dfam *Homo sapiens*).
7. Merge everything into final GFF3s and a soft-masked genome.


## What changed from the 2019 version

| | 2019 | now |
|---|---|---|
| Nextflow | DSL1 (removed after 22.10) | DSL2, Nextflow ≥ 24.10 (tested on 25.10.2) |
| Containers | 23 per-tool images, Debian stretch/buster | one image `FROM dfam/tetools:2.01` + a conda env; MITE-Finder and EAHelitron at their latest upstream commits; gffpal pinned (newer versions break the GFF scripts) |
| RepeatMasker / RepeatModeler | 4.0.9 / 1.0.11, patched `RM_LIB` | 4.2.6 / 2.0.9, Dfam 4.0 via FamDB 3.0, unpatched |
| Databases | downloaded at run time | prepared beforehand (`scripts/prepare_databases.sh`), cluster stays offline |
| Pfam | `pfam.xfam.org` full alignments (site retired) | InterPro seed alignments, or full from `Pfam-A.full.gz` |
| Species library | RepBase + Dfam HMM/EMBL tarballs | any fasta via `--rm_species_lib` (e.g. curated Dfam export) |
| Dropped | | OcculterCut (fungus-specific), RNAmmer (licence), unused structRNAfinder/seqrenamer |
| Added | | reuse existing RepeatModeler2 results (`--repeatmodeler_stk`), `--msa_max_seqs` cap, per-genome Infernal recombination, SLURM/NGC + human profiles, stub tests |
| Scripts | Biopython < 1.78 (`Bio.Alphabet`) | works with Biopython 1.8x; family scripts accept directories (no "argument list too long") |


## Quick start

### 1. Build the container (online machine)

```bash
sh containers/build.sh            # -> containers/singularity/pante_0.2.0.sif
```

Builds the Docker image, converts it to a `.sif`, runs `containers/smoke_test.sh`
inside it, and saves the exact conda package versions next to the `.sif`.

### 2. Prepare the databases (online machine)

```bash
sh scripts/prepare_databases.sh /path/to/pante_dbs          # Pfam seed alignments
sh scripts/prepare_databases.sh /path/to/pante_dbs full     # Pfam full alignments (large)
```

The script ends by printing the `famdb.py` command to export the curated Dfam
*Homo sapiens* library for `--rm_species_lib`.

### 3. Test

```bash
# wiring only, no tools needed (seconds)
nextflow run main.nf -profile standard,test -stub-run \
  --rfam_cm x --rfam_clanin x --rfam2go x            # any existing files

# real run on chromosomes 1-2 of two A. fumigatus isolates
nextflow run main.nf -profile docker,z640,test \
  --rfam_cm /path/to/pante_dbs/rfam/Rfam.cm \
  --rfam_clanin /path/to/pante_dbs/rfam/Rfam.clanin \
  --rfam2go /path/to/pante_dbs/rfam/rfam2go \
  --pfam '/path/to/pante_dbs/pfam/PF*.stk'
```

### 4. Move to the offline cluster

```bash
sh scripts/make_offline_bundle.sh /path/to/pante_dbs /path/to/outdir [--with-jre]
```

This packs the pipeline, the `.sif`, the databases and a self-contained Nextflow
(plus Java 21 with `--with-jre`) into `pante_bundle.tar` with checksums.

### 5. Run on the NGC SLURM nodes

```bash
cd /ngc/projects2/gm/people/mauqua
sha256sum -c pante_bundle.tar.sha256 && tar tvf pante_bundle.tar > /dev/null && tar xf pante_bundle.tar
cd pante_bundle && mkdir -p logs
# edit pante/conf/params_hprc_pilot.yaml, then:
sbatch pante/scripts/run_ngc.sh pante/conf/params_hprc_pilot.yaml
```


## Profiles

Combine one software, one compute and (optionally) one scale profile, e.g.
`-profile singularity,ngc,human`.

| profile | what |
|---|---|
| `docker`, `singularity` | container engine; image from `--pante_container` |
| `standard` | local machine, capped at its CPUs and 16 GB |
| `z640` | HP Z640 workstation (`--z640_cpus`, `--z640_memory`) |
| `ngc` | NGC SLURM `compute` partition: `-A` account, `/scratch/$SLURM_JOB_ID` instead of RAM-backed `/tmp`, `--gres=scratch` per task |
| `human` | resources for ~3.1 Gb genomes; first guesses, tune from `pipeline_info/trace.txt` after the pilot |
| `test` | bundled *A. fumigatus* data |


## Parameters

Run `nextflow run main.nf --help` for the full list. The main ones:

| parameter | default | |
|---|---|---|
| `--genomes` | | uncompressed fastas; basename = genome name (no `:`) |
| `--outdir` | `results` | |
| `--rfam_cm`, `--rfam_clanin`, `--rfam2go` | | required unless `--noinfernal` |
| `--pfam`, `--gypsydb`, `--protein_families` | `data/proteins/families.stk` | TE domain MSAs for MMseqs2 |
| `--rm_species_lib` | | extra RepeatMasker pass with this library |
| `--repeatmodeler_stk` | | reuse `<name>-families.stk` files; other genomes are modelled as usual |
| `--repeatmodeler_ltrstruct` | `false` | RepeatModeler2 `-LTRStruct` |
| `--noinfernal` | `false` | skip cmscan |
| `--infernal_chunks` | 32 (64 with `human`) | cmscan tasks per genome |
| `--min_intra_frequency` | 4 | |
| `--min_inter_proportion` | 0.2 | |
| `--msa_max_seqs` | 0 (250 with `human`) | max members aligned per family; 0 = all |
| `--publish_dir_mode` | `copy` (`link` with `ngc`) | |


## Output

```
results/
  <genome>/noncoding/   tRNAscan-SE, Infernal (per chunk), tidy GFF3s
  <genome>/tes/         RepeatModeler, MMseqs2, LTRdigest, EAHelitron, MITE-Finder, RepeatMasker
  <genome>/final/       <genome>_pante.gff3 (+ _tes, _noncoding), <genome>_softmasked.fasta
  pantes/               combined candidates, clusters, MSAs, consensi, classified library
  pipeline_info/        trace.txt, report.html, timeline.html
```


## Human-scale notes

PanTE was designed for ~40 Mb fungal genomes. A human haplotype is ~80× larger,
so before running hundreds of them:

- **Pilot 2-3 haplotypes** with `-profile singularity,ngc,human` and read
  `pipeline_info/trace.txt` (realtime, %cpu, peak_rss) to size the full run.
- **RepeatModeler2** is days per genome. Reuse existing results with
  `--repeatmodeler_stk` wherever you have them.
- **Infernal** against all of Rfam is the other large cost; `--infernal_chunks`
  sets how many parallel tasks each genome is split into, or `--noinfernal`
  skips it.
- **Family alignment**: with hundreds of genomes, common families (Alu, L1)
  gain tens of thousands of members; `--msa_max_seqs` keeps DECIPHER tractable.


## Credits

- Original pipeline: Darcy Jones, https://github.com/darcyabjones/pante (Apache-2.0)
- Updates: Johannes Debler (2020, 2023); Mauricio Moldes (2026, DSL2 port)
- Tools: see the citations in each module under `modules/local/`.
