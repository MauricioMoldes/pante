/*
 * Protein-profile searches of TE domains (Pfam, GyDB, PanTE families)
 * against the genomes with MMseqs2.
 */


/*
 * Merge GyDB Stockholm alignments into one file, adding an accession
 * line (from the filename) where it is missing.
 */
process PROCESS_GYDB {
    label 'process_single'

    input:
    path "stk/*"

    output:
    path "gypsydb.stk", emit: stk

    script:
    """
    : > gypsydb.stk
    for f in stk/*
    do
      if grep -q "#=GF AC" "\${f}"
      then
        cat "\${f}" >> gypsydb.stk
      else
        # Strip directory and extension.
        FILENAME=\$(basename "\${f%.*}")
        sed "1a #=GF AC \${FILENAME}" "\${f}" >> gypsydb.stk
      fi
    done
    """

    stub:
    """
    touch gypsydb.stk
    """
}


/*
 * Pull MSA annotations to use as GFF3 attributes later.
 */
process MSA_ATTRIBUTES {
    tag "${db}"
    label 'process_single'

    input:
    tuple val(db), path("msas.stk")

    output:
    tuple val(db), path("msas_attributes.tsv"), emit: tsv

    script:
    """
    pfam2tab.py msas.stk > msas_attributes.tsv
    """

    stub:
    """
    touch msas_attributes.tsv
    """
}


/*
 * MSA -> MMseqs2 profile database, one per source.
 */
process MMSEQS_PROFILES {
    tag "${db}"
    label 'process_low'

    input:
    tuple val(db), path("msas.stk")

    output:
    tuple val(db), path("profiles"), emit: profiles

    script:
    """
    mkdir msas profiles
    mmseqs convertmsa msas.stk msas/db --identifier-field 1

    mmseqs msa2profile \\
      msas/db \\
      profiles/db \\
      --match-mode 1 \\
      --match-ratio 0.5 \\
      --threads "${task.cpus}"

    rm -rf -- msas
    """

    stub:
    """
    mkdir profiles
    """
}


/*
 * Genome -> MMseqs2 nucleotide database, indexed for translated
 * (profile vs genome) searches.
 */
process MMSEQS_GENOME {
    tag "${name}"
    label 'process_medium'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("genome"), emit: db

    script:
    """
    mkdir genome tmp

    # Current MMseqs2 no longer splits long sequences (the old
    # --dont-split-seq-by-len option was removed), so contigs stay whole.
    mmseqs createdb "${fasta}" genome/db

    # Needed for profile-vs-genome (translated) searches to work.
    mmseqs createindex genome/db tmp --threads "${task.cpus}" --search-type 2

    rm -rf -- tmp
    """

    stub:
    """
    mkdir genome
    """
}


/*
 * MMseqs2
 * doi: 10.1038/nbt.3988
 * url: https://github.com/soedinglab/MMseqs2
 *
 * Search the TE-domain profiles against the translated genome.
 */
process MMSEQS_SEARCH {
    tag "${name} - ${db}"
    label 'process_medium'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode

    input:
    tuple val(name), path("genome"), val(db), path("profiles")

    output:
    tuple val(db), val(name), path("${name}_${db.toLowerCase()}_search.tsv"), emit: tsv

    script:
    def out = "${name}_${db.toLowerCase()}_search.tsv"
    """
    mkdir search tmp

    mmseqs search \\
      profiles/db \\
      genome/db \\
      search/db \\
      tmp \\
      --threads "${task.cpus}" \\
      -e "${params.mmseqs_max_evalue}" \\
      -s 7.5 \\
      --search-type 2 \\
      --num-iterations 1 \\
      --min-length 10 \\
      --mask 0 \\
      --orf-start-mode 1 \\
      --translation-table "${params.trans_table}" \\
      --realign \\
      -a

    mmseqs convertalis \\
      profiles/db \\
      genome/db \\
      search/db \\
      search_tmp.tsv \\
      --threads "${task.cpus}" \\
      --format-mode 0 \\
      --format-output 'target,query,tstart,tend,tlen,qstart,qend,qlen,evalue,gapopen,pident,alnlen,raw,bits,cigar,mismatch,qcov,tcov'

    {
      printf '#target\\tquery\\ttstart\\ttend\\ttlen\\tqstart\\tqend\\tqlen\\tevalue\\tgapopen\\tpident\\talnlen\\traw\\tbits\\tcigar\\tmismatch\\tqcov\\ttcov\\n'
      sort -k1,1 -k3,3n -k4,4n -k2,2 search_tmp.tsv
    } > "${out}"

    rm -rf -- search tmp search_tmp.tsv
    """

    stub:
    """
    touch "${name}_${db.toLowerCase()}_search.tsv"
    """
}


/*
 * MMseqs2 matches -> GFF3.
 */
process MMSEQS_GFF {
    tag "${name} - ${db}"
    label 'process_single'

    input:
    tuple val(db), val(name), path("search.tsv"), path("attributes.tsv")

    output:
    tuple val(name), val(db), path("search.gff3"), emit: gff

    script:
    """
    mmseqs2gff.py \\
      -s "${db}" \\
      -a attributes.tsv \\
      -o "search.gff3" \\
      search.tsv
    """

    stub:
    """
    touch search.gff3
    """
}


/*
 * Tidy the GFF3 and extract the matched genomic sequences.
 */
process MMSEQS_FASTA {
    tag "${name} - ${db}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode,
        saveAs: { fn -> fn.endsWith('.unclean') ? null : fn }

    input:
    tuple val(name), val(db), path("input.gff3"), path("genome.fasta")

    output:
    tuple val(name), val("tes"), val(db), val("${db.toLowerCase()}_search"), path("search.gff3.unclean"), emit: gff
    tuple val(name), path("${name}_${db.toLowerCase()}_search.fasta"), emit: fasta

    script:
    """
    gt gff3 \\
      -tidy \\
      -sort \\
      input.gff3 \\
    > search.gff3.unclean

    gt extractfeat \\
      -type nucleotide_to_protein_match \\
      -matchdescstart \\
      -seqid \\
      -coords \\
      -seqfile genome.fasta \\
      search.gff3.unclean \\
    | fix_fasta_names.sh "${name}" \\
    > "${name}_${db.toLowerCase()}_search.fasta"
    """

    stub:
    """
    touch search.gff3.unclean "${name}_${db.toLowerCase()}_search.fasta"
    """
}
