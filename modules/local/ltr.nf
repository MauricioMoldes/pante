/*
 * LTR retrotransposons with GenomeTools LTRharvest + LTRdigest.
 */


/*
 * Suffix arrays used by LTRharvest.
 */
process GT_SUFFIXERATOR {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path(fasta), path("idx.*"), emit: index

    script:
    """
    gt suffixerator \\
      -db "${fasta}" \\
      -indexname idx \\
      -lossless \\
      -tis \\
      -suf \\
      -lcp \\
      -des \\
      -ssp \\
      -sds \\
      -dna
    """

    stub:
    """
    touch idx.suf idx.lcp
    """
}


/*
 * LTRharvest
 * doi: 10.1186/1471-2105-9-18
 */
process LTRHARVEST {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path(fasta), path(index)

    output:
    tuple val(name), path("ltrharvest.gff3"), emit: gff

    script:
    """
    gt ltrharvest \\
      -seqids yes \\
      -similar "${params.ltrharvest_similar}" \\
      -vic "${params.ltrharvest_vic}" \\
      -seed "${params.ltrharvest_seed}" \\
      -minlenltr "${params.ltrharvest_minlenltr}" \\
      -maxlenltr "${params.ltrharvest_maxlenltr}" \\
      -mintsd "${params.ltrharvest_mintsd}" \\
      -maxtsd "${params.ltrharvest_maxtsd}" \\
      -index idx \\
      -gff3 ltrharvest_tmp.gff3

    gt gff3 \\
      -tidy \\
      -sort \\
      -retainids \\
      ltrharvest_tmp.gff3 \\
    > ltrharvest.gff3

    rm -f ltrharvest_tmp.gff3
    """

    stub:
    """
    touch ltrharvest.gff3
    """
}


/*
 * LTRdigest
 * doi: 10.1093/nar/gkp759
 *
 * Annotates LTRharvest candidates with PBS sites from the genome's
 * own tRNAs (from tRNAscan-SE).
 */
process LTRDIGEST {
    tag "${name}"
    label 'process_low'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode,
        saveAs: { fn -> fn.endsWith('.unclean') ? null : fn }

    input:
    tuple val(name), path(fasta), path("${name}_ltrharvest.gff3"), path("trna.fasta")

    output:
    tuple val(name), path("${name}_ltrdigest.fasta"), emit: fasta
    tuple val(name), val("tes"), val("KEEP"), val("ltrdigest"), path("ltrdigest.gff3.unclean"), emit: gff
    path "${name}_ltrdigest_complete.fas"
    path "${name}_ltrdigest_3ltr.fas"
    path "${name}_ltrdigest_5ltr.fas"
    path "${name}_ltrdigest_conditions.csv"
    path "${name}_ltrdigest_tabout.csv"

    script:
    """
    mkdir -p tmp
    TMPDIR="\${PWD}/tmp" \\
    gt -j "${task.cpus}" ltrdigest \\
      -trnas trna.fasta \\
      -outfileprefix "${name}_ltrdigest" \\
      -matchdescstart \\
      -seqfile "${fasta}" \\
      "${name}_ltrharvest.gff3" \\
    > ltrdigest_tmp.gff3

    gt gff3 \\
      -tidy \\
      -sort \\
      -retainids \\
      ltrdigest_tmp.gff3 \\
    > ltrdigest.gff3.unclean

    gt extractfeat \\
      -type repeat_region \\
      -matchdescstart \\
      -seqid \\
      -coords \\
      -seqfile "${fasta}" \\
      ltrdigest.gff3.unclean \\
    | fix_fasta_names.sh "${name}" \\
    > "${name}_ltrdigest.fasta"

    rm -rf -- tmp ltrdigest_tmp.gff3
    """

    stub:
    """
    touch "${name}_ltrdigest.fasta" ltrdigest.gff3.unclean \\
          "${name}_ltrdigest_complete.fas" "${name}_ltrdigest_3ltr.fas" "${name}_ltrdigest_5ltr.fas" \\
          "${name}_ltrdigest_conditions.csv" "${name}_ltrdigest_tabout.csv"
    """
}
