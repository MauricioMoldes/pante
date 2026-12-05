/*
 * De novo repeat family discovery with RepeatModeler2.
 */


/*
 * Drop short scaffolds before RepeatModeler to avoid sampling bias.
 */
process FILTER_SCAFFOLDS {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("in.fasta")

    output:
    tuple val(name), path("filtered.fasta"), emit: fasta

    script:
    """
    fasta_to_tsv.sh < in.fasta \\
    | awk -F '\\t' -v size="${params.repeatmodeler_min_len}" 'length(\$2) >= size' \\
    | tsv_to_fasta.sh \\
    > filtered.fasta
    """

    stub:
    """
    touch filtered.fasta
    """
}


/*
 * RepeatModeler2
 * doi: 10.1073/pnas.1921046117
 * url: https://www.repeatmasker.org/RepeatModeler/
 *
 * If no families are found RepeatModeler writes no output files,
 * so the outputs are optional.
 */
process REPEATMODELER {
    tag "${name}"
    label 'process_high'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}_repeatmodeler.stk"), optional: true, emit: stk
    path "${name}_repeatmodeler_consensus.fasta", optional: true

    script:
    def ltrstruct = params.repeatmodeler_ltrstruct ? '-LTRStruct' : ''
    """
    BuildDatabase -name "${name}" "${fasta}"

    RepeatModeler \\
      -database "${name}" \\
      -threads "${task.cpus}" \\
      ${ltrstruct} \\
    > run.out 2>&1

    if [ -e "${name}-families.fa" ]
    then
      mv "${name}-families.fa" "${name}_repeatmodeler_consensus.fasta"
    fi

    if [ -e "${name}-families.stk" ]
    then
      mv "${name}-families.stk" "${name}_repeatmodeler.stk"
    fi

    rm -rf -- RM_*
    """

    stub:
    """
    touch "${name}_repeatmodeler.stk" "${name}_repeatmodeler_consensus.fasta"
    """
}


/*
 * Ungapped fasta of the RepeatModeler seed alignment members, so they
 * can be clustered with the other TE predictions.
 */
process REPEATMODELER_FASTA {
    tag "${name}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode

    input:
    tuple val(name), path("in.stk")

    output:
    tuple val(name), path("${name}_repeatmodeler.fasta"), emit: fasta

    script:
    """
    stk2fasta.py "in.stk" \\
    | sed "s/^>/>${name}:/" \\
    > "${name}_repeatmodeler.fasta"
    """

    stub:
    """
    touch "${name}_repeatmodeler.fasta"
    """
}


/*
 * Convert the RepeatModeler Stockholm file to GFF3 (as best we can).
 */
process REPEATMODELER_GFF {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("in.stk")

    output:
    tuple val(name), val("tes"), val("RepeatModeler"), val("repeatmodeler"), path("repeatmodeler.gff3"), emit: gff

    script:
    """
    repeatmodeler2gff.py \\
      -s RepeatModeler \\
      -t repeat_region \\
      -o repeatmodeler.gff3 \\
      in.stk
    """

    stub:
    """
    touch repeatmodeler.gff3
    """
}
