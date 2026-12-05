/*
 * Final per-genome outputs: tidy GFF3s, merged annotation, soft-masked genome.
 */


/*
 * Make each GFF3 compliant and sorted; optionally set its source column.
 * source == "KEEP" leaves the source column as written by the tool.
 */
process TIDY_GFF {
    tag "${name} - ${analysis}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/${folder}", mode: params.publish_dir_mode

    input:
    tuple val(name), val(folder), val(source), val(analysis), path("in.gff")

    output:
    tuple val(name), val(folder), path("${name}_${analysis}.gff3"), emit: gff

    script:
    def setsource = source == "KEEP" ? "" : "-setsource ${source}"
    """
    # grep exits 1 when there are no features; that is not an error here.
    { grep -v "^#" in.gff || true; } \\
    | gt gff3 \\
        -tidy \\
        -sort \\
        ${setsource} \\
        -retainids \\
        - \\
    > "${name}_${analysis}.gff3"
    """

    stub:
    """
    touch "${name}_${analysis}.gff3"
    """
}


/*
 * Merge everything into ${name}_pante.gff3, plus one merged file per
 * category (${name}_pante_tes.gff3, ${name}_pante_noncoding.gff3).
 */
process COMBINE_GFFS {
    tag "${name}${suffix}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/final", mode: params.publish_dir_mode

    input:
    tuple val(name), val(suffix), path("gffs/*.gff3")

    output:
    tuple val(name), val(suffix), path("${name}_pante${suffix}.gff3"), emit: gff

    script:
    """
    gt merge -tidy gffs/*.gff3 > "${name}_pante${suffix}.gff3"
    """

    stub:
    """
    touch "${name}_pante${suffix}.gff3"
    """
}


/*
 * Soft-mask the genome with the combined annotation.
 */
process SOFTMASK {
    tag "${name}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/final", mode: params.publish_dir_mode

    input:
    tuple val(name), path("genome.fasta"), path("repeats.gff3")

    output:
    path "${name}_softmasked.fasta"

    script:
    """
    fasta_to_tsv.sh < genome.fasta \\
    | awk -F '\\t' 'BEGIN { OFS = "\\t" } { print \$1, 0, length(\$2) }' \\
    > genome.bed

    bedtools intersect \\
      -a repeats.gff3 \\
      -b genome.bed \\
    > bounded.gff3

    bedtools maskfasta \\
      -fi genome.fasta \\
      -bed bounded.gff3 \\
      -fo "${name}_softmasked.fasta" \\
      -soft

    rm -f bounded.gff3 genome.bed genome.fasta.fai
    """

    stub:
    """
    touch "${name}_softmasked.fasta"
    """
}
