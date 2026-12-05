/*
 * Whole-genome masking with RepeatMasker, using the PanTE family library
 * and (optionally) a species library such as a curated Dfam export.
 */


/*
 * RepeatMasker
 * url: https://www.repeatmasker.org/
 *
 * `analysis` names the run and its output files:
 *   repeatmasker          -> PanTE classified families
 *   repeatmasker_species  -> --rm_species_lib (e.g. curated Dfam Homo sapiens)
 *
 * RepeatMasker -pa runs that many rmblast jobs of 4 threads each.
 */
process REPEATMASKER {
    tag "${name} - ${analysis}"
    label 'process_high'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode

    input:
    tuple val(name), path(fasta), val(analysis), path(library)

    output:
    tuple val(name), val(analysis), path("${name}_${analysis}.txt"), emit: out
    path "${name}_${analysis}_align.txt"
    path "${name}_${analysis}_masked.fasta"
    path "${name}_${analysis}_repeat_densities.txt"

    script:
    def pa = Math.max(1, (task.cpus as int).intdiv(4))
    """
    RepeatMasker \\
      -e rmblast \\
      -pa "${pa}" \\
      -lib "${library}" \\
      -dir . \\
      -xsmall \\
      -alignments \\
      -excln \\
      "${fasta}"

    mv "${fasta.name}.align"  "${name}_${analysis}_align.txt"
    mv "${fasta.name}.masked" "${name}_${analysis}_masked.fasta"
    mv "${fasta.name}.tbl"    "${name}_${analysis}_repeat_densities.txt"
    mv "${fasta.name}.out"    "${name}_${analysis}.txt"
    """

    stub:
    """
    touch "${name}_${analysis}.txt" "${name}_${analysis}_align.txt" \\
          "${name}_${analysis}_masked.fasta" "${name}_${analysis}_repeat_densities.txt"
    """
}


/*
 * RepeatMasker .out -> GFF3.
 */
process RM_OUT_GFF {
    tag "${name} - ${analysis}"
    label 'process_single'

    input:
    tuple val(name), val(analysis), path("rm.out")

    output:
    tuple val(name), val("tes"), val("RepeatMasker"), val(analysis), path("rm.gff3"), emit: gff

    script:
    """
    rmout2gff3.py -o rm.gff3 rm.out
    """

    stub:
    """
    touch rm.gff3
    """
}
