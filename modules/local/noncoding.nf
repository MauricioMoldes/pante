/*
 * Non-coding RNA prediction: tRNAscan-SE and Infernal (cmscan vs Rfam).
 */


/*
 * tRNAscan-SE
 * doi: 10.1093/nar/gkab688
 * url: http://lowelab.ucsc.edu/tRNAscan-SE/
 */
process TRNASCAN {
    tag "${name}"
    label 'process_medium'

    publishDir "${params.outdir}/${name}/noncoding", mode: params.publish_dir_mode

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}_trnascan.txt"), path("${name}_trnascan_ss.txt"), emit: results
    tuple val(name), path("${name}_trnascan.fasta"), emit: fasta
    path "${name}_trnascan_iso.txt"
    path "${name}_trnascan_stats.txt"
    path "${name}_trnascan.bed"

    script:
    """
    tRNAscan-SE \\
      -E \\
      -o "${name}_trnascan.txt" \\
      -f "${name}_trnascan_ss.txt" \\
      -s "${name}_trnascan_iso.txt" \\
      -m "${name}_trnascan_stats.txt" \\
      -b "${name}_trnascan.bed" \\
      -a "${name}_trnascan.fasta" \\
      --forceow \\
      --log trna.log \\
      --thread "${task.cpus}" \\
      "${fasta}"
    """

    stub:
    """
    touch "${name}_trnascan.txt" "${name}_trnascan_ss.txt" "${name}_trnascan_iso.txt" \\
          "${name}_trnascan_stats.txt" "${name}_trnascan.bed" "${name}_trnascan.fasta"
    """
}


/*
 * Convert tRNAscan-SE output to GFF3, with secondary structure and
 * anticodons as attributes.
 */
process TRNASCAN_GFF {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("ts.txt"), path("ss.txt")

    output:
    tuple val(name), val("noncoding"), val("tRNAScan-SE"), val("trnascan"), path("trnascan.gff3"), emit: gff

    script:
    """
    gffpal trnascan2gff -o "trnascan.gff3" ts.txt ss.txt
    """

    stub:
    """
    touch trnascan.gff3
    """
}


/*
 * Index the Rfam covariance models for cmscan.
 */
process PRESS_RFAM {
    label 'process_single'

    input:
    path "Rfam.cm"
    path "Rfam.clanin"

    output:
    path "rfam", emit: db

    script:
    """
    mkdir rfam
    cp -L Rfam.cm rfam/Rfam.cm
    cp -L Rfam.clanin rfam/Rfam.clanin
    cmpress -F rfam/Rfam.cm
    """

    stub:
    """
    mkdir rfam
    touch rfam/Rfam.cm rfam/Rfam.clanin
    """
}


/*
 * Split a genome into chunks (whole sequences, never split) for cmscan,
 * and compute the cmscan -Z value (Mb searched, both strands) from the
 * full genome so E-values stay comparable across chunks.
 */
process CHUNK_GENOME {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("input.fasta")

    output:
    tuple val(name), path("out_*.fasta"), env('ZSIZE'), emit: chunks

    script:
    """
    chunk_genomes.py -n "${params.infernal_chunks}" --prefix "out_" input.fasta

    SIZE=\$(grep -v '^>' input.fasta | tr -d ' \\t\\r\\n' | wc -c)
    ZSIZE=\$(awk -v s="\${SIZE}" 'BEGIN { printf "%.6f", s * 2 / 1e6 }')
    """

    stub:
    """
    touch out_1.fasta out_2.fasta
    ZSIZE=1.0
    """
}


/*
 * Infernal
 * doi: 10.1093/bioinformatics/btt509
 * url: http://eddylab.org/infernal/
 *
 * cmscan of one genome chunk against Rfam.
 * tblout2gff script from <https://github.com/nawrockie/jiffy-infernal-hmmer-scripts>
 */
process INFERNAL {
    tag "${name} - ${chunk.baseName}"
    label 'process_low'

    publishDir "${params.outdir}/${name}/noncoding/infernal", mode: params.publish_dir_mode,
        saveAs: { fn -> fn.endsWith('.unclean') ? null : fn }

    input:
    tuple val(name), path(chunk), val(zsize)
    path rfam

    output:
    tuple val(name), path("cmscan.gff3.unclean"), emit: gff
    path "${name}_${chunk.baseName}_rfam_cmscan.tblout"
    path "${name}_${chunk.baseName}_rfam_cmscan.out"

    script:
    def prefix = "${name}_${chunk.baseName}_rfam_cmscan"
    """
    cmscan \\
      --cpu "${task.cpus}" \\
      -Z "${zsize}" \\
      --cut_ga \\
      --rfam \\
      --nohmmonly \\
      --tblout "${prefix}.tblout" \\
      --fmt 2 \\
      --clanin rfam/Rfam.clanin \\
      rfam/Rfam.cm \\
      "${chunk}" \\
    > "${prefix}.out"

    grep -v ' = ' "${prefix}.tblout" > filtered.txt || true

    infernal-tblout2gff.pl \\
      --cmscan \\
      --fmt2 \\
      --all \\
      -E "${params.infernal_max_evalue}" \\
      filtered.txt \\
    > "cmscan.gff3.unclean"

    rm -f filtered.txt
    """

    stub:
    def prefix = "${name}_${chunk.baseName}_rfam_cmscan"
    """
    touch cmscan.gff3.unclean "${prefix}.tblout" "${prefix}.out"
    """
}


process TIDY_INFERNAL {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("infernal.gff3")
    path "rfam2go"

    output:
    tuple val(name), path("tidied.gff3"), emit: gff

    script:
    """
    awk -F '\\t' '
      BEGIN { OFS = "\\t" }
      { \$9 = gensub(":", "=", "g", \$9); print }
    ' infernal.gff3 \\
    | tidy_infernal_gff.py \\
        --go rfam2go \\
        --best \\
        --source "Rfam" \\
        --type nucleotide_match \\
        -o tidied.gff3 \\
        -
    """

    stub:
    """
    touch tidied.gff3
    """
}


/*
 * Recombine the per-chunk Infernal GFFs into one per genome.
 */
process COMBINE_INFERNAL {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("unclean/*.gff3")

    output:
    tuple val(name), val("noncoding"), val("Rfam"), val("rfam_cmscan"), path("rfam_cmscan.gff3"), emit: gff

    script:
    """
    mkdir clean

    for f in unclean/*.gff3
    do
      gt gff3 -tidy -sort "\${f}" > "clean/\$(basename "\${f}")"
    done

    gt merge -tidy clean/*.gff3 > "rfam_cmscan.gff3"
    """

    stub:
    """
    touch rfam_cmscan.gff3
    """
}
