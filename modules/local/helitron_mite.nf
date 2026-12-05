/*
 * Helitrons (EAHelitron) and MITEs (MITE-Finder II).
 */


/*
 * EAHelitron
 * doi: 10.1186/s12859-019-2945-8
 * url: https://github.com/dontkme/EAHelitron
 */
process EAHELITRON {
    tag "${name}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode,
        saveAs: { fn -> fn.endsWith('.unclean') ? null : fn }

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}_eahelitron.fasta"), emit: fasta
    tuple val(name), path("eahelitron.gff3.unclean"), emit: gff
    path "${name}_eahelitron.5.fa"
    path "${name}_eahelitron.3.txt"
    path "${name}_eahelitron.5.txt"
    path "${name}_eahelitron.u*.fa"
    path "${name}_eahelitron.d*.fa"
    path "${name}_eahelitron.bed"
    path "${name}_eahelitron.len.txt"

    script:
    """
    EAHelitron \\
      -o "${name}_eahelitron" \\
      -r "${params.eahelitron_three_prime_fuzzy_level}" \\
      -u "${params.eahelitron_upstream_length}" \\
      -d "${params.eahelitron_downstream_length}" \\
      "${fasta}"

    awk -v name="${name}" '
      /^>/ {
        pos = gensub(/^>\\S+\\s+([^:]+):([0-9]+)\\.\\.([0-9]+)\$/, "\\\\1:\\\\2-\\\\3", "g", \$0);
        \$0 = ">" name ":" pos;
      }
      { print }
    ' < "${name}_eahelitron.5.fa" \\
    > "${name}_eahelitron.fasta"

    mv "${name}_eahelitron.gff3" "eahelitron.gff3.unclean"
    """

    stub:
    """
    touch "${name}_eahelitron.fasta" eahelitron.gff3.unclean \\
          "${name}_eahelitron.5.fa" "${name}_eahelitron.3.txt" "${name}_eahelitron.5.txt" \\
          "${name}_eahelitron.u3000.fa" "${name}_eahelitron.d50.fa" \\
          "${name}_eahelitron.bed" "${name}_eahelitron.len.txt"
    """
}


process EAHELITRON_GFF {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("in.gff")

    output:
    tuple val(name), val("tes"), val("EAhelitron"), val("eahelitron"), path("eahelitron.gff3"), emit: gff

    script:
    """
    filter_eahelitron_gff.py -o "eahelitron.gff3" in.gff
    """

    stub:
    """
    touch eahelitron.gff3
    """
}


/*
 * MITE-Finder II
 * doi: 10.1186/s12920-018-0418-y
 * url: https://github.com/screamer/miteFinder
 *
 * `profiles` is either a user file or assets/NO_FILE, in which case the
 * profile shipped in the container ($MITEFINDER_PROFILE) is used.
 */
process MITEFINDER {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path(genome)
    path profiles

    output:
    tuple val(name), path("mitefinder.fasta"), emit: fasta

    script:
    def pattern = profiles.name == 'NO_FILE' ? '"${MITEFINDER_PROFILE}"' : "\"${profiles}\""
    """
    miteFinder \\
      -input "${genome}" \\
      -output mitefinder.fasta \\
      -pattern_scoring ${pattern} \\
      -threshold "${params.mitefinder_threshold}"
    """

    stub:
    """
    touch mitefinder.fasta
    """
}


/*
 * GFF3 from the MITE-Finder fasta descriptions.
 */
process MITEFINDER_GFF {
    tag "${name}"
    label 'process_single'

    input:
    tuple val(name), path("in.fasta"), path("genome.fasta")

    output:
    tuple val(name), path("out.gff3"), emit: gff

    script:
    """
    mitefinder2gff.py genome.fasta in.fasta > out.gff3
    """

    stub:
    """
    touch out.gff3
    """
}


/*
 * Tidy the MITE GFF3 and extract sequences with locus-based names.
 */
process MITEFINDER_FASTA {
    tag "${name}"
    label 'process_single'

    publishDir "${params.outdir}/${name}/tes", mode: params.publish_dir_mode

    input:
    tuple val(name), path("in.gff3"), path("genome.fasta")

    output:
    tuple val(name), path("${name}_mitefinder.fasta"), emit: fasta

    script:
    """
    gt gff3 \\
      -tidy \\
      -sort \\
      in.gff3 \\
    | gt extractfeat \\
        -type repeat_region \\
        -matchdescstart \\
        -seqid \\
        -coords \\
        -seqfile genome.fasta \\
        - \\
    | fix_fasta_names.sh "${name}" \\
    > "${name}_mitefinder.fasta"
    """

    stub:
    """
    touch "${name}_mitefinder.fasta"
    """
}
