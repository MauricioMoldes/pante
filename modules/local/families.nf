/*
 * Population-level TE families: combine per-genome predictions,
 * cluster, filter by frequency, align, build consensi and classify.
 */


/*
 * Concatenate all TE fastas and drop sequences contained in another
 * locus. Sequences are named by genomic coordinates, so identical names
 * mean identical loci.
 *
 * LTRdigest predictions are left out on purpose: they are large and
 * often nested, and tend to merge unrelated TEs into one cluster.
 */
process COMBINE_TE_FASTAS {
    label 'process_single'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "in/*.fasta"

    output:
    path "combined_tes.fasta", emit: fasta

    script:
    """
    find in/ -name '*.fasta' -print0 \\
    | xargs -0 cat \\
    | exclude_contained_subseqs.py \\
        --coverage 0.95 \\
        -o combined_tes.fasta \\
        -
    """

    stub:
    """
    touch combined_tes.fasta
    """
}


/*
 * vsearch
 * doi: 10.7717/peerj.2584
 * url: https://github.com/torognes/vsearch
 *
 * Cluster into naive families.
 */
process CLUSTER_TES {
    label 'process_medium'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "combined.fasta"

    output:
    tuple path("clusters.tsv"), path("clusters"), emit: clusters

    script:
    """
    mkdir -p clusters
    vsearch \\
      --threads "${task.cpus}" \\
      --cluster_fast combined.fasta \\
      --id 0.90 \\
      --weak_id 0.7 \\
      --iddef 0 \\
      --qmask dust \\
      --uc clusters.tsv \\
      --strand both \\
      --clusters clusters/fam
    """

    stub:
    """
    mkdir clusters
    touch clusters.tsv clusters/fam0 clusters/fam1
    """
}


/*
 * Keep families that are frequent enough within genomes and present
 * in enough genomes.
 */
process FILTER_CLUSTERS {
    label 'process_single'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    tuple path("clusters.tsv"), path("clusters")

    output:
    path "filtered_clusters_included", emit: included
    path "filtered_clusters_excluded"
    path "filtered_clusters.tsv"

    script:
    """
    filter_clusters.py \\
      --outsel filtered_clusters_included \\
      --outexcl filtered_clusters_excluded \\
      --outtab filtered_clusters.tsv \\
      --min-intra "${params.min_intra_frequency}" \\
      --min-inter "${params.min_inter_proportion}" \\
      clusters.tsv \\
      clusters
    """

    stub:
    """
    mkdir filtered_clusters_included filtered_clusters_excluded
    touch filtered_clusters_included/fam0 filtered_clusters.tsv
    """
}


/*
 * DECIPHER
 * doi: 10.1186/s12859-015-0749-z
 * url: https://bioconductor.org/packages/DECIPHER/
 *
 * One MSA per family. With hundreds of human genomes, large families can
 * have tens of thousands of members, so --msa_max_seqs keeps the first N
 * members of each family (vsearch writes the centroid first). 0 = no cap.
 */
process CLUSTER_MSAS {
    label 'process_high'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "clusters"

    output:
    path "msas", emit: msas

    script:
    """
    mkdir -p msas capped

    # Cap each family at msa_max_seqs members, then align (one job per family).
    find clusters/ -name 'fam*' -printf '%f\\0' \\
    | xargs -0 -P "${task.cpus}" -I {} -- \\
        sh -c 'awk -v max="\$1" "/^>/ { n++ } max == 0 || n <= max" "clusters/\$2" > "capped/\$2" \\
               && run_decipher.R --infile "capped/\$2" --outfile "msas/\$2"' _ "${params.msa_max_seqs}" {}

    rm -rf -- capped
    """

    stub:
    """
    mkdir msas
    touch msas/fam0
    """
}


/*
 * Majority-rule consensus per MSA (gaps ignored; ties broken N, A, C, G, T).
 */
process MSA_CONSENSUS {
    label 'process_medium'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "msas"

    output:
    path "families_consensi.fasta", emit: fasta

    script:
    """
    mkdir consensi

    find msas/ -name 'fam*' -printf '%f\\0' \\
    | xargs -0 -P "${task.cpus}" -I {} -- \\
        get_consensus.R \\
          --infile "msas/{}" \\
          --outfile "consensi/{}"

    find consensi/ -type f -print0 | sort -z | xargs -0 cat > families_consensi.fasta
    rm -rf -- consensi
    """

    stub:
    """
    touch families_consensi.fasta
    """
}


/*
 * All fasta MSAs -> one Stockholm file.
 */
process MSA_STOCKHOLM {
    label 'process_single'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "msas"

    output:
    path "families.stk", emit: stk

    script:
    """
    fasta_aln2stk.py -o families.stk msas
    """

    stub:
    """
    touch families.stk
    """
}


/*
 * RepeatClassifier (RepeatModeler2)
 * Classifies the family consensi; the Stockholm annotations are
 * transferred from the consensi.
 */
process REPEATCLASSIFIER {
    label 'process_medium'

    publishDir "${params.outdir}/pantes", mode: params.publish_dir_mode

    input:
    path "families_consensi.fasta"
    path "families.stk"

    output:
    path "families_classified_consensi.fasta", emit: fasta
    path "families_classified.stk"

    script:
    """
    RepeatClassifier \\
      -consensi families_consensi.fasta \\
      -stockholm families.stk

    mv families_consensi.fasta.classified families_classified_consensi.fasta
    mv families-classified.stk families_classified.stk
    """

    stub:
    """
    touch families_classified_consensi.fasta families_classified.stk
    """
}
