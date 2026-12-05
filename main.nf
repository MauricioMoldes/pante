#!/usr/bin/env nextflow

/*
 * PanTE: predict and mask transposable elements in a population of genomes.
 *
 * Original pipeline: Darcy Jones (2019), https://github.com/darcyabjones/pante
 * DSL2 port and update: Mauricio Moldes (2026), https://github.com/MauricioMoldes/pante
 */

include { TRNASCAN; TRNASCAN_GFF; PRESS_RFAM; CHUNK_GENOME; INFERNAL; TIDY_INFERNAL; COMBINE_INFERNAL } from './modules/local/noncoding'
include { FILTER_SCAFFOLDS; REPEATMODELER; REPEATMODELER_FASTA; REPEATMODELER_GFF } from './modules/local/repeatmodeler'
include { PROCESS_GYDB; MSA_ATTRIBUTES; MMSEQS_PROFILES; MMSEQS_GENOME; MMSEQS_SEARCH; MMSEQS_GFF; MMSEQS_FASTA } from './modules/local/proteins'
include { GT_SUFFIXERATOR; LTRHARVEST; LTRDIGEST } from './modules/local/ltr'
include { EAHELITRON; EAHELITRON_GFF; MITEFINDER; MITEFINDER_GFF; MITEFINDER_FASTA } from './modules/local/helitron_mite'
include { COMBINE_TE_FASTAS; CLUSTER_TES; FILTER_CLUSTERS; CLUSTER_MSAS; MSA_CONSENSUS; MSA_STOCKHOLM; REPEATCLASSIFIER } from './modules/local/families'
include { REPEATMASKER; RM_OUT_GFF } from './modules/local/repeatmasker'
include { TIDY_GFF; COMBINE_GFFS; SOFTMASK } from './modules/local/final'


def helpMessage() {
    log.info """
    PanTE - transposable elements across a population of genomes

    Usage:
      nextflow run main.nf -profile <software>,<compute>[,human] --genomes 'genomes/*.fasta' [options]

    Required:
      --genomes <glob>              Uncompressed genome fastas. The file basename is the genome name
                                    (must not contain ':').

    Databases (all local files; nothing is downloaded at run time):
      --rfam_cm <path>              Rfam.cm (uncompressed)                 [required unless --noinfernal]
      --rfam_clanin <path>          Rfam.clanin                            [required unless --noinfernal]
      --rfam2go <path>              rfam2go GO mapping                     [required unless --noinfernal]
      --pfam <glob>                 Pfam Stockholm alignments of TE domains (see scripts/prepare_databases.sh)
      --gypsydb <glob>              GyDB Stockholm alignments (.sto)
      --protein_families <path>     PanTE protein families (default: data/proteins/families.stk)
      --mitefinder_profiles <path>  MITE-Finder II profiles (default: the one shipped in the container)
      --rm_species_lib <path>       Extra RepeatMasker pass with this library, e.g. a curated
                                    Dfam 'Homo sapiens' fasta exported with famdb.py

    RepeatModeler:
      --repeatmodeler_stk <glob>    Reuse existing RepeatModeler2 results ('<name>-families.stk' or
                                    '<name>_repeatmodeler.stk'); genomes without one are run as usual
      --repeatmodeler_min_len <int> Drop scaffolds shorter than this before RepeatModeler [${params.repeatmodeler_min_len}]
      --repeatmodeler_ltrstruct     Run RepeatModeler2 with -LTRStruct                    [${params.repeatmodeler_ltrstruct}]

    Non-coding RNA:
      --noinfernal                  Skip Infernal cmscan vs Rfam                          [${params.noinfernal}]
      --infernal_chunks <int>       Chunks per genome for cmscan                          [${params.infernal_chunks}]
      --infernal_max_evalue <float>                                                       [${params.infernal_max_evalue}]

    Families:
      --min_intra_frequency <int>   Min copies of a family within a genome                [${params.min_intra_frequency}]
      --min_inter_proportion <f>    Min proportion of genomes a family must be present in [${params.min_inter_proportion}]
      --msa_max_seqs <int>          Max members per family aligned by DECIPHER (0 = all)  [${params.msa_max_seqs}]

    Other tool parameters: --mmseqs_max_evalue, --trans_table, --eahelitron_*, --ltrharvest_*,
    --mitefinder_threshold (defaults in nextflow.config).

    Output:
      --outdir <path>               [${params.outdir}]
      --publish_dir_mode <mode>     copy | link | symlink | ...                            [${params.publish_dir_mode}]
    """.stripIndent()
}


def checkParams() {
    if (!params.genomes) {
        error "Please provide genomes with --genomes 'path/*.fasta'"
    }
    if (!params.noinfernal && !(params.rfam_cm && params.rfam_clanin && params.rfam2go)) {
        error "Infernal needs --rfam_cm, --rfam_clanin and --rfam2go (or use --noinfernal). See scripts/prepare_databases.sh"
    }
    if (!params.pfam && !params.gypsydb && !params.protein_families) {
        error "Provide at least one of --pfam, --gypsydb or --protein_families for the MMseqs2 profile search"
    }
}


workflow {

    main:
    if (params.help) {
        helpMessage()
        return
    }
    checkParams()

    genomes = channel
        .fromPath(params.genomes, checkIfExists: true, type: 'file')
        .map { f ->
            if (f.baseName.contains(':')) {
                error "Genome name '${f.baseName}' contains ':', which PanTE uses as a separator"
            }
            tuple(f.baseName, f)
        }

    no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)


    // ---------------------------------------------------------------- non-coding RNA

    TRNASCAN(genomes)
    TRNASCAN_GFF(TRNASCAN.out.results)

    if (params.noinfernal) {
        infernal_gff = channel.empty()
    } else {
        PRESS_RFAM(file(params.rfam_cm, checkIfExists: true), file(params.rfam_clanin, checkIfExists: true))
        CHUNK_GENOME(genomes)

        // One task per chunk; groupKey lets each genome's chunks be recombined
        // as soon as that genome is done, instead of waiting for all genomes.
        chunks = CHUNK_GENOME.out.chunks.flatMap { name, cs, z ->
            def list = cs instanceof List ? cs : [cs]
            list.collect { c -> tuple(groupKey(name, list.size()), c, z) }
        }

        INFERNAL(chunks, PRESS_RFAM.out.db)
        TIDY_INFERNAL(INFERNAL.out.gff, file(params.rfam2go, checkIfExists: true))
        COMBINE_INFERNAL(TIDY_INFERNAL.out.gff.groupTuple())
        infernal_gff = COMBINE_INFERNAL.out.gff.map { name, folder, source, analysis, gff ->
            tuple(name.toString(), folder, source, analysis, gff)
        }
    }


    // ---------------------------------------------------------------- RepeatModeler2

    if (params.repeatmodeler_stk) {
        precomputed = channel
            .fromPath(params.repeatmodeler_stk, checkIfExists: true)
            .map { f -> tuple(f.name.replaceAll(/(-families|_repeatmodeler)\.stk$/, ''), f) }

        split = genomes
            .join(precomputed, remainder: true)
            .filter { name, genome, stk -> genome != null }
            .branch { name, genome, stk ->
                have: stk != null
                    return tuple(name, stk)
                need: true
                    return tuple(name, genome)
            }

        split.have.count().subscribe { n -> log.info "RepeatModeler: reusing existing results for ${n} genome(s)" }
        to_model = split.need
        reused_stk = split.have
    } else {
        to_model = genomes
        reused_stk = channel.empty()
    }

    FILTER_SCAFFOLDS(to_model)
    REPEATMODELER(FILTER_SCAFFOLDS.out.fasta)
    rm_stk = REPEATMODELER.out.stk.mix(reused_stk)

    REPEATMODELER_FASTA(rm_stk)
    REPEATMODELER_GFF(rm_stk)


    // ---------------------------------------------------------------- TE protein domains (MMseqs2)

    pfam = params.pfam
        ? channel.fromPath(params.pfam, checkIfExists: true).collectFile(name: 'pfam.stk', newLine: true).map { f -> tuple('Pfam', f) }
        : channel.empty()

    if (params.gypsydb) {
        PROCESS_GYDB(channel.fromPath(params.gypsydb, checkIfExists: true).collect())
        gydb = PROCESS_GYDB.out.stk.map { f -> tuple('GyDb', f) }
    } else {
        gydb = channel.empty()
    }

    families = params.protein_families
        ? channel.fromPath(params.protein_families, checkIfExists: true).map { f -> tuple('pante_protein_families', f) }
        : channel.empty()

    msas = pfam.mix(gydb, families)

    MSA_ATTRIBUTES(msas)
    MMSEQS_PROFILES(msas)
    MMSEQS_GENOME(genomes)

    MMSEQS_SEARCH(MMSEQS_GENOME.out.db.combine(MMSEQS_PROFILES.out.profiles))
    MMSEQS_GFF(MMSEQS_SEARCH.out.tsv.combine(MSA_ATTRIBUTES.out.tsv, by: 0))
    MMSEQS_FASTA(MMSEQS_GFF.out.gff.combine(genomes, by: 0))


    // ---------------------------------------------------------------- LTRs

    GT_SUFFIXERATOR(genomes)
    LTRHARVEST(GT_SUFFIXERATOR.out.index)
    LTRDIGEST(
        GT_SUFFIXERATOR.out.index
            .map { name, fasta, index -> tuple(name, fasta) }
            .join(LTRHARVEST.out.gff)
            .join(TRNASCAN.out.fasta)
    )


    // ---------------------------------------------------------------- Helitrons and MITEs

    EAHELITRON(genomes)
    EAHELITRON_GFF(EAHELITRON.out.gff)

    profiles = params.mitefinder_profiles ? file(params.mitefinder_profiles, checkIfExists: true) : no_file
    MITEFINDER(genomes, profiles)
    MITEFINDER_GFF(MITEFINDER.out.fasta.join(genomes))
    MITEFINDER_FASTA(MITEFINDER_GFF.out.gff.join(genomes))


    // ---------------------------------------------------------------- population families

    te_fastas = REPEATMODELER_FASTA.out.fasta
        .mix(EAHELITRON.out.fasta, MITEFINDER_FASTA.out.fasta, MMSEQS_FASTA.out.fasta)
        .map { name, f -> f }
        .collect()

    COMBINE_TE_FASTAS(te_fastas)
    CLUSTER_TES(COMBINE_TE_FASTAS.out.fasta)
    FILTER_CLUSTERS(CLUSTER_TES.out.clusters)
    CLUSTER_MSAS(FILTER_CLUSTERS.out.included)
    MSA_CONSENSUS(CLUSTER_MSAS.out.msas)
    MSA_STOCKHOLM(CLUSTER_MSAS.out.msas)
    REPEATCLASSIFIER(MSA_CONSENSUS.out.fasta, MSA_STOCKHOLM.out.stk)


    // ---------------------------------------------------------------- RepeatMasker

    rm_jobs = genomes.combine(REPEATCLASSIFIER.out.fasta.map { f -> tuple('repeatmasker', f) })

    if (params.rm_species_lib) {
        species_lib = file(params.rm_species_lib, checkIfExists: true)
        rm_jobs = rm_jobs.mix(genomes.map { name, fasta -> tuple(name, fasta, 'repeatmasker_species', species_lib) })
    }

    REPEATMASKER(rm_jobs)
    RM_OUT_GFF(REPEATMASKER.out.out)


    // ---------------------------------------------------------------- final outputs

    all_gffs = TRNASCAN_GFF.out.gff
        .mix(
            infernal_gff,
            REPEATMODELER_GFF.out.gff,
            MMSEQS_FASTA.out.gff,
            LTRDIGEST.out.gff,
            EAHELITRON_GFF.out.gff,
            MITEFINDER_GFF.out.gff.map { name, gff -> tuple(name, 'tes', 'MiteFinderII', 'mitefinder', gff) },
            RM_OUT_GFF.out.gff,
        )

    TIDY_GFF(all_gffs)

    COMBINE_GFFS(
        TIDY_GFF.out.gff
            .flatMap { name, folder, gff -> [tuple(name, '', gff), tuple(name, "_${folder}".toString(), gff)] }
            .groupTuple(by: [0, 1])
    )

    SOFTMASK(
        genomes.join(
            COMBINE_GFFS.out.gff
                .filter { name, suffix, gff -> suffix == '' }
                .map { name, suffix, gff -> tuple(name, gff) }
        )
    )
}
