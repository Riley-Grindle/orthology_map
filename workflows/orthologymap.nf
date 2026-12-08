
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PRINT PARAMS SUMMARY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


include { paramsSummaryLog; paramsSummaryMap; fromSamplesheet } from 'plugin/nf-validation'

def summary_params = paramsSummaryMap(workflow)


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CONFIG FILES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/



/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//

include { ORTHOFINDER } from '../modules/local/orthofinder.nf'
include { EGGNOGMAPPER } from '../modules/local/eggnogmapper.nf'
include { DIAMOND } from '../modules/local/diamond.nf'
include { TREEGRAFTER } from "../modules/local/treegrafter.nf"
include { ORTHOLOGER } from "../modules/local/orthologer.nf"
include { PRE_PROC } from "../modules/local/pre_proc_refs.nf"
include { PREP_INPUT } from "../modules/local/prep_input.nf"
include { POST_PROC } from "../modules/local/post_proc.nf"
include { STAGE_OUTS } from "../modules/local/stage_outs.nf"
include { PANTHER_API } from "../modules/local/panther_api.nf"
include { COLLECT_CHUNKS } from "../modules/local/collect_chunks.nf"
include { CUSTOM_DUMPSOFTWAREVERSIONS } from "../modules/nf-core/custom/dumpsoftwareversions/main"
include { GUNZIP as GUNZIP_REF } from "../modules/local/gunzip.nf"
include { GUNZIP as GUNZIP_IN } from "../modules/local/gunzip.nf"
include { GFFREAD } from "../modules/local/gffread/main"
include { GFFREAD as GFFREAD_1 } from "../modules/local/gffread/main"
include { GTF_TO_GENELISTS as GTF_TO_GENELISTS_QUERY } from "../modules/local/gtf_to_genelists.nf"
include { GTF_TO_GENELISTS as GTF_TO_GENELISTS_REF   } from "../modules/local/gtf_to_genelists.nf"
include { DIAMOND_BLASTP } from "../modules/local/diamond_blastp.nf"
include { IADHORE } from "../modules/local/iadhore.nf"
include { TREEGRAFTER_SYNTENY_PAIRS } from "../modules/local/treegrafter_synteny_pairs.nf"
include { MULTIPLICON_TO_GENES } from "../modules/local/multiplicon_to_genes.nf"
include { SYNTENY_POST } from "../modules/local/synteny_post.nf"
include { FOLDSEEK_DOWNLOAD_PROSTT5 } from "../modules/local/foldseek_download_prostt5.nf"
include { FOLDSEEK_CREATEDB as FOLDSEEK_CREATEDB_QUERY } from "../modules/local/foldseek_createdb.nf"
include { FOLDSEEK_CREATEDB as FOLDSEEK_CREATEDB_REF   } from "../modules/local/foldseek_createdb.nf"
include { FOLDSEEK_SEARCH } from "../modules/local/foldseek_search.nf"
include { CACHE_REFERENCE } from "../modules/local/cache_reference.nf"
include { CACHE_REFERENCE as CACHE_QUERY_REFERENCE } from "../modules/local/cache_reference.nf"

include { TRANSDECODER } from "../subworkflows/local/transdecoder.nf"
include { TRANSDECODER as REF_TRANSDECODER } from "../subworkflows/local/transdecoder.nf"
include { CONSENSUS_VOTE } from "../subworkflows/local/consensus_vote.nf"

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Info required for completion email and summary
def multiqc_report = []

workflow ORTHOLOGYMAP {

    ch_versions  = Channel.empty()

    ch_refs      = Channel
                    .fromSamplesheet("sample_sheet")

    // Map each reference species' NCBI taxon ID to the gene-ID prefix PANTHER
    // uses for that species in its family trees (e.g. 10090 -> "MGI"), so
    // PANTHER_API can restrict "genes under the graft point" to just the
    // reference species instead of every species in that part of the tree.
    // Species not in this table (e.g. a reference not yet covered) resolve to
    // nothing and PANTHER_API falls back to its prior, unfiltered behavior.
    def panther_prefix_map = new groovy.json.JsonSlurper()
                    .parse(new File("${projectDir}/assets/panther_species_prefixes.json"))
    ch_ref_panther_prefixes = ch_refs
                    .map { meta, gtf, fasta -> meta.id.toString() }
                    .collect()
                    .map { taxa -> taxa.collect { panther_prefix_map[it]?.prefix }.findAll { it }.unique().join(',') }

    ch_input_fa  = Channel.of(params.input)
                        .map { [[id: params.project_id], it] }
    ch_input_gtf = Channel.of(params.gtf)
                        .map { [[id: params.project_id], it] }
    ch_input     = ch_input_gtf.join(ch_input_fa)

    // Reference-species cache: REF_TRANSDECODER's output (peptide fasta +
    // gtf) is expensive -- its HMMER_HMMSCAN Pfam domain scan alone measured
    // ~16 CPU-hours for a single mouse-sized reference -- and is entirely
    // query-independent, so once built for a given reference it's reused by
    // every future run against that reference regardless of query species or
    // project (params.reference_cache_dir unset reproduces the old
    // always-recompute behavior exactly, since the predicate below is then
    // always false). Branch here, before GUNZIP_REF even pulls the genome
    // fasta from S3, so a cache hit skips that too.
    ch_refs_branched = ch_refs.branch { meta, gtf, fasta ->
        cached:     params.reference_cache_dir && file("${params.reference_cache_dir}/${meta.id}/transdecoder/.complete").exists()
        not_cached: true
    }

    // Same cache, same reasoning, for the query -- its own meta.id is
    // project_id (not stable across runs), so this only activates when
    // query_taxa_id gives it a real, reusable species key. A species
    // cached here from a previous run where it was the QUERY is just as
    // usable if it later shows up as a REFERENCE (same cache dir, same
    // taxa_id key, same files), and vice versa.
    ch_input_branched = ch_input.branch { meta, gtf, fasta ->
        cached:     params.reference_cache_dir && params.query_taxa_id && file("${params.reference_cache_dir}/${params.query_taxa_id}/transdecoder/.complete").exists()
        not_cached: true
    }

    GUNZIP_REF( ch_refs_branched.not_cached )
    GUNZIP_IN( ch_input_branched.not_cached )


    GFFREAD(
        GUNZIP_REF.out.gtf.map { it[1] },
        GUNZIP_REF.out.fasta)

    GFFREAD_1(
        GUNZIP_IN.out.gtf.map { it[1] },
        GUNZIP_IN.out.fasta)

    GFFREAD_1.out.transcripts.join(GUNZIP_IN.out.gtf)
        .set { ch_query_tx_gtf }

    TRANSDECODER(
        ch_query_tx_gtf,
        params.pfam,
        params.project_id
    )

    // Persist into the cache under query_taxa_id (not project_id -- see
    // param doc). No-op (ext.when-gated) unless both reference_cache_dir
    // and query_taxa_id are set.
    CACHE_QUERY_REFERENCE(
        TRANSDECODER.out.peptide_fasta.map { meta, pep, gtf -> [ [ id: params.query_taxa_id ?: meta.id ], pep, gtf ] },
        params.reference_cache_dir
    )

    ch_query_cached_pep_gtf = ch_input_branched.cached.map { meta, gtf, fasta ->
        // cache_dir stays a plain String here, not file(...) -- interpolating
        // an S3 Path object's toString() back into a new string drops the
        // 's3://' scheme entirely (confirmed: produced a bare '/bucket/...'
        // path that then failed with "No such file or directory").
        def cache_dir = "${params.reference_cache_dir}/${params.query_taxa_id}/transdecoder"
        [ meta, file("${cache_dir}/${params.query_taxa_id}.final.transdecoder.pep.fasta"), file("${cache_dir}/${params.query_taxa_id}.gtf") ]
    }
    // Same multi-consumer checkpoint reasoning as ch_ref_peptide_fasta above.
    ch_query_peptide_fasta = TRANSDECODER.out.peptide_fasta.mix(ch_query_cached_pep_gtf)
        .collect(flat: false).flatMap { it }


    ch_ref_tx  = GFFREAD.out.transcripts
    ch_ref_gtf = GUNZIP_REF.out.gtf
    ch_ref_tx.join(ch_ref_gtf)
            .set { ch_ref_tx_gtf }

    REF_TRANSDECODER(
        ch_ref_tx_gtf,
        params.pfam,
        params.project_id
    )

    // Persist freshly-computed references into the cache for future runs.
    // No-op (ext.when-gated) when params.reference_cache_dir is unset.
    CACHE_REFERENCE(
        REF_TRANSDECODER.out.peptide_fasta,
        params.reference_cache_dir
    )

    // References that were already cached never touched GUNZIP_REF/GFFREAD/
    // REF_TRANSDECODER above -- reconstruct the same [meta, pep, gtf] shape
    // directly from the cache directory so every downstream consumer sees
    // one unified channel with all configured references present, freshly
    // computed or not.
    ch_ref_cached_pep_gtf = ch_refs_branched.cached.map { meta, gtf, fasta ->
        // cache_dir stays a plain String here, not file(...) -- see the
        // identical note on ch_query_cached_pep_gtf below for why.
        def cache_dir = "${params.reference_cache_dir}/${meta.id}/transdecoder"
        [ meta, file("${cache_dir}/${meta.id}.final.transdecoder.pep.fasta"), file("${cache_dir}/${meta.id}.gtf") ]
    }
    // Checkpointed once here (same collect(flat:false).flatMap{it} pattern,
    // and same reasoning, as ch_query_pep/ch_ref_pep below): this channel
    // now has several independent downstream consumers (PRE_PROC twice,
    // GTF_TO_GENELISTS_REF, ch_ref_pep below, and DIAMOND inside the
    // `if (params.diamond_custom)` block right below) -- a queue channel
    // sourced straight from a process output (or a mix of two), read by a
    // second consumer inside a separate top-level `if` block, is exactly
    // the pattern that deadlocked under -resume elsewhere in this
    // workflow.
    ch_ref_peptide_fasta = REF_TRANSDECODER.out.peptide_fasta.mix(ch_ref_cached_pep_gtf)
        .collect(flat: false).flatMap { it }

    ch_formatted_refs = Channel.empty()


    PRE_PROC(
        ch_ref_peptide_fasta.map { [it[0], it[1]] },
        ch_ref_peptide_fasta.map { [it[0], it[2]] }
    )


    PREP_INPUT(
        PRE_PROC.out,
        ch_query_peptide_fasta.first().map { [it[0], it[1]] },
        params.project_id
    )

    ch_ortho_f   = ORTHOFINDER(
                        PREP_INPUT.out.ortho_f,
                        params.project_id
                    )
    ch_versions = ch_versions.mix(ORTHOFINDER.out.versions)

    ch_diamond = Channel.empty()
    if (params.diamond_custom){
        DIAMOND(
            ch_ref_peptide_fasta.map { [it[0], it[1]] }
        )
        ch_diamond = DIAMOND.out.egg
    }

    // With params.diamond_custom, DIAMOND above runs once per configured
    // reference, so EGGNOGMAPPER below also runs once per reference (each
    // against that reference's own db) -- fixing a real bug where a single
    // global EGGNOGMAPPER call non-deterministically grabbed whichever
    // reference's db happened to arrive first on the channel when N>1
    // references were configured, silently comparing the query against the
    // wrong reference for every other one. Without it, EGGNOGMAPPER runs
    // once globally against its own bundled cross-species db (not tied to
    // any one reference), so the placeholder meta below is discarded and
    // that single result is broadcast identically to every reference
    // instead -- same behavior as before this change, just reshaped so
    // STAGE_OUTS/POST_PROC/CONSENSUS_VOTE can treat every reference the
    // same way regardless of mode.
    EGGNOGMAPPER(
        PREP_INPUT.out.egg.first(),
        params.project_id,
        ch_diamond.ifEmpty([[id: params.project_id], []])
    )
    ch_versions = ch_versions.mix(EGGNOGMAPPER.out.versions)

    ch_egg = params.diamond_custom
        ? EGGNOGMAPPER.out.egg
        : ch_refs.map { meta, gtf, fasta -> meta }.combine(EGGNOGMAPPER.out.egg.map { meta, file -> file })


    ch_tree      = TREEGRAFTER(
                        PREP_INPUT.out.tree.first(),
                        params.sup_data_panther,
                        params.project_id
                    )
    //ch_versions.mix(TREEGRAFTER.out.versions)
    // by: 300 keeps PANTHER_API to roughly 100 chunks/machines for a
    // zebrafish-sized (~29k classified protein) run, down from 2901 at the
    // old by: 10 -- each chunk is now its own spot-instance submission, and
    // ~2900 of those (one per 10 genes) was spinning up far more machines
    // than the work justified. PANTHER_API's own `maxForks 100`
    // (modules/local/panther_api.nf) is the hard concurrency cap regardless
    // of how many chunks a given species' input splits into.
    ch_panther   = PANTHER_API(ch_tree.splitText(by: 300, file: 'chunk.out'), ch_ref_panther_prefixes)
    COLLECT_CHUNKS(ch_panther.collect())


    ch_ortho_l   = ORTHOLOGER(
                        PREP_INPUT.out.ortho_l_data,
                        PREP_INPUT.out.ortho_l_work,
                        PREP_INPUT.out.ortho_l_work.first().map { it[1] },
                        params.project_id
                    )
    ch_versions = ch_versions.mix(ORTHOLOGER.out.versions)



    // Single shared subscription to each TRANSDECODER output, reused by both
    // the synteny and structural-comparison steps below. A queue channel
    // sourced directly from a (possibly cached) process output, when
    // referenced from two separate top-level `if` blocks, deadlocked under
    // -resume in testing: Nextflow reported the second consumer's port as a
    // queue that "closed" having delivered zero items, even though the
    // first consumer (inside the other `if` block) received its item fine
    // -- reproduced across multiple relaunches, independent of whether the
    // two references shared one Groovy variable or each derived their own
    // .map(). The fix that actually held was eliminating the separate `if`
    // blocks entirely (see below): every process that consumes these is now
    // an unconditional Groovy statement, gated instead via its own
    // `ext.when` (conf/modules.config). collect(flat:false).flatMap{it}
    // here is kept as a defensive value-channel checkpoint regardless,
    // since it's still the same upstream channel consumed by two processes.
    // (collect() defaults to flat:true, which would flatten each [meta,pep]
    // tuple into bare elements before flatMap re-splits one level --
    // flat:false keeps each tuple intact so flatMap re-emits it whole.)
    ch_query_pep = ch_query_peptide_fasta.map { meta, pep, gtf -> [ meta, pep ] }.collect(flat: false).flatMap { it }
    ch_ref_pep   = ch_ref_peptide_fasta.map { meta, pep, gtf -> [ meta, pep ] }.collect(flat: false).flatMap { it }

    // -------------------------------------------------------------------------
    // SYNTENY (i-ADHoRe) — runs once per reference species; feeds into
    // consensus voting as the 5th evidence source. Every process below is
    // gated by ext.when = { params.run_synteny } (conf/modules.config), not
    // a Groovy `if` -- disabling it just means these don't execute, so
    // their output channels are empty, which the unconditional
    // `ch_synteny = ...` / `ch_versions.mix(...)` lines below already
    // handle fine (mixing/joining an empty channel is a no-op).
    // -------------------------------------------------------------------------

    // Build per-scaffold gene-order list files for query and each reference
    GTF_TO_GENELISTS_QUERY(
        ch_query_peptide_fasta.map { meta, pep, gtf -> [ meta, gtf ] }
    )
    GTF_TO_GENELISTS_REF(
        ch_ref_peptide_fasta.map { meta, pep, gtf -> [ meta, gtf ] }
    )

    // GTF_TO_GENELISTS_REF.out.genelists gets two independent consumers below
    // (the blast-table join, and -- when synteny_treegrafter_pairs is on --
    // the treegrafter-pairs join), the same multi-consumer-of-a-process-
    // output hazard as ch_query_pep/ch_ref_pep above; same fix, checkpoint
    // it once so neither consumer reads the raw upstream queue channel.
    ch_ref_genelists = GTF_TO_GENELISTS_REF.out.genelists.collect(flat: false).flatMap { it }

    // DIAMOND all-vs-all blast table: query proteins vs each reference (one job per ref)
    DIAMOND_BLASTP(ch_query_pep.first(), ch_ref_pep)

    // Additive TreeGrafter+PANTHER12 synteny pairs -- gated purely via
    // ext.when = { params.run_synteny && params.synteny_treegrafter_pairs }
    // (conf/modules.config), same unconditional-Groovy-call convention as
    // every other process in this block, not a Groovy `if` wrapper (see the
    // multi-consumer-deadlock note above this block: wrapping a SECOND
    // consumer of ch_ref_genelists in its own top-level `if` is exactly the
    // pattern that caused it).
    ch_ref_prefix = ch_refs
        .map { meta, gtf, fasta -> [meta, (panther_prefix_map[meta.id.toString()]?.prefix ?: '')] }
    TREEGRAFTER_SYNTENY_PAIRS(
        ch_tree.first(),
        PREP_INPUT.out.tree.first(),
        ch_ref_genelists.join(ch_ref_prefix)
    )
    // When the feature is off (the default), TREEGRAFTER_SYNTENY_PAIRS never
    // executes for any reference, so its output channel is empty --
    // join(remainder: true) still emits every reference from the left side
    // with `pairs` set to null, mapped here to the bundled empty
    // assets/NO_FILE placeholder so IADHORE always gets a 4th path element.
    ch_treegrafter_pairs = ch_ref_genelists
        .join(TREEGRAFTER_SYNTENY_PAIRS.out.pairs, remainder: true)
        .map { meta, genelists, pairs -> [meta, pairs ?: file("${projectDir}/assets/NO_FILE")] }

    // Join reference genelists with their blast table and treegrafter pairs
    // (all keyed by ref_meta)
    ch_ref_iadhore = ch_ref_genelists
        .join(DIAMOND_BLASTP.out.blast)
        .join(ch_treegrafter_pairs)
    // shape: [ ref_meta, genelists_dir, blast_table, treegrafter_pairs ]

    // Broadcast single query genelists against every reference
    IADHORE(
        GTF_TO_GENELISTS_QUERY.out.genelists.first(),
        ch_ref_iadhore
    )
    MULTIPLICON_TO_GENES(
        IADHORE.out.outdir.join(GTF_TO_GENELISTS_REF.out.genelists),
        GTF_TO_GENELISTS_QUERY.out.genelists.first()
    )
    SYNTENY_POST(IADHORE.out.synteny, params.sup_ensembl_data)
    ch_synteny  = SYNTENY_POST.out.synteny
    ch_versions = ch_versions.mix(IADHORE.out.versions)
    ch_versions = ch_versions.mix(DIAMOND_BLASTP.out.versions.first())
    ch_versions = ch_versions.mix(GTF_TO_GENELISTS_QUERY.out.versions.first())

    // -------------------------------------------------------------------------
    // Structural comparison (foldseek). Default evidence is ProstT5's
    // predicted 3Di sequence (no folding at all); fold_method='alphafold'
    // switches to user-supplied PDB structures in query_pdb_dir/ref_pdb_dir,
    // falling back to ProstT5 for any protein missing one. Standalone
    // diagnostic output -- not wired into CONSENSUS_VOTE. Every foldseek
    // process is gated by ext.when = { params.run_structural }, same
    // reasoning as the synteny block above.
    // -------------------------------------------------------------------------
    if (params.run_structural && !params.prostt5_weights_dir) {
        error "params.prostt5_weights_dir must be set when params.run_structural is true -- a persistent (S3/JuiceFS) location for the one-time ProstT5 weight download, reused across runs instead of re-downloaded."
    }

    // Skip the (multi-GB) ProstT5 weight download if a previous run already
    // populated this persistent location. This Groovy-level branching only
    // decides which VALUE ch_prostt5_weights resolves to -- it doesn't
    // touch ch_query_pep/ch_ref_pep, so it isn't the pattern that deadlocked
    // above, and FOLDSEEK_DOWNLOAD_PROSTT5 is only ever called from one
    // place (no multi-consumer concern for it either).
    if (params.run_structural && !file("${params.prostt5_weights_dir}/.download_complete").exists()) {
        FOLDSEEK_DOWNLOAD_PROSTT5()
        ch_prostt5_weights = FOLDSEEK_DOWNLOAD_PROSTT5.out.weights
        ch_versions = ch_versions.mix(FOLDSEEK_DOWNLOAD_PROSTT5.out.versions)
    } else if (params.run_structural) {
        ch_prostt5_weights = Channel.value(file("${params.prostt5_weights_dir}/weights"))
    } else {
        ch_prostt5_weights = Channel.value(file("${projectDir}/assets/NO_FILE"))
    }

    // A real directory is only passed through in alphafold mode; the
    // bundled empty assets/NO_FILE placeholder means "not supplied" --
    // FOLDSEEK_CREATEDB tells the two apart with `[ -d ... ]`, not by name.
    ch_query_pdb_dir = (params.fold_method == 'alphafold' && params.query_pdb_dir)
        ? Channel.value(file(params.query_pdb_dir))
        : Channel.value(file("${projectDir}/assets/NO_FILE"))
    ch_ref_pdb_dir = (params.fold_method == 'alphafold' && params.ref_pdb_dir)
        ? Channel.value(file(params.ref_pdb_dir))
        : Channel.value(file("${projectDir}/assets/NO_FILE"))

    // Persistent cache of already-predicted ProstT5 3Di sequences, shared
    // across all species/projects (see bin/split_3di_cache.py). Falls back
    // to the same NO_FILE placeholder if nothing has populated it yet --
    // FOLDSEEK_CREATEDB then just treats every protein as needing fresh
    // prediction, same as before this existed.
    ch_prostt5_3di_cache_dir = (params.prostt5_3di_cache_dir && file(params.prostt5_3di_cache_dir).exists())
        ? Channel.value(file(params.prostt5_3di_cache_dir))
        : Channel.value(file("${projectDir}/assets/NO_FILE"))

    FOLDSEEK_CREATEDB_QUERY(
        ch_query_pep,
        ch_prostt5_weights.first(),
        ch_prostt5_3di_cache_dir.first(),
        ch_query_pdb_dir.first(),
        params.fold_method
    )
    FOLDSEEK_CREATEDB_REF(
        ch_ref_pep,
        ch_prostt5_weights.first(),
        ch_prostt5_3di_cache_dir.first(),
        ch_ref_pdb_dir.first(),
        params.fold_method
    )
    FOLDSEEK_SEARCH(
        FOLDSEEK_CREATEDB_QUERY.out.db.first(),
        FOLDSEEK_CREATEDB_REF.out.db
    )

    ch_versions = ch_versions.mix(FOLDSEEK_CREATEDB_QUERY.out.versions.first())
    ch_versions = ch_versions.mix(FOLDSEEK_CREATEDB_REF.out.versions.first())
    ch_versions = ch_versions.mix(FOLDSEEK_SEARCH.out.versions.first())

    // -------------------------------------------------------------------------

    ch_ortho_f   = ch_ortho_f.ortho_f.ifEmpty(PREP_INPUT.out.blank)
                                    .branch {
                                        ortho_f: it
                                        na     : !it
                                    }

    ch_out_dir   = STAGE_OUTS(
                        ch_ortho_f.ortho_f,
                        ch_ortho_l.loger,
                        ch_egg,
                        COLLECT_CHUNKS.out.first()
                    )


    POST_PROC(
        ch_out_dir,
        PREP_INPUT.out.ortho_l_data,
        PREP_INPUT.out.egg.first(),
        params.sup_ensembl_data,
        params.taxa_db,
        ch_tree.first(),
        params.sup_data_panther,
        ch_ref_panther_prefixes
    )


    CONSENSUS_VOTE(
        POST_PROC.out.ortho_l,
        POST_PROC.out.ortho_f,
        POST_PROC.out.eggnog,
        POST_PROC.out.tree.first(),
        ch_synteny,
        ch_query_peptide_fasta.first().map { it[1] }
    )


    /* CUSTOM_DUMPSOFTWAREVERSIONS(ch_versions.unique().collectFile(name: 'collated_versions.yml')) */

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COMPLETION EMAIL AND SUMMARY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/



/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
