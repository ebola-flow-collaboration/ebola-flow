/*
 * Fetch the main (and optionally outgroup) Pathoplexus sets, merge them, and clean.
 * Every process is used once: the outgroup is just a second item in the fetch channel.
 */
include { PATHOPLEXUS_FETCH } from '../modules/nf-core/pathoplexus_fetch/main'
include { CLEAN_METADATA    } from '../modules/nf-core/clean_metadata/main'
include { SEQKIT_GREP       } from '../modules/nf-core/seqkit_grep/main'
include { TRIM_SEQUENCES    } from '../modules/nf-core/trim_sequences/main'

workflow PATHOPLEXUS_FETCH_AND_CLEAN {

    take:
    ch_meta         // channel: [meta] for the main fetch (already gated on check_new_submissions)
    ch_ref_id       // channel: reference accession from Nextclade
    fetchOutgroup   // val: boolean, also fetch the outgroup set
    trimMaxLength   // val: truthy to trim sequences

    main:
    // Main set first; the outgroup meta is derived from it so it inherits any gating
    ch_fetchMeta = ch_meta.map { meta ->
        meta + [
            type:           'main',
            submitted_date: params.pathoplexus_submitted_date ?: '',
            length_from:    params.pathoplexus_length_from ?: ''
        ]
    }

    if (fetchOutgroup) {
        ch_outgroupMeta = ch_meta.map { _meta ->
            [
                id:          "${params.pathoplexus_organism}_outgroup",
                organism:    params.pathoplexus_organism,
                type:        'outgroup',
                date_from:   params.outgroup_date_from ?: '',
                date_to:     params.outgroup_date_to ?: '',
                length_from: params.outgroup_length_from ?: ''
            ]
        }
        ch_fetchMeta = ch_fetchMeta.mix(ch_outgroupMeta)
    }

    PATHOPLEXUS_FETCH(ch_fetchMeta)

    // One CLEAN_METADATA run over all JSONs; sorted by type so the order is deterministic
    ch_cleanInput = PATHOPLEXUS_FETCH.out.metadata
        .map { meta, json -> [meta.type, json] }
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { items ->
            tuple(
                [id: params.pathoplexus_organism],
                items.collect { item -> item[1] },
                items.collect { item -> item[0] }
            )
        }

    CLEAN_METADATA(ch_cleanInput, ch_ref_id)

    // One seqkit run over all FASTAs
    ch_seqkitInput = PATHOPLEXUS_FETCH.out.fasta
        .map { _meta, fasta -> fasta }
        .collect(flat: false)
        .map { fastas -> [fastas] }  // keep the FASTA list as one element through combine
        .combine(CLEAN_METADATA.out.ids_to_remove)
        .map { fastas, meta, ids -> tuple(meta, fastas, ids) }

    SEQKIT_GREP(ch_seqkitInput)
    ch_fasta = SEQKIT_GREP.out.fasta

    if (trimMaxLength) {
        TRIM_SEQUENCES(ch_fasta)
        ch_fasta = TRIM_SEQUENCES.out.fasta
    }

    emit:
    fasta            = ch_fasta
    metadata         = CLEAN_METADATA.out.metadata.map { _meta, tsv -> tsv }.first()
    metadata_raw     = CLEAN_METADATA.out.metadata_raw.map { _meta, tsv -> tsv }.first()
    metadata_full    = CLEAN_METADATA.out.metadata_full.map { _meta, tsv -> tsv }.first()
    excluded_samples = CLEAN_METADATA.out.excluded_samples
    outgroup_ids     = CLEAN_METADATA.out.outgroup_ids.map { _meta, ids -> ids.text.trim() }
    outgroup_dates   = CLEAN_METADATA.out.outgroup_dates.map { _meta, tsv -> tsv }
    timestamp        = PATHOPLEXUS_FETCH.out.timestamp
        .filter { meta, _ts -> meta.type == 'main' }
        .map { _meta, ts -> ts }
}
