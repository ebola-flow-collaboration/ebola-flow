process CLEAN_METADATA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1' :
        'biocontainers/pandas:2.2.1' }"

    input:
    tuple val(meta), path(metadata_jsons), val(types)  // one JSON per fetch; types: 'main' / 'outgroup', same order
    val(ref_id)                                         // reference accession, removed from the outgroup set

    output:
    tuple val(meta), path("*_metadata_raw.tsv")   , emit: metadata_raw
    tuple val(meta), path("*_metadata_full.tsv")  , emit: metadata_full
    tuple val(meta), path("*_metadata_trimmed.tsv")       , emit: metadata
    tuple val(meta), path("*_ids_to_remove.txt")  , emit: ids_to_remove
    tuple val(meta), path("*_excluded_samples.csv"), emit: excluded_samples
    tuple val(meta), path("*_outgroup_ids.txt")   , emit: outgroup_ids
    tuple val(meta), path("*_outgroup_dates.tsv") , emit: outgroup_dates
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args              = task.ext.args ?: [:]
    def prefix            = task.ext.prefix ?: "${meta.id}"
    def sample_id_field   = args.sample_id_field ?: 'accessionVersion'
    def date_field        = args.date_field ?: 'sampleCollectionDate'
    def filter_dates      = args.filter_invalid_dates ?: false
    def jsonList          = metadata_jsons instanceof List ? metadata_jsons : [metadata_jsons]
    def typeList          = types instanceof List ? types : [types]
    """
    #!/usr/bin/env python3

    import re
    import json
    import pandas as pd
    from importlib.metadata import version as _pkg_version

    # --- Convert each JSON to a DataFrame and tag it as main or outgroup ---
    json_files = '${jsonList.join(',')}'.split(',')
    types = '${typeList.join(',')}'.split(',')
    frames = []
    mainColumns = None
    for json_file, set_type in zip(json_files, types):
        with open(json_file) as f:
            data = json.load(f)
        frame = pd.DataFrame(data['data'])
        if set_type == 'main' and mainColumns is None:
            mainColumns = list(frame.columns)
        frame['is_outgroup'] = (set_type == 'outgroup')
        frames.append(frame)
    df_all = pd.concat(frames, ignore_index=True)

    # Main records come first, so a record present in both sets is kept as main
    df_all = df_all.sort_values('is_outgroup', kind='stable')
    df_all = df_all.drop_duplicates(subset='${sample_id_field}', keep='first')
    # Keep only the columns of the main fetch so its outputs match a main-only run
    df_main = df_all[~df_all['is_outgroup']][mainColumns]
    df_out = df_all[df_all['is_outgroup']].drop(columns='is_outgroup').copy()

    # --- Write raw (unfiltered) metadata straight from the Pathoplexus pull (main set only) ---
    df = df_main
    df.to_csv('${prefix}_metadata_raw.tsv', sep='\\t', index=False)

    ids_to_remove = set()

    # --- Outgroup cleaning: drop the reference, round partial dates, drop undated records ---
    ref_base = '${ref_id}'.split('.')[0]  # e.g. NC_014373
    def is_reference(row):
        insdc_full = row.get('insdcAccessionFull', '') or ''
        insdc_base = row.get('insdcAccessionBase', '') or ''
        return ref_base in str(insdc_full) or ref_base in str(insdc_base)

    def round_date(date_value):
        date_value = str(date_value or '')
        if re.match(r'^\\d{4}-\\d{2}-\\d{2}\$', date_value):
            return date_value
        if re.match(r'^\\d{4}-\\d{2}\$', date_value):
            return date_value + '-15'
        if re.match(r'^\\d{4}\$', date_value):
            return date_value + '-07-01'
        return None

    if len(df_out) > 0:
        df_out['${date_field}'] = df_out['${date_field}'].apply(round_date)
        isReferenceMask = df_out.apply(is_reference, axis=1)
        isUndatedMask = df_out['${date_field}'].isna()
        # Outgroup removals are not reported as excluded samples; they only leave the FASTA
        ids_to_remove.update(df_out.loc[isReferenceMask | isUndatedMask, '${sample_id_field}'].astype(str))
        df_out = df_out[~(isReferenceMask | isUndatedMask)]

    # Provenance records for samples removed by the invalid-date filter.
    excluded_records = {}

    def record_exclusion(seq_id, accession, reason, source):
        rec = excluded_records.get(seq_id)
        if rec is None:
            excluded_records[seq_id] = {
                'accessionVersion': seq_id,
                'accession': accession,
                'reason_for_removal': reason,
                'source_for_reason': source,
            }
        else:
            if reason and reason not in rec['reason_for_removal'].split('; '):
                rec['reason_for_removal'] = '; '.join(
                    [r for r in [rec['reason_for_removal'], reason] if r]
                )
            if source and source not in rec['source_for_reason'].split('; '):
                rec['source_for_reason'] = '; '.join(
                    [s for s in [rec['source_for_reason'], source] if s]
                )

    # --- Filter invalid dates (not YYYY-MM-DD) ---
    if ${filter_dates ? 'True' : 'False'}:
        date_pattern = re.compile(r'^\\d{4}-\\d{2}-\\d{2}\$')
        invalid_date_mask = ~df['${date_field}'].astype(str).apply(
            lambda x: bool(date_pattern.match(x))
        )
        for _, dt_row in df.loc[invalid_date_mask].iterrows():
            seq_id = str(dt_row['${sample_id_field}'])
            accession = str(dt_row['accession']) if 'accession' in df.columns else ''
            bad_date = str(dt_row['${date_field}'])
            ids_to_remove.add(seq_id)
            record_exclusion(
                seq_id,
                accession,
                'Invalid collection date (not YYYY-MM-DD): ' + bad_date,
                'clean_metadata date filter',
            )

    # --- Apply filtering ---
    df_clean = df[~df['${sample_id_field}'].isin(ids_to_remove)]

    # --- Write full cleaned metadata (main set only) ---
    df_clean.to_csv('${prefix}_metadata_full.tsv', sep='\\t', index=False)

    # --- Write trimmed cleaned metadata (subset of fields for downstream use) ---
    # Outgroup records are appended here so the QC and tree steps see one merged dataset
    trimmed_fields = [
        'accessionVersion',
        'sampleCollectionDate',
        'geoLocAdmin1',
        'geoLocAdmin2',
        'geoLocCity',
        'geoLocCountry',
        'hostAge',
        'submittedAtTimestamp',
    ]
    df_merged = pd.concat([df_clean, df_out], ignore_index=True)
    # Only keep fields that are present in the metadata
    df_trimmed = df_merged[[f for f in trimmed_fields if f in df_merged.columns]]
    df_trimmed.to_csv('${prefix}_metadata_trimmed.tsv', sep='\\t', index=False)

    # --- Write outgroup IDs and rounded dates (empty files when there is no outgroup) ---
    with open('${prefix}_outgroup_ids.txt', 'w') as f:
        for seq_id in df_out['${sample_id_field}'].astype(str):
            f.write(seq_id + '\\n')
    with open('${prefix}_outgroup_dates.tsv', 'w') as f:
        f.write('name\\tdate\\n')
        for seq_id, seq_date in zip(df_out['${sample_id_field}'].astype(str), df_out['${date_field}']):
            f.write(f'{seq_id}\\t{seq_date}\\n')

    # --- Write IDs to remove (for seqkit grep) ---
    with open('${prefix}_ids_to_remove.txt', 'w') as f:
        for seq_id in sorted(ids_to_remove):
            f.write(seq_id + '\\n')

    # --- Write excluded samples provenance CSV ---
    # Write invalid-date removals with the reason and source for each excluded sample.
    excluded_cols = [
        'accessionVersion',
        'accession',
        'reason_for_removal',
        'source_for_reason',
    ]
    excluded_out = pd.DataFrame(
        list(excluded_records.values()), columns=excluded_cols
    ).sort_values('accessionVersion')
    excluded_out.to_csv('${prefix}_excluded_samples.csv', index=False)

    with open('versions.yml', 'w') as f:
        f.write('"${task.process}":\\n')
        f.write(f'  python: {__import__("platform").python_version()}\\n')
        f.write(f'  pandas: {_pkg_version("pandas")}\\n')
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_metadata_raw.tsv
    touch ${prefix}_metadata_full.tsv
    touch ${prefix}_metadata_trimmed.tsv
    touch ${prefix}_ids_to_remove.txt
    touch ${prefix}_excluded_samples.csv
    touch ${prefix}_outgroup_ids.txt
    touch ${prefix}_outgroup_dates.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | awk '{print \$2}')
        pandas: \$(python -c "from importlib.metadata import version; print(version('pandas'))")
    END_VERSIONS
    """
}