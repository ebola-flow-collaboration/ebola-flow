# Plan: single-use Pathoplexus fetch/clean with early outgroup merge

**Status:** proposed, not implemented.

## Goal

Every process is used once, and outgroup sequences are merged with the main data
immediately after fetching, rather than at the alignment step.

## Design

Outgroups become rows in the same dataset, tagged `is_outgroup`. A list of outgroup IDs
(empty when there is no outgroup) replaces the separate outgroup branch.

```
meta channel: [main] (+ [outgroup])          <- one channel, 1 or 2 items
   └─ PATHOPLEXUS_FETCH           (runs per item; process used once)
        └─ collect -> CLEAN_METADATA   (one run, takes all JSONs)
              ├─ metadata (merged, trimmed)
              ├─ ids_to_remove
              ├─ outgroup_ids.txt   (may be empty)
              └─ excluded_samples.csv
        └─ collect -> SEQKIT_GREP -> TRIM_SEQUENCES (one run each, merged fasta)
```

### Module changes

1. **`PATHOPLEXUS_FETCH`**
   - Add `meta.type` (`main` or `outgroup`); take query parameters from `meta` instead of
     per-process `ext.args`.
   - Build the meta list in `main.nf`:
     ```groovy
     def metas = [[id: organism, type: 'main', date_from: ..., submitted_date: ..., length_from: ...]]
     if (fetch_outgroup) metas << [id: "${organism}_outgroup", type: 'outgroup',
                                   date_from: params.outgroup_date_from,
                                   date_to: params.outgroup_date_to,
                                   length_from: params.outgroup_length_from]
     PATHOPLEXUS_FETCH(channel.fromList(metas))
     ```
   - Take the fetch timestamp from the `main` item only (filter on `meta.type`).
   - Remove the `PATHOPLEXUS_FETCH_OUTGROUP` block from `conf/modules.config`; keep one block
     with the larger `cpus`/`memory`.

2. **`CLEAN_METADATA`** absorbs `CLEAN_OUTGROUP`
   - Inputs: `val(ref_id)` and `tuple val(meta), path(jsons), val(types)` (types in the same
     order as the JSONs).
   - Combine all records and add `is_outgroup`.
   - For outgroup records: drop the reference (`ref_base` match on `insdcAccessionFull` /
     `insdcAccessionBase`) and round partial dates (`YYYY-MM` -> `-15`, `YYYY` -> `-07-01`).
   - Deduplicate by `accessionVersion`; a record present in both main and outgroup counts as main.
   - Outputs: `metadata_raw`, `metadata_full`, `metadata` (trimmed), `ids_to_remove`
     (reference + invalid dates), `excluded_samples`, new `outgroup_ids`
     (`*_outgroup_ids.txt`, empty when none).
   - `outgroup_dates.tsv` is removed; downstream reads dates from the merged metadata.

3. **`SEQKIT_GREP`**
   - Input becomes `path(fastas)` (multiple files).
   - Script: `seqkit grep -v -f ids ${fastas} | seqkit rmdup -o ${prefix}_filtered.fasta`.
   - Feed with `PATHOPLEXUS_FETCH.out.fasta.map { _m, f -> f }.collect()` combined with
     `ids_to_remove`.

4. **`TRIM_SEQUENCES`**: unchanged, called once on the merged FASTA.

### `main.nf` changes

- Delete the outgroup includes and the `if ((build_tree || build_with_ref) && has_outgroup)`
  fetch/clean block. Delete `concatFastaAndMetadata` (data is already merged).
- Pass `CLEAN_METADATA.out.outgroup_ids` to `raccoonQC` instead of
  `concatFastaAndMetadata.out.outgroups`.
- Build `ch_fasta_for_alignment` directly from the single merged FASTA and metadata.
- `--fasta` path: supply an empty outgroup list (`channel.of(file('NO_FILE'))`); if raccoon
  cannot handle that, have the process read the file into a string.
- `TEMPEST_METADATA` outgroup dates: take from the merged metadata. Keep the `NO_FILE` branch
  unless TempEst is updated to read `is_outgroup`.
- Move the Nextclade / `ch_ref_id` block above the fetch section, since `CLEAN_METADATA` now
  needs the reference ID.
- `CLEAN_METADATA.out.excluded_samples` is unchanged, so `COMBINE_REMOVED_SEQUENCES` still works.

## Things to watch

- **Header mismatch:** the old `concatFastaAndMetadata` appended the outgroup `name\tdate` TSV
  under the main trimmed header, aligning columns only by position. Merging in `CLEAN_METADATA`
  gives every row the same columns.
- **Excluded-sample report:** the dropped reference must not appear in `excluded_samples.csv`
  as an invalid-date removal. Keep it in `ids_to_remove` only, or add a separate reason.
- **Config selectors:** update `withName` selectors in `conf/modules.config` for removed processes.
- **Tests:** update `tests/default.nf.test` and snapshots; process names, published directories
  and `clean_metadata` outputs (new outgroup ID file) change.
