// Simply a way to concatenate FASTA files
process concatFastaAndMetadata {
    input:
    tuple path(metadata), path(fastas)
    
	output:
    tuple path("concatMetadata.tsv"), path("concat.fasta"), emit: concat
	env 'outgroups', emit: outgroups

    script:
    def metadataConcat = metadata.size() > 1
        ? "cat ${metadata[0]} <(tail -n +2 ${metadata[1]}) > concatMetadata.tsv"
        : "cat ${metadata[0]} > concatMetadata.tsv"
    def outgroupIds = metadata.size() > 1
        ? "cut -f 1 <(tail -n +2 ${metadata[1]})"
        : "printf ''"
    """
    # First, let's concatenate the FASTA files
	cat $fastas > concat.fasta

	# Then, we concatenate the metadata too
	${metadataConcat}

	# We also want to pull out the outgroups for the raccoon analysis
	outgroups=\$(${outgroupIds})
    """
}