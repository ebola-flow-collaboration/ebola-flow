// Simply a way to concatenate FASTA files
process concatFastaAndMetadata {
    input:
    tuple path(metadata), path(fastas)
    
	output:
    tuple path("concatMetadata.tab"), path("concat.fasta"), emit: concat
	env 'outgroups', emit: outgroups

    script:
    """
    # First, let's concatenate the FASTA files
	cat $fastas > concat.fasta

	# Then, we concatenate the metadata too
	cat $metadata[0] <(tail -n +2 $metadata[1]) > concatMetadata.tab # Don't want to include header twice

	# We also want to pull out the outgroups for the raccoon analysis
	outgroups=\$(cut -f 1 <(tail -n +2 $metadata[1]))
    """
}