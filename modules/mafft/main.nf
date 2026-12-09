// Making our alignment
process mafftAlign{
	//conda "${moduleDir}/environment.yml"

	input:
		path unAlignedFasta

	output:
		path "aligned.fasta", emit: alignedFasta
	
	script:
	"""
	mafft --auto --thread $task.cpus $unAlignedFasta > aligned.fasta
	"""
}