// Subworkflow for raccoon

// Importing the required processes

include { mafftAlign } from '${projectDir}/modules/mafft'
include { raccoonSeqQC; raccoonAlignQC; raccoonMasking; raccoonTreeQC; outgroupRemoval } from '${projectDir}/modules/raccoon'
include { raccoonFinalFilter } from '${projectDir}/modules/seqkit'
include { raccoonIQTREE } from '${projectDir}/nf-core/iqtree'

workflow raccoonQC {
	take:
		unAlignedFasta // tuple of fasta and metadata
		outgroups // pathoplexusID

	main:
	 	// Initial Sequence QC and header normalization
		raccoonSeqQC(unAlignedFasta[0], unAlignedFasta[1], outgroups)
		normalizedOutgroups = raccoonSeqQC.out.normalizedOutgroups

		// Alignment QC
		mafftAlign(raccoonSeqQC.out.seqQCFasta)
		raccoonAlignQC(mafftAlign.out.alignedFasta)
		raccoonMasking(mafftAlign.out.alignedFasta, raccoonAlignQC.out.maskSites)
		
		// Now to make the tree and perform ADAR masking
		raccoonIQTREE(raccoonMasking.out.maskedFasta[0], normalizedOutgroups)
		
		// Removing the outgroup
		outgroupRemoval(raccoonIQTREE.out.phylo, normalizedOutgroups)
		raccoonTreeQC(raccoonMasking.out.maskedFasta, outgroupRemoval.out.noOutgroupPhylo)

		// Now to do the final site masking!
		raccoonFinalFilter(raccoonMasking.out.maskedFasta[0], raccoonTreeQC.out.phyloFlags, normalizedOutgroups)

	emit:
		qcedAlignment = raccoonFinalFilter.out.finalMasked
}