// Subworkflow for raccoon

// Importing the required processes

include { mafftAlign } from '../modules/mafft/main'
include { raccoonSeqQC; raccoonAlignQC; raccoonMasking; raccoonTreeQC; outgroupRemoval; raccoonFinalFilter } from '../modules/raccoon/main'
include { raccoonIQTREE } from '../modules/nf-core/iqtree/main'

workflow raccoonQC {
    take:
        unalignedFasta // tuple of metadata and fasta
        outgroups // pathoplexusID

    main:
        // Initial Sequence QC and header normalization
        raccoonSeqQC(
            unalignedFasta.map { _metadata, fasta -> fasta },
            unalignedFasta.map { metadata, _fasta -> metadata },
            outgroups
        )
        normalizedOutgroups = raccoonSeqQC.out.normalizedOutgroups

        // Alignment QC
        mafftAlign(raccoonSeqQC.out.seqQCFasta)
        raccoonAlignQC(mafftAlign.out.alignedFasta)
        raccoonMasking(mafftAlign.out.alignedFasta, raccoonAlignQC.out.maskSites)
        maskedAlignment = raccoonMasking.out.maskSites
            .map { maskedAlignment, _maskSites -> maskedAlignment }

        // Now to make the tree and perform ADAR masking
        raccoonIQTREE(maskedAlignment, normalizedOutgroups)

        // Removing the outgroup
        outgroupRemoval(raccoonIQTREE.out.phylo, normalizedOutgroups)
        raccoonTreeQC(raccoonMasking.out.maskSites, outgroupRemoval.out.noOutgroupPhylo, normalizedOutgroups)

        // Now to do the final site masking!
        raccoonFinalFilter(maskedAlignment, raccoonTreeQC.out.phyloFlags, normalizedOutgroups, raccoonSeqQC.out.seqQCMetadata)

    emit:
        qcedAlignment = raccoonFinalFilter.out.finalMasked
        metadataSamples = raccoonFinalFilter.out.finalMetadata
        metadataOutgroups = raccoonFinalFilter.out.outgroupMetadata
        outgroups = raccoonFinalFilter.out.finalOutgroups
}