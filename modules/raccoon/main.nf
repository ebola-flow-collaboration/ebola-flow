// Raccoon process for alignment QC

process raccoonSeqQC {
    conda "${moduleDir}/environment.yml"

    input:
    path unAlignedFasta
    path metadata
    val outgroups

    output:
    path "seqQC.fasta", emit: seqQCFasta
    path "seqQCMetadata.tsv", emit: seqQCMetadata
    path "*html", emit: seqQCHTML
    path "*issues.csv", emit: seqQCissues
    env 'outgroupSeqs', emit: normalizedOutgroups

    script:
    """
    raccoon seq-qc -f $unAlignedFasta -m $metadata \
        --metadata-id-field "accessionVersion" --metadata-location-field "geoLocCountry" \
        --metadata-date-field "sampleCollectionDate" -o seqQC.fasta

    # Now to find the outgroup sequences
    # outgroups is a newline-separated string of IDs, so write it to a file for grep -f
    printf '%s\\n' "$outgroups" > outgroupIDs.txt
    outgroupSeqs=\$(grep -Ff outgroupIDs.txt seqQC.fasta | tr -d ">" | paste -sd, -)

    # Update the metadata so accessionVersion matches the new seqQC.fasta headers (accession|country|date).
    # Pass 1 (fasta): map the original accession (text before the first '|') to the full new header.
    # Pass 2 (metadata, tab-delimited): keep the header row; rewrite column 1 and drop rows absent from the fasta.
    awk -F'\\t' -v OFS='\\t' '
        FNR == NR {
            if (\$0 ~ /^>/) {
                newHeader = substr(\$0, 2)
                split(newHeader, headerParts, "|")
                newHeaders[headerParts[1]] = newHeader
            }
            next
        }
        FNR == 1 { print; next }
        NF == 0 { next }
        (\$1 in newHeaders) { \$1 = newHeaders[\$1]; print }
    ' seqQC.fasta $metadata > seqQCMetadata.tsv

    """

    stub:
    """
    touch seqQC.fasta
    touch seqQCMetadata.tsv
    touch seq-qc_report.html
    touch seq_qc_metadata_issues.csv
    """
}

// This performs the alignment QC
process raccoonAlignQC {
    conda "${moduleDir}/environment.yml"

    input:
    path alignedFasta

    output:
    path "mask_sites.csv", emit: maskSites
    path "aln-qc_report.html", emit: alignQCHTML

    script:
    """
    raccoon aln-qc $alignedFasta -d ./
    """

    stub:
    """
    touch mask_sites.csv
    touch aln-qc_report.html
    """
}

// Need to mask the sites from the alignment QC. This is what will allow it
process raccoonMasking {
    conda "${moduleDir}/environment.yml"

    input:
    path alignedFasta
    path maskSites

    output:
    tuple path("maskedAlignment.fasta"), path(maskSites), emit: maskSites
    path "mask_report.html", emit: maskHTML

    script:
    """
    raccoon mask --mask-file $maskSites --mask-character N -o maskedAlignment.fasta \
        -d ./ $alignedFasta
    """

    stub:
    """
    touch maskedAlignment.fasta
    touch mask_report.html
    """
}

// Need to next remove the outgroup from the tree
process outgroupRemoval {
    conda "${moduleDir}/environment.yml"

    input:
    tuple path(phylo), path(ASR) // The tree and ASR file
    val outgroupID // The outgroup

    output:
    tuple path("no_outgroup.treefile"), path(ASR), emit: noOutgroupPhylo

    script:
    """
    # outgroupID is comma-separated; write one taxon per line for --taxonfile
    printf '%s' "HEAD,$outgroupID" | tr ',' '\n' | sed '/^\$/d' > outgroupTaxa.txt # HEAD is included as jclusterfunk assumes there is a header
    jclusterfunk prune -i $phylo --taxon-file outgroupTaxa.txt -o no_outgroup.treefile
    """
}
// Calculating the ADAR sites
process raccoonTreeQC {
    conda "${moduleDir}/environment.yml"

    input:
    tuple path(maskedFasta), path(maskSites) // The masked alignment file
    tuple path(phylo), path(ASR) // The IQTREE file
    val outgroupID // The outgroup

    output:
    path "tree-qc_report.html", emit: treeHTML
    path "*phylo_flags.csv", emit: phyloFlags

    script:
    """
    raccoon tree-qc -t $phylo --alignment $maskedFasta \
        --mask-file $maskSites \
        --run-adar --asr-state $ASR -d ./ \
        --outgroup-ids "$outgroupID"
    """

    stub:
    """
    touch tree-qc_report.html
    """
}

// Final site masking
process raccoonFinalFilter {
    conda "${moduleDir}/environment.yml"

    input:
    path maskedFasta
    path phyloFlags
    val outgroupID
    path metadata

    output:
    path "finalMasked.fasta", emit: finalMasked
    path "finalMetadata.tsv", emit: finalMetadata
    path "outgroupMetadata.tsv", emit: outgroupMetadata
    env 'outgroupSeqs', emit: finalOutgroups



    script:
    """
    # First, let's start with checking for long branches
    if grep -q "long_branch" $phyloFlags; then
        seqkit grep -vnf <(grep "long_branch" $phyloFlags | cut -f 3 -d , | tr ";" "\n" | sed "/^\$/d") $maskedFasta > longBranchMasked.fasta
    else # no long branches
        cp -L $maskedFasta longBranchMasked.fasta # -L since it might be a symlink
    fi

    # Next, let's filter out the ADAR sites. We're going to be conservative here and filter them across the alignment 
    if grep -q "adar" $phyloFlags ; then
        seqkit mutate -p \$(grep ",adar," $phyloFlags | cut -f 1 -d , | sort -un | awk '{print \$1 ":N"}' | sort -u -t: -k1,1n | paste -sd, -) longBranchMasked.fasta > finalMasked.fasta
    else # no ADAR sites
        cp longBranchMasked.fasta finalMasked.fasta
    fi

    # Now to make sure the metadata matches the final alignment
    cat <(head -n 1 $metadata) <(grep -f <(grep ">" finalMasked.fasta | cut -f 1 -d '|' | tr -d '>') $metadata) | awk 'BEGIN {FS = "\t"; OFS = "\t"}; {split(\$1, a, "|"); \$1 = a[1]; print \$0}' > finalMetadata.tsv
    sed -i 's/|.*//' finalMasked.fasta
   
    outgroupSeqs=\$(printf '%s' "$outgroupID" | awk 'BEGIN { FS = ","; OFS = "," } { for (i = 1; i <= NF; i++) { split(\$i, a, "[|]"); printf "%s%s", a[1], (i < NF ? OFS : "") } }' | tr "," "\n" | sed "/^\$/d") 
    grep -f <(printf '%s' "\$outgroupSeqs") finalMetadata.tsv > outgroupMetadata.tsv


    """
}