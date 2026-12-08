// Final site masking using seqkit

process raccoonFinalFilter {
    conda "${moduleDir}/environment.yml"

    input:
    path maskedFasta
    path phyloFlags
    val outgroupID

    output:
    path "finalMasked.fasta", emit: finalMasked

    script:
    """
    # First, let's start with checking for long branches
    if grep -q "long_branch" $phyloFlags; then
        seqkit grep -vnp \$(grep "long_branch" $phyloFlags | cut -f 3 -d ,) $maskedFasta > longBranchMasked.fasta
    else # no long branches
        cp -L $maskedFasta longBranchMasked.fasta # -L since it might be a symlink
    fi

    # Next, let's filter out the ADAR sites. We're going to be conservative here and filter them across the alignment 
    if grep -q "adar" $phyloFlags ; then
        seqkit mutate -p <(grep ",adar," $phyloFlags | cut -f 1 -d , | sort -un | awk '{print \$1 ":N"}' | sort -u -t: -k1,1n | paste -sd, -) longBranchMasked.fasta > adarMasked.fasta
    else # no ADAR sites
        cp longBranchMasked.fasta adarMasked.fasta
    fi

    # Finally, let's remove the outgroup
    seqkit grep -vp $outgroupID adarMasked.fasta > finalMasked.fasta
    """
}

