process HMMDBBuild {
    label "HMMDBBuild"

    input:
    file(Genome)

    output:
    file("HMMDB_Genome")

    script:
    """
    #Build HMM database (FM-index), with the genome split into 10 Mb blocks (makehmmerdb default: 50)
    makehmmerdb \\
        --informat fasta \\
        --block_size 10 \\
        ${Genome} \\
        HMMDB_Genome
    """
}