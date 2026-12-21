process makeHmmerDB {
    label "HMMDBBuild"

    input:
    file(Genome)

    output:
    file("HMMDB_Genome")

    script:
    //Target of every nhmmer search of the pipeline (nhmmer recognises either format by itself)
    if ( params.hmmerIndex == "fasta" )
    """
    #--hmmerIndex fasta: the searches read the genome fasta itself
    ln -s \$(realpath ${Genome}) HMMDB_Genome
    """
    else
    """
    #--hmmerIndex fm: HMMER database (FM-index), with the genome split into 10 Mb blocks (makehmmerdb default: 50)
    makehmmerdb \\
        --informat fasta \\
        --block_size 10 \\
        ${Genome} \\
        HMMDB_Genome
    """
}
