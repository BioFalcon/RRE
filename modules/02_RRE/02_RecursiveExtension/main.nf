process RRE_RecursiveExtension {
    label "RRE_Extension"
    tag "${RepeatID}"

    input:
    tuple val(RepeatID),file(CentralCHECK)
    file(HMMRDB)
    file(GenomeIndex)
    file(outDir)
    file(CurateScript)
    file(OutlierScript)
    file(Genome)
    file(RREScript)
    file(ExtractCoordScript)
    file(VerticalScript)

    output:
    tuple val(RepeatID), path("MERGE.GOOD.CHECK")

    script:
    def AncientArgs = params.AncientMode ? "-M ${params.maxRetries} -K ${params.minConservation} -W ${params.supportWindow} -B ${params.minBits} -Q ${params.rfMinOcc} -N ${params.minCopies} -D ${params.maxIdentity} -A ${params.curationIdentityExp} -Y ${params.curationGapExp} -X ${params.curationMaxThresh} -E ${params.curationMinCoverage} -U ${params.anchorLength} -I ${params.anchorSpan} -J ${params.anchorMinRatio} -Z ${params.anchorMinCopies} -L ${params.anchorMaxJump}" : ""
    """
    bash ${RREScript} \\
        -i ${RepeatID} \\
        -t ${task.cpus} \\
        -e ${params.extension} \\
        -g ${Genome} \\
        -h ${HMMRDB} \\
        -x ${GenomeIndex} \\
        -o ${outDir} \\
        -C ${CurateScript} \\
        -O ${OutlierScript} \\
        -s ${ExtractCoordScript} \\
        -m ${params.maxExtensionSize} \\
        -p ${params.prevRoundCoverage} \\
        -S ${params.SampleSeqs} \\
        -R ${params.maxRounds} \\
        -T ${params.noiseThreshold} \\
        -P ${params.percentVertical} \\
        -V ${VerticalScript} ${AncientArgs}
    """

}