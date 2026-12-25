process recursiveExtension {
    label "RRE_Extension"
    tag "${RepeatIDs.join(' ')}"

    input:
    val(RepeatIDs)          //one repeat per task, in AncientMode --extensionBatch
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
    path("done/*")          //<Repeat>: its MERGE.GOOD.CHECK

    script:
    def AncientArgs = params.AncientMode ? "-M ${params.maxRetries} -K ${params.minConservation} -W ${params.supportWindow} -B ${params.minBits} -Q ${params.rfMinOcc} -N ${params.minCopies} -D ${params.maxIdentity} -A ${params.curationIdentityExp} -Y ${params.curationGapExp} -X ${params.curationMaxThresh} -E ${params.curationMinCoverage} -U ${params.anchorLength} -I ${params.anchorSpan} -J ${params.anchorMinRatio} -Z ${params.anchorMinCopies} -L ${params.anchorMaxJump}" : ""
    """
    #One repeat after the other, each in a folder of its own with the files of this task. The extension of a repeat is
    #kept in ${outDir}/WorkDir, so a task that is run again (stopped at its time limit, or after an error) goes on from
    #the last finished round. A repeat that still fails in the last attempt is left out, the others go on
    Files=\$( ls -d \${PWD}/* )
    mkdir -p done
    Failed=""
    for Repeat in ${RepeatIDs.join(' ')};do
        mkdir -p run/\${Repeat}
        cd run/\${Repeat}
        ln -s \${Files} ./
        Status=0
        bash ${RREScript} \\
            -i \${Repeat} \\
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
            -V ${VerticalScript} ${AncientArgs} || Status=\$?
        cd ../..
        if [ \${Status} -eq 0 ] && [ -f run/\${Repeat}/MERGE.GOOD.CHECK ];then
            ln -s \$( realpath run/\${Repeat}/MERGE.GOOD.CHECK ) done/\${Repeat}
        else
            echo "The extension of \${Repeat} failed (exit \${Status})"
            Failed="\${Failed} \${Repeat}"
        fi
    done
    if [ -n "\${Failed}" ] && [ ${task.attempt} -le ${task.maxRetries} ];then exit 1; fi
    """

}