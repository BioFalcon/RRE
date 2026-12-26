process makeCurationReport {
    label "preprosessing_low"

    input:
    val(RepeatIDs)          //--extensionBatch per task
    path(outDir)
    path(ReportScript)

    output:
    path("REPORT.DONE")

    script:
    """
    #Report of the alignment cleaning in the extension rounds (AncientMode): for every round and failed attempt,
    #the distribution of the column scores of the raw alignment, the valley selected, the cap and the threshold used
    #(from the Curation.json files the rounds write); then the final model from the alignment of its copies (depth,
    #agreement with the consensus, deletions, call margin, where copies start and end) and the same metrics for the
    #merged alignment and each refinement iteration, overlaid. Quick, so it is made again whenever the step runs.
    #A failed report does not stop the run.
    for Repeat in ${RepeatIDs.join(' ')};do
        mkdir -p ${outDir}/WorkDir/\${Repeat}/Report
        python3 ${ReportScript} \\
            --workdir ${outDir}/WorkDir/\${Repeat} \\
            --out ${outDir}/WorkDir/\${Repeat}/Report/\${Repeat} \\
            || echo "The curation report of \${Repeat} could not be made (exit \$?)"
    done
    > ./REPORT.DONE
    """
}
