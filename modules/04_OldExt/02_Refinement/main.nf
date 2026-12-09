process RRE_Refinement {
    label "RRE_Refinement"

    input:
    tuple val(RepeatID), path(MergeCHECK)
    path(HMMRDB)
    path(GenomeIndex)
    path(Genome)
    path(outDir)
    path(RefineScript)

    output:
    tuple val(RepeatID), path("REFINE.CHECK")

    script:
    """
    #Final model of the repeat (AncientMode), next to Merge/ (the merge of the extension rounds):
    #  FinalModel/    the model of the merge, or of the seed if neither side extended (SEED_ONLY.txt).
    #                 NOT_REFINED.txt says why there is no refined model, if there is none
    #  RefinedModel/  the final model refined genome-wide, if the refinement ran and succeeded
    #It is its own step because nhmmer with the full-length model against the whole genome needs much more memory
    #than the extension rounds. If it is killed (memory or time limit), the step fails and Nextflow retries it with
    #more resources; the extension is not repeated.

    #Save nf directory into a variable
    oldWorkDir=\$(pwd)

    #Move to new WorkDir
    cd ${outDir}/WorkDir/${RepeatID}
    mkdir -p ./FinalModel
    cd ./FinalModel

    #Starting point: the merge of the extension rounds, or the seed (its match columns, all consensus positions)
    Seed=../Central/Family_00/Final/FinalConsensi
    if [ -f ../Merge/Merge.aln.fa ];then
        Source=../Merge/Merge.aln.fa
    elif [ -f \${Seed}.aln.fa ];then
        Source=\${Seed}.aln.fa
    else
        Source=""
    fi

    #Done in a previous run: skipped, unless the starting point changed since (the extension was redone)
    if [ -f ./REFINE.CHECK ] && [ -n "\${Source}" ] && [ \${Source} -nt ./REFINE.CHECK ];then
        echo "The starting model is newer than the final model: building it again"
        rm ./REFINE.CHECK
    fi

    if [ ! -f ./REFINE.CHECK ];then
        #Start clean: a previous attempt may have been killed halfway (older runs also kept Iterations/ here)
        rm -rf ./${RepeatID}.* ./Build ./Iterations ./NOT_REFINED.txt ./SEED_ONLY.txt ../RefinedModel
        Reason=""

        ##Final model
        if [ -z "\${Source}" ];then
            Reason="No merged model nor seed model"
        else
            cp \${Source} ./${RepeatID}.aln.fa
            if [ \${Source} == ../Merge/Merge.aln.fa ];then
                if [ -f ../Merge/Merge.Columns.txt ];then cp ../Merge/Merge.Columns.txt ./${RepeatID}.Columns.txt; fi
            else
                echo "Neither side extended: the final model is the seed model" | tee ./SEED_ONLY.txt
                grep -v ">" \${Seed}.consensus.fa | tr -d '\\n' | tr 'acgtn' 'ACGTN' > ./${RepeatID}.Columns.txt
                echo >> ./${RepeatID}.Columns.txt
            fi
            Status=0
            bash \${oldWorkDir}/${RefineScript} \\
                -a ./${RepeatID}.aln.fa \\
                -o ./${RepeatID} \\
                -W ./Build \\
                -n ${RepeatID} \\
                -t ${task.cpus} \\
                -I 0 \\
                -Q ${params.rfMinOcc} || Status=\$?
            if [ \${Status} -gt 128 ] || [ \${Status} -eq 126 ] || [ \${Status} -eq 127 ];then
                echo "Building the final model failed (exit \${Status})"
                exit \${Status}
            elif [ \${Status} -ne 0 ];then
                Reason="The final model could not be built (exit \${Status}), see the log of the RRE_Refinement step"
                rm -rf ./${RepeatID}.*
            else
                rm -rf ./Build
            fi
        fi

        ##Refined model
        if [ -n "\${Reason}" ];then
            :
        elif [ ${params.refineIterations} -eq 0 ];then
            Reason="Refinement skipped (--refineIterations 0)"
        else
            echo "Refining the final model genome-wide (${params.refineIterations} iterations at most)"
            mkdir -p ../RefinedModel
            Status=0
            bash \${oldWorkDir}/${RefineScript} \\
                -a ./${RepeatID}.aln.fa \\
                -d \${oldWorkDir}/${HMMRDB} \\
                -g \${oldWorkDir}/${Genome} \\
                -o ../RefinedModel/${RepeatID} \\
                -W ../RefinedModel/Iterations \\
                -n ${RepeatID} \\
                -t ${task.cpus} \\
                -I ${params.refineIterations} \\
                -Q ${params.rfMinOcc} \\
                -D ${params.maxIdentity} || Status=\$?

            #Killed by a signal (out of memory, time limit): fail, so that Nextflow retries with more resources
            if [ \${Status} -gt 128 ];then
                echo "Refinement killed (exit \${Status})"
                exit \${Status}
            #Not run at all (script or program not found): an error of the pipeline, stop
            elif [ \${Status} -eq 126 ] || [ \${Status} -eq 127 ];then
                echo "Refinement could not run (exit \${Status})"
                exit \${Status}
            #Any other failure (e.g. too few hits): no refined model, the final model stands
            elif [ \${Status} -ne 0 ];then
                Reason="Refinement failed (exit \${Status}), see the log of the RRE_Refinement step"
                rm -rf ../RefinedModel
            fi
        fi

        if [ -n "\${Reason}" ];then
            if [ -f ./${RepeatID}.hmm ];then
                echo "\${Reason}; the final model is not refined" | tee ./NOT_REFINED.txt
            else
                echo "\${Reason}; there is no final model" | tee ./NOT_REFINED.txt
            fi
        fi

        #Make check
        > ./REFINE.CHECK
    fi

    #Link results to oldDir
    ln -s \$( realpath ./REFINE.CHECK ) \${oldWorkDir}/
    cd \${oldWorkDir}
    """
}
