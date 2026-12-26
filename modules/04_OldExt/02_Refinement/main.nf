process buildFinalModel {
    label "RRE_FinalModel"

    input:
    val(RepeatIDs)          //--extensionBatch repeats per task
    path(outDir)
    path(RefineScript)

    output:
    path("done/*")      , emit: Check                   //<Repeat>: its REFINE.CHECK
    path("ladder/*.stk"), emit: Alignments, optional: true
    path("ladder/*.hmm"), emit: Models    , optional: true
    path("seed/*.stk")  , emit: Seeds     , optional: true

    script:
    """
    #Final model of the repeat before refinement (AncientMode), next to Merge/ (the merge of the extension rounds):
    #  FinalModel/    the model of the merge, or of the seed if neither side extended (SEED_ONLY.txt).
    #                 NOT_REFINED.txt says why there is no refined model, if there is none
    #The refinement itself is a stage of its own, on all repeats of the run together (REFINE, loop.nf); it writes
    #RefinedModel/ of the repeats it keeps. This step hands it the final model (alignment and HMM) and the seed alignment.

    mkdir -p done
    FinalModel() (
    set -e
    Repeat=\$1

    #Save nf directory into a variable
    oldWorkDir=\$(pwd)

    #Move to new WorkDir
    cd ${outDir}/WorkDir/\${Repeat}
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
        rm -rf ./\${Repeat}.* ./Build ./Iterations ./NOT_REFINED.txt ./SEED_ONLY.txt
        Reason=""

        ##Final model
        if [ -z "\${Source}" ];then
            Reason="No merged model nor seed model"
        else
            cp \${Source} ./\${Repeat}.aln.fa
            if [ \${Source} == ../Merge/Merge.aln.fa ];then
                if [ -f ../Merge/Merge.Columns.txt ];then cp ../Merge/Merge.Columns.txt ./\${Repeat}.Columns.txt; fi
            else
                echo "Neither side extended: the final model is the seed model" | tee ./SEED_ONLY.txt
                grep -v ">" \${Seed}.consensus.fa | tr -d '\\n' | tr 'acgtn' 'ACGTN' > ./\${Repeat}.Columns.txt
                echo >> ./\${Repeat}.Columns.txt
            fi
            Status=0
            bash \${oldWorkDir}/${RefineScript} \\
                -a ./\${Repeat}.aln.fa \\
                -o ./\${Repeat} \\
                -W ./Build \\
                -n \${Repeat} \\
                -t ${task.cpus} \\
                -I 0 \\
                -Q ${params.rfMinOcc} || Status=\$?
            if [ \${Status} -gt 128 ] || [ \${Status} -eq 126 ] || [ \${Status} -eq 127 ];then
                echo "Building the final model failed (exit \${Status})"
                exit \${Status}
            elif [ \${Status} -ne 0 ];then
                Reason="The final model could not be built (exit \${Status}), see the log of the buildFinalModel step"
                rm -rf ./\${Repeat}.*
            else
                rm -rf ./Build
            fi
        fi

        ##Refinement: its own stage, on all repeats of the run together (REFINE, loop.nf). Without it, say so
        if [ -z "\${Reason}" ] && [ ${params.refineRounds} -eq 0 ];then
            Reason="Refinement skipped (--refineRounds 0)"
        fi

        if [ -n "\${Reason}" ];then
            if [ -f ./\${Repeat}.hmm ];then
                echo "\${Reason}; the final model is not refined" | tee ./NOT_REFINED.txt
            else
                echo "\${Reason}; there is no final model" | tee ./NOT_REFINED.txt
            fi
        fi

        #Make check
        > ./REFINE.CHECK
    fi

    #For the refinement: the final model and the seed alignment of the repeat (copies, so that the stage does not
    #depend on files that a later run rewrites)
    if [ ${params.refineRounds} -gt 0 ] && [ -s ./\${Repeat}.hmm ] && [ -s ./\${Repeat}.stk ] && [ -s ../Central/Family_00/Round_01/Seed.stk ];then
        mkdir -p \${oldWorkDir}/ladder \${oldWorkDir}/seed
        cp ./\${Repeat}.stk ./\${Repeat}.hmm \${oldWorkDir}/ladder/
        cp ../Central/Family_00/Round_01/Seed.stk \${oldWorkDir}/seed/\${Repeat}.stk
    fi

    #Link results to oldDir
    ln -s \$( realpath ./REFINE.CHECK ) \${oldWorkDir}/done/\${Repeat}
    )

    #A repeat that fails (killed: out of memory) is run again, with more memory. One that still fails in the last attempt
    #is left out, the others go on
    Failed=0
    for Repeat in ${RepeatIDs.join(' ')};do
        set +e
        FinalModel \${Repeat}
        Status=\$?
        set -e
        if [ \${Status} -ne 0 ];then echo "The final model of \${Repeat} failed (exit \${Status})"; Failed=1; fi
    done
    if [ \${Failed} -eq 1 ] && [ ${task.attempt} -le ${task.maxRetries} ];then exit 1; fi
    """
}

/*
 * Refinement of the final models (AncientMode), on all repeats of the run together: loop.nf has the stage, round.nf
 * one round of it, utils/Refine the scripts. The processes below are its steps.
 */

//Ladder models: edge trim, merge of near-identical models, and the seed sequences of the models kept
process prepareLadders {
    label "RRE_Refinement"

    input:
    path(Models, stageAs: 'final/*')
    path(SeedAlns, stageAs: 'seed/*')
    path(Utils)

    output:
    path("ladders/*.hmm"), emit: Ladders
    path("alignments/*.stk"), emit: Alignments
    path("seeds/*.fa")   , emit: Seeds
    path("{ladders.tsv,ladders.consensus.fa,merge.tsv,merge_pairs.tsv,merge_blocked.tsv}"), emit: Tables

    script:
    """
    bash ${Utils}/Ladders.sh final seed ${params.refineTrimEdges ? 1 : 0} ${params.refineMergeIdentity} ${params.refineMergeCoverage} \\
        ${params.refineMergeWindow} ${params.refineMergeWindowIdentity} ${task.cpus}
    """
}

//The genome in parts of whole sequences, for the searches of long models (search.nf)
process splitGenome {
    label "RRE_Refinement"

    input:
    path(Genome)
    path(GenomeIndex)
    path(Utils)

    output:
    path("parts/*.fa")     , emit: Parts
    path("parts/genome.Mb"), emit: Size

    script:
    """
    python3 ${Utils}/SplitGenome.py --genome ${Genome} --fai ${GenomeIndex} --parts ${params.refineSearchParts} --out parts
    """
}

//Genome search with models, each model on its own, one after the other (search.nf packs them into tasks of about the
//same time): the whole genome, or for long models one part of it
process searchModels {
    label "RRE_Refinement"
    tag "${What}"

    input:
    tuple val(What), path(Models, stageAs: 'models/*'), val(Part), path(Target)
    path(GenomeMb)

    output:
    path("tbl/*.tbl.gz")

    script:
    //A part of the genome: E-values for the size of the whole genome. --dna: nhmmer guesses the alphabet from the first
    //sequence of its target and stops if that has only a few bases, as the first contig of a part can have
    def Size = Part ? "--dna -Z \$(cat ${GenomeMb})" : ""
    """
    #Models as files (<Repeat>.hmm) or in the folder of their build (<Repeat>/<Repeat>.hmm)
    mkdir -p tbl
    for m in \$(ls models/*.hmm models/*/*.hmm 2> /dev/null);do
        n=\$(basename \${m} .hmm)
        nhmmer \\
            --cpu ${task.cpus} \\
            --seed 1992 \\
            --noali \\
            --notextw \\
            -E ${params.hmmEValue} ${Size} \\
            --tblout \${n}.tbl \\
            \${m} \\
            ${Target} > /dev/null
        gzip -c \${n}.tbl > tbl/\${n}${Part}.tbl.gz
        rm \${n}.tbl
    done
    """
}

//Ladder models that went around a circular element (an LTR seed: its two arms are the two ends of the same internal
//region) are re-joined; the genome is then searched again with them (searchModels). Every other ladder model and its
//hits pass unchanged (Rejoin.sh; the hits of a ladder model searched against the parts of the genome as one table)
process rejoinLadders {
    label "RRE_Refinement"

    input:
    path(Tables, stageAs: 'parts_in/*')
    path(Ladders, stageAs: 'ladders_in/*')
    path(Alignments, stageAs: 'alignments/*')
    path(Utils)

    output:
    path("ladders/*.hmm"), emit: Ladders
    path("tbl/*.tbl.gz") , emit: Tables, optional: true
    path("search/*.hmm") , emit: Search, optional: true
    path("rejoined/*.rejoined.{stk,hmm}"), emit: Rejoined, optional: true
    path("rejoin.tsv")   , emit: Table

    script:
    """
    python3 ${Utils}/MergeParts.py --tables parts_in --out tbl_in
    bash ${Utils}/Rejoin.sh tbl_in ladders_in alignments ${params.hmmEValue} ${params.refineRejoin ? 1 : 0} \\
        ${params.refineRejoinShare} ${params.refineRejoinPairs}
    """
}

//Joined sequences: the hits of each ladder model that are parts of one copy, as one sequence
process joinHits {
    label "RRE_Refinement"

    input:
    path(Tables, stageAs: 'tbl/*')
    path(Ladders, stageAs: 'ladders/*')
    path(Utils)

    output:
    path("joined")    , emit: Joined
    path("joined.tsv"), emit: Table

    script:
    """
    python3 ${Utils}/MergeParts.py --tables tbl --out tables
    python3 ${Utils}/JoinHits.py \\
        --tables tables \\
        --ladders ladders \\
        --out joined \\
        --gap ${params.refineJoinGap} \\
        --slack ${params.refineJoinSlack} \\
        --maxLength ${params.refineJoinMaxLength} \\
        --maxE ${params.hmmEValue}
    """
}

//Model of a round: the sequences of each repeat's set aligned to its ladder model. A build that fails on its data
//keeps the model of the round before; a build that is killed (out of memory or time) fails the task, which is run
//again with more memory (BuildModel.sh)
process buildModels {
    label "RRE_Refinement"
    tag "round ${Round}"

    input:
    tuple val(Round), path(Ladders, stageAs: 'ladders/*'), path(Sets, stageAs: 'sets/*'), path(Prev, stageAs: 'prev/*')
    path(Genome)
    path(GenomeIndex)
    path(Utils)
    path(HandRF)

    output:
    path("out/*", type: 'dir', optional: true, emit: Models)
    path("cols/*.cols.tsv", optional: true, emit: Cols)

    script:
    """
    mkdir -p out cols
    for s in sets/*;do
        n=\$(basename \${s}); n=\${n%.bed}; n=\${n%.fa}
        bash ${Utils}/BuildModel.sh \${n} ${Round} ladders/\${n}.hmm \${s} ${Genome} out ${HandRF} ${params.rfMinOcc} prev/\${n}
        if [ -s out/\${n}/\${n}.cols.tsv ];then cp out/\${n}/\${n}.cols.tsv cols/\${n}.r${Round}.cols.tsv; fi
    done
    """
}

//Competition of a round, and the set of every repeat for the next round
process assignHits {
    label "RRE_Refinement"
    tag "round ${Round}"

    input:
    val(Round)
    path(Tables, stageAs: 'tbl/*')
    path(Joined)
    path(Before, stageAs: 'before/*')
    path(Seeds, stageAs: 'seeds/*')
    path(Utils)

    output:
    path("sets/*")               , emit: Sets
    path("sets_r${Round}.tsv")   , emit: Table

    script:
    """
    python3 ${Utils}/MergeParts.py --tables tbl --out tables
    #Only the hits inside the model's own joined sequences compete
    python3 ${Utils}/EligibleHits.py --tables tables --joined ${Joined} --out eligible --maxE ${params.hmmEValue}
    #Every hit to the model that scores best at its locus (bit score per model position)
    python3 ${Utils}/AssignHits.py --tables eligible --round ${Round} --max-e ${params.hmmEValue} --min-len 50 \\
        --contain 0.5 --min-hits 1 --score perModelPosition
    #Next set: the joined sequences won in this round; under --refineMinWon, back to the seed sequences
    python3 ${Utils}/NextSets.py --round ${Round} --joined ${Joined} --hits hits --eligible eligible --before before \\
        --seeds seeds --competition competition_r${Round}.tsv --minWon ${params.refineMinWon} --out sets --table sets_r${Round}.tsv
    """
}

//Final competition, after the search with the models of the last round: models under --refineMinWon are dropped and
//the competition is repeated without them until none drops
process assignFinalHits {
    label "RRE_Refinement"

    input:
    val(Round)
    path(Tables, stageAs: 'tbl/*')
    path(Joined)
    path(Utils)

    output:
    path("{final.tsv,final_passes.tsv,final_kept.txt,final_won.tsv}")

    script:
    """
    python3 ${Utils}/MergeParts.py --tables tbl --out merged
    python3 ${Utils}/FinalCompetition.py --tables merged --joined ${Joined} --round ${Round} --minWon ${params.refineMinWon} \\
        --maxE ${params.hmmEValue}
    """
}

//Results: <outDir>/Refinement (tables, the refined models of the run) and RefinedModel/ of every repeat kept. Its last
//file is Refinement/DONE: the results are complete only with it. Not cached: a run that is resumed writes the results
//and DONE again, so DONE always says that the stage finished in this launch (a caller can remove it before the launch)
process writeRefinedModels {
    label "RRE_Refinement"
    cache false

    input:
    val(Rounds)
    path(Models, stageAs: 'models/*')
    path(Cols, stageAs: 'cols/*')
    path(Tables, stageAs: 'tables/*')
    path(Hits, stageAs: 'tbl/*')
    path(outDir)
    path(Utils)

    output:
    path("REFINED.DONE")

    script:
    """
    python3 ${Utils}/MergeParts.py --tables tbl --out hits
    python3 ${Utils}/WriteRefined.py --rounds ${Rounds} --models models --cols cols --tables tables --hits hits --outDir ${outDir}
    > REFINED.DONE
    """
}
