/*
 * Refinement of the final models (AncientMode), on all repeats of one run together. It replaces the refinement of
 * each model on its own (RefineModel.sh iterations).
 *
 *   1. Ladder models: the final model of every repeat before refinement (its seed and extension rounds merged), with
 *      noisy ends trimmed (--refineTrimEdges). They stay fixed. Near-identical ladder models are merged: one is kept.
 *   2. The genome is searched with every ladder model. Hits of one model that are parts of one copy (same contig and
 *      strand, within --refineJoinGap bp, continuing along the ladder) are joined into one sequence.
 *   3. Round 0: the model of every repeat is built from its own seed sequences, aligned to its ladder model.
 *   4. Each round: the genome is searched with every model; only hits inside the model's own joined sequences
 *      compete; every hit goes to the model that scores best at its locus; a hit won wins its whole joined sequence.
 *      The model of the next round is built from the joined sequences won in this round, and from nothing else. A
 *      model that won fewer than --refineMinWon joined sequences goes back to its seed sequences.
 *   5. After --refineRounds rounds: one more search with the last models and a final competition. Models that won
 *      fewer than --refineMinWon joined sequences are dropped, and the final competition is repeated without them
 *      until none drops.
 *
 * Nextflow cannot repeat a workflow a variable number of times, so the round is included five times (--refineRounds
 * 1 to 5) and used as often as asked.
 */
include { RRE_RefineLadders; RRE_RefineJoin; RRE_RefineFinal; RRE_RefineWrite } from './main.nf'
include { RRE_RefineSearch as RRE_RefineSearch_Ladder } from './main.nf'
include { REFINE_ROUND as REFINE_ROUND0; REFINE_ROUND as REFINE_ROUND1; REFINE_ROUND as REFINE_ROUND2 } from './round.nf'
include { REFINE_ROUND as REFINE_ROUND3; REFINE_ROUND as REFINE_ROUND4; REFINE_BUILD_SEARCH as REFINE_LAST } from './round.nf'

workflow RRE_REFINE {
    take:
    Finals     //(Repeat, alignment of its final model, its HMM, its seed alignment) of every repeat with a final model
    HMMRDB
    Genome
    FAIndex
    outDir

    main:
    Utils  = file( "${projectDir}/utils/Refine", checkIfExists: true )
    HandRF = file( "${projectDir}/utils/HandRF.py", checkIfExists: true )
    Rounds = params.refineRounds as int
    def byName = { f -> tuple( f.name.replaceAll( /\.(hmm|fa|bed)$/, '' ), f ) }

    //1. Ladder models
    RRE_RefineLadders( Finals.flatMap { [ it[1], it[2] ] }.collect(), Finals.map { it[3] }.collect(), Utils )
    Ladders   = RRE_RefineLadders.out.Ladders.flatten().map( byName )
    SeedFiles = RRE_RefineLadders.out.Seeds.collect()

    //2. Search with the ladder models, joined sequences
    Batch = params.refineSearchBatch as int
    LadderBatches = Batch <= 1 ? Ladders.map { [ it[1] ] } :
                    Ladders.toSortedList { a, b -> a[0] <=> b[0] }.flatMap { it.collate( Batch ) }.map { b -> b.collect { it[1] } }
    RRE_RefineSearch_Ladder( LadderBatches.map { hmms -> tuple( "ladder models", hmms ) }, HMMRDB )
    RRE_RefineJoin( RRE_RefineSearch_Ladder.out.flatten().collect(), RRE_RefineLadders.out.Ladders.collect(), Utils )
    Joined = RRE_RefineJoin.out.Joined.first()

    //3. and 4. Rounds: sets of round 0 = the seed sequences
    Sets   = RRE_RefineLadders.out.Seeds.flatten().map( byName )
    Models = Channel.empty()
    Cols   = Channel.empty()
    Tables = RRE_RefineLadders.out.Tables.flatten().mix( RRE_RefineJoin.out.Table )
    if ( Rounds >= 1 ) {
        REFINE_ROUND0( 0, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Genome, FAIndex, Utils, HandRF )
        Sets = REFINE_ROUND0.out.Sets; Models = REFINE_ROUND0.out.Models
        Cols = Cols.mix( REFINE_ROUND0.out.Cols ); Tables = Tables.mix( REFINE_ROUND0.out.Table )
    }
    if ( Rounds >= 2 ) {
        REFINE_ROUND1( 1, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Genome, FAIndex, Utils, HandRF )
        Sets = REFINE_ROUND1.out.Sets; Models = REFINE_ROUND1.out.Models
        Cols = Cols.mix( REFINE_ROUND1.out.Cols ); Tables = Tables.mix( REFINE_ROUND1.out.Table )
    }
    if ( Rounds >= 3 ) {
        REFINE_ROUND2( 2, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Genome, FAIndex, Utils, HandRF )
        Sets = REFINE_ROUND2.out.Sets; Models = REFINE_ROUND2.out.Models
        Cols = Cols.mix( REFINE_ROUND2.out.Cols ); Tables = Tables.mix( REFINE_ROUND2.out.Table )
    }
    if ( Rounds >= 4 ) {
        REFINE_ROUND3( 3, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Genome, FAIndex, Utils, HandRF )
        Sets = REFINE_ROUND3.out.Sets; Models = REFINE_ROUND3.out.Models
        Cols = Cols.mix( REFINE_ROUND3.out.Cols ); Tables = Tables.mix( REFINE_ROUND3.out.Table )
    }
    if ( Rounds >= 5 ) {
        REFINE_ROUND4( 4, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Genome, FAIndex, Utils, HandRF )
        Sets = REFINE_ROUND4.out.Sets; Models = REFINE_ROUND4.out.Models
        Cols = Cols.mix( REFINE_ROUND4.out.Cols ); Tables = Tables.mix( REFINE_ROUND4.out.Table )
    }

    //5. The models of the last round, the final search and the final competition
    REFINE_LAST( Rounds, Ladders, Sets, Models, HMMRDB, Genome, FAIndex, Utils, HandRF )
    RRE_RefineFinal( Rounds, REFINE_LAST.out.Hits.collect(), Joined, Utils )

    //Results
    RRE_RefineWrite( Rounds,
                     REFINE_LAST.out.Models.map { it[1] }.collect(),
                     Cols.mix( REFINE_LAST.out.Cols ).collect(),
                     Tables.mix( RRE_RefineFinal.out.flatten() ).collect(),
                     REFINE_LAST.out.Hits.collect(),
                     outDir,
                     Utils )

    //A round in which no model could be built leaves the steps after it without input: the stage would end without
    //results and without an error. Stop the run instead
    Finals.count().combine( RRE_RefineWrite.out.count() ).subscribe { n, written ->
        if ( n > 0 && written == 0 )
            error "Refinement: ${n} repeats went in but no result was written. No model could be built in one of the rounds: see the output of the RRE_RefineBuild tasks"
    }

    emit:
    Done = RRE_RefineWrite.out
}
