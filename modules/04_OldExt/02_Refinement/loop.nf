/*
 * Refinement of the final models (AncientMode), on all repeats of one run together. It replaces the refinement of
 * each model on its own (RefineModel.sh iterations).
 *
 *   1. Ladder models: the final model of every repeat before refinement (its seed and extension rounds merged), with
 *      noisy ends trimmed (--refineTrimEdges). They stay fixed. Near-identical ladder models are merged: one is kept.
 *   2. The genome is searched with every ladder model. A ladder model that went around a circular element (an LTR
 *      seed: its left arm is the end of the internal region, its right arm the start, and the two overlap) is re-joined
 *      into element order and searched again (--refineRejoin; LadderRejoin.py). Hits of one model that are parts of
 *      one copy (same contig and strand, within --refineJoinGap bp, continuing along the ladder) are joined into one
 *      sequence.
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
include { prepareLadders; splitGenome; rejoinLadders; joinHits; assignFinalHits; writeRefinedModels } from './main.nf'
include { searchModels as searchLadders; searchModels as searchRejoined } from './main.nf'
include { splitSearches; searchTasks } from './search.nf'
include { ROUND as ROUND0; ROUND as ROUND1; ROUND as ROUND2 } from './round.nf'
include { ROUND as ROUND3; ROUND as ROUND4; BUILD_SEARCH as LAST } from './round.nf'

workflow REFINE {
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

    //The genome in parts, for the searches of long models (search.nf)
    Parts = Channel.value( [] ); GenomeMb = Channel.value( [] )
    if ( splitSearches() ) {
        splitGenome( Genome, FAIndex, Utils )
        Parts    = splitGenome.out.Parts.map { it instanceof List ? it : [ it ] }
        GenomeMb = splitGenome.out.Size
    }

    //1. Ladder models
    prepareLadders( Finals.flatMap { [ it[1], it[2] ] }.collect(), Finals.map { it[3] }.collect(), Utils )
    Ladders0  = prepareLadders.out.Ladders.flatten().map( byName )     //the ladder models before the re-join step
    SeedFiles = prepareLadders.out.Seeds.collect()

    //2. Search with the ladder models, joined sequences
    searchLadders( searchTasks( "ladder models", Ladders0, HMMRDB, Parts ), GenomeMb )

    //Ladder models that went around a circular element are re-joined and searched again (--refineRejoin); the ladder
    //models and their hits go on from this step
    rejoinLadders( searchLadders.out.flatten().collect(), prepareLadders.out.Ladders.collect(), prepareLadders.out.Alignments.collect(), Utils )
    searchRejoined( searchTasks( "re-joined ladder models", rejoinLadders.out.Search.flatten().map( byName ), HMMRDB, Parts ), GenomeMb )
    joinHits( rejoinLadders.out.Tables.flatten().mix( searchRejoined.out.flatten() ).collect(), rejoinLadders.out.Ladders.collect(), Utils )
    Ladders = rejoinLadders.out.Ladders.flatten().map( byName )
    Joined = joinHits.out.Joined.first()

    //3. and 4. Rounds: sets of round 0 = the seed sequences
    Sets   = prepareLadders.out.Seeds.flatten().map( byName )
    Models = Channel.empty()
    Cols   = Channel.empty()
    Tables = prepareLadders.out.Tables.flatten().mix( rejoinLadders.out.Table ).mix( rejoinLadders.out.Rejoined.flatten() ).mix( joinHits.out.Table )
    if ( Rounds >= 1 ) {
        ROUND0( 0, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
        Sets = ROUND0.out.Sets; Models = ROUND0.out.Models
        Cols = Cols.mix( ROUND0.out.Cols ); Tables = Tables.mix( ROUND0.out.Table )
    }
    if ( Rounds >= 2 ) {
        ROUND1( 1, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
        Sets = ROUND1.out.Sets; Models = ROUND1.out.Models
        Cols = Cols.mix( ROUND1.out.Cols ); Tables = Tables.mix( ROUND1.out.Table )
    }
    if ( Rounds >= 3 ) {
        ROUND2( 2, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
        Sets = ROUND2.out.Sets; Models = ROUND2.out.Models
        Cols = Cols.mix( ROUND2.out.Cols ); Tables = Tables.mix( ROUND2.out.Table )
    }
    if ( Rounds >= 4 ) {
        ROUND3( 3, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
        Sets = ROUND3.out.Sets; Models = ROUND3.out.Models
        Cols = Cols.mix( ROUND3.out.Cols ); Tables = Tables.mix( ROUND3.out.Table )
    }
    if ( Rounds >= 5 ) {
        ROUND4( 4, Ladders, Sets, Models, SeedFiles, Joined, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
        Sets = ROUND4.out.Sets; Models = ROUND4.out.Models
        Cols = Cols.mix( ROUND4.out.Cols ); Tables = Tables.mix( ROUND4.out.Table )
    }

    //5. The models of the last round, the final search and the final competition
    LAST( Rounds, Ladders, Sets, Models, HMMRDB, Parts, GenomeMb, Genome, FAIndex, Utils, HandRF )
    assignFinalHits( Rounds, LAST.out.Hits.collect(), Joined, Utils )

    //Results
    writeRefinedModels( Rounds,
                     LAST.out.Models.map { it[1] }.collect(),
                     Cols.mix( LAST.out.Cols ).collect(),
                     Tables.mix( assignFinalHits.out.flatten() ).collect(),
                     LAST.out.Hits.collect(),
                     outDir,
                     Utils )

    //A round in which no model could be built leaves the steps after it without input: the stage would end without
    //results and without an error. Stop the run instead
    Finals.count().combine( writeRefinedModels.out.count() ).subscribe { n, written ->
        if ( n > 0 && written == 0 )
            error "Refinement: ${n} repeats went in but no result was written. No model could be built in one of the rounds: see the output of the buildModels tasks"
    }

    emit:
    Done = writeRefinedModels.out
}
