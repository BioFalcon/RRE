/*
 * One round of the refinement (AncientMode): the model of every repeat is built from its set, the genome is searched
 * with each model, the models compete for their copies and each gets its set for the next round.
 */
include { RRE_RefineBuild; RRE_RefineSearch; RRE_RefineCompete } from './main.nf'

//Items in tasks of <n>: one per task as they arrive, or in name order (the same batches when the run is resumed)
def refineBatches( ch, n ) {
    return n <= 1 ? ch.map { [ it ] } : ch.toSortedList { a, b -> a[0] <=> b[0] }.flatMap { it.collate( n ) }
}

workflow REFINE_BUILD_SEARCH {
    take:
    Round      //number of the round (0, 1, ...)
    Ladders    //(Repeat, ladder model) of every repeat in the loop
    Sets       //(Repeat, set of this round: <Repeat>.fa or <Repeat>.bed)
    Models     //(Repeat, folder of its model of the round before); empty in round 0
    HMMRDB
    Genome
    FAIndex
    Utils
    HandRF

    main:
    //A repeat whose build fails keeps its model of the round before
    Input = Ladders.join( Sets ).join( Models, remainder: true ).filter { it[1] != null && it[2] != null }
    RRE_RefineBuild( refineBatches( Input, params.refineBuildBatch as int )
                         .map { b -> tuple( Round, b.collect { it[1] }, b.collect { it[2] }, b.collect { it[3] }.findAll { it != null } ) },
                     Genome, FAIndex, Utils, HandRF )
    Built = RRE_RefineBuild.out.Models.flatten().map { d -> tuple( d.name, d ) }
    RRE_RefineSearch( refineBatches( Built, params.refineSearchBatch as int ).map { b -> tuple( "round ${Round}", b.collect { it[1] } ) },
                      HMMRDB )

    emit:
    Models = Built
    Cols   = RRE_RefineBuild.out.Cols.flatten()
    Hits   = RRE_RefineSearch.out.flatten()
}

workflow REFINE_ROUND {
    take:
    Round
    Ladders
    Sets
    Models
    SeedFiles  //the seed sequences of every repeat in the loop (a list)
    Joined     //folder with the joined sequences of every repeat
    HMMRDB
    Genome
    FAIndex
    Utils
    HandRF

    main:
    REFINE_BUILD_SEARCH( Round, Ladders, Sets, Models, HMMRDB, Genome, FAIndex, Utils, HandRF )
    RRE_RefineCompete( Round, REFINE_BUILD_SEARCH.out.Hits.collect(), Joined, Sets.map { it[1] }.collect(), SeedFiles, Utils )

    emit:
    Sets   = RRE_RefineCompete.out.Sets.flatten().map { f -> tuple( f.name.replaceAll( /\.(bed|fa)$/, '' ), f ) }
    Models = REFINE_BUILD_SEARCH.out.Models
    Cols   = REFINE_BUILD_SEARCH.out.Cols
    Table  = RRE_RefineCompete.out.Table
}
