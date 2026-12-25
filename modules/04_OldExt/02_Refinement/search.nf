/*
 * The tasks of a genome search of the refinement (AncientMode), for searchModels (main.nf).
 *
 * The searches of a round run side by side and the round waits for the slowest. The search time grows with the length
 * of the model, the size of the genome and the number of hits, so a few long, abundant models would set the time of
 * every round, while most models need a few seconds. Two things make the tasks alike:
 *   - A model whose columns times the bases of the genome reach --refineSplitLoad is searched against
 *     --refineSearchParts parts of the genome (splitGenome). The parts give the hits of a search of the whole genome:
 *     they hold whole sequences, are searched with the size of the whole genome (nhmmer -Z), and are cut and padded so
 *     that nhmmer reads their sequences in the same blocks (SplitGenome.py). This needs --cpu 1 or more. MergeParts.py
 *     puts the tables of the parts together where they are read.
 *   - Searches of the same part (or of the whole genome) are packed into tasks of about --refineSearchMinutes, the
 *     models one after the other. A task of a few seconds can wait for minutes to hours in the queue of a cluster.
 */

//Are long models searched against parts of the genome? (an FM-index is one file, and is not split)
def splitSearches() {
    return params.hmmerIndex == "fasta" && ( params.refineSearchParts as int ) > 1
}

//Items in tasks of <n>: one per task as they arrive, or in name order (the same batches when the run is resumed)
def refineBatches( ch, n ) {
    return n <= 1 ? ch.map { [ it ] } : ch.toSortedList { a, b -> a[0] <=> b[0] }.flatMap { it.collate( n ) }
}

//[ columns, sequences ] of a model: <Repeat>.hmm, or the folder of its build (<Repeat>/<Repeat>.hmm)
def modelSize( Repeat, Model ) {
    def Hmm = Model.isDirectory() ? Model.resolve( "${Repeat}.hmm" ) : Model
    def Columns = 0, Seqs = 0
    Hmm.withReader { r ->
        String l
        while ( ( l = r.readLine() ) != null ) {
            if ( l.startsWith( 'LENG' ) ) Columns = l.trim().split( /\s+/ )[1] as int
            else if ( l.startsWith( 'NSEQ' ) ) { Seqs = l.trim().split( /\s+/ )[1] as int; break }
            else if ( l.startsWith( 'HMM ' ) ) break
        }
    }
    return [ Columns, Seqs ]
}

//Seconds of a search (HMMER 3.4, 8 CPUs), only used to pack the tasks: a start, the filters (columns x bases) and the
//hits (the sequences of the model stand for them: a model of a round is made of the copies it won). Fit to 1,914 searches
//of a genome of 246 Mb; a single search can take 10 times as long as estimated. --refineSearchSpeed: for a faster nhmmer.
//Share: the part of the genome that is searched
def searchSeconds( Columns, Seqs, GenomeSize, Share ) {
    return ( 5 + ( 25 * Columns / 1e3 * GenomeSize / 1e9 + 22 * Math.pow( Columns / 1e3, 1.8 ) * Math.pow( Seqs / 100, 0.5 ) ) * Share ) / ( params.refineSearchSpeed as double )
}

//Searches packed into tasks: [ item, seconds ] -> lists of items. Longest first, the same tasks when the run is resumed
def packSearches( List Items ) {
    def Limit = 60 * ( params.refineSearchMinutes as double )
    def Tasks = [], Cur = [], Sum = 0
    Items.sort { a, b -> b[1] <=> a[1] ?: a[0].name <=> b[0].name }.each { Item, Seconds ->
        if ( Cur && Sum + Seconds > Limit ) { Tasks << Cur; Cur = []; Sum = 0 }
        Cur << Item; Sum += Seconds
    }
    if ( Cur ) Tasks << Cur
    return Tasks
}

//Models: (Repeat, model). Parts: the list of the parts of the genome, one item (an empty list without them).
//Returns (What, models of the task, "" or .part_<k>of<n>, the fasta or FM-index to search)
def searchTasks( What, Models, HMMRDB, Parts ) {
    def GenomeSize = file( params.Genome ).size() as double
    return Models.toList().map { [ it ] }.combine( HMMRDB ).combine( Parts.map { [ it ] } ).flatMap { All, DB, P ->
        def Sized = All.collect { Repeat, Model -> [ Model, *modelSize( Repeat, Model ) ] }
        def Long  = Sized.findAll { P && it[1] * GenomeSize >= ( params.refineSplitLoad as double ) }
        def Tasks = packSearches( ( Sized - Long ).collect { M, C, N -> [ M, searchSeconds( C, N, GenomeSize, 1 ) ] } )
                        .collect { tuple( What, it, "", DB ) }
        def Packs = packSearches( Long.collect { M, C, N -> [ M, searchSeconds( C, N, GenomeSize, 1 / P.size() ) ] } )
        P.each { f -> Packs.each { Tasks << tuple( What, it, ( f.name =~ /\.part_\d+of\d+/ )[0], f ) } }
        return Tasks
    }
}
