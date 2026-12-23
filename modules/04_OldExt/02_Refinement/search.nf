/*
 * The tasks of a genome search of the refinement (AncientMode), for searchModels (main.nf).
 *
 * The searches of a round run side by side and the round waits for the slowest. The search time grows with the length
 * of the model, the size of the genome and the number of hits, so a few long, abundant models set the time of every
 * round. A model whose columns times the bases of the genome reach --refineSplitLoad is therefore searched against
 * --refineSearchParts parts of the genome (splitGenome), one task each. The other models are searched against the
 * whole genome, --refineSearchBatch models per task. The parts hold whole sequences and are searched with the size of
 * the whole genome (nhmmer -Z). The hits are nearly the same, not identical: nhmmer reads its target in blocks that run
 * on across sequences, so some hits end elsewhere or score differently, as they also do when the sequences of a genome
 * are in another order. In a 246 Mb genome, for a model of 5,836 columns with 25,300 hits, 96% of the hits were
 * identical, 3% had the same alignment with another envelope or score (up to 1.5 bits), and 1% differed in the
 * alignment ends or were found in one of the two searches only. MergeParts.py puts the tables of the parts together
 * where they are read.
 */

//Are long models searched against parts of the genome? (an FM-index is one file, and is not split)
def splitSearches() {
    return params.hmmerIndex == "fasta" && ( params.refineSearchParts as int ) > 1
}

//Items in tasks of <n>: one per task as they arrive, or in name order (the same batches when the run is resumed)
def refineBatches( ch, n ) {
    return n <= 1 ? ch.map { [ it ] } : ch.toSortedList { a, b -> a[0] <=> b[0] }.flatMap { it.collate( n ) }
}

//Columns of a model: <Repeat>.hmm, or the folder of its build (<Repeat>/<Repeat>.hmm)
def modelColumns( Repeat, Model ) {
    def Hmm = Model.isDirectory() ? Model.resolve( "${Repeat}.hmm" ) : Model
    def Columns = 0
    Hmm.withReader { r ->
        String l
        while ( ( l = r.readLine() ) != null ) {
            if ( l.startsWith( 'LENG' ) ) { Columns = l.trim().split( /\s+/ )[1] as int; break }
            if ( l.startsWith( 'HMM ' ) ) break
        }
    }
    return Columns
}

//Models: (Repeat, model). Parts: the list of the parts of the genome, one item (an empty list without them).
//Returns (What, models of the task, "" or .part_<k>of<n>, the fasta or FM-index to search)
def searchTasks( What, Models, HMMRDB, Parts ) {
    def GenomeSize = file( params.Genome ).size()
    def Kind = Models.branch { Repeat, Model ->
        inParts: splitSearches() && GenomeSize * ( modelColumns( Repeat, Model ) as double ) >= ( params.refineSplitLoad as double )
        whole: true
    }
    def Split = Kind.inParts.combine( Parts.map { [ it ] } )
                    .flatMap { Repeat, Model, P -> P.collect { f -> tuple( What, [ Model ], ( f.name =~ /\.part_\d+of\d+/ )[0], f ) } }
    def Whole = refineBatches( Kind.whole, params.refineSearchBatch as int ).map { b -> [ b.collect { it[1] } ] }.combine( HMMRDB )
                    .map { M, db -> tuple( What, M, "", db ) }
    return Split.mix( Whole )
}
