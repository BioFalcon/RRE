#!/usr/bin/env nextflow

def helpMessage() {
  log.info"""
  ==============================================================
    ▄▄▄▄▄▄▄   ▄▄▄▄▄▄▄    ▄▄▄▄▄▄▄ 
    ███▀▀███▄ ███▀▀███▄ ███▀▀▀▀▀ 
    ███▄▄███▀ ███▄▄███▀ ███▄▄    
    ███▀▀██▄  ███▀▀██▄  ███      
    ███  ▀███ ███  ▀███ ▀███████ 
    Recursive Repeat    Extension
  ==============================================================

  Usage: nextflow run RRE.nf [PARAMETERS]

  Parameters:
  --Genome               Genome to be analyzed in fasta format.
  --consensus            Consensus sequences in fasta format (not used with --AncientMode).
  --outDir               Output directory (default:./Results).
  --extension            Number of bases to extend the consensus (default:250)
  --workflow             Workflow to use for the extension [HEEA|RRE]
  --maxExtensionSize     Maximum size for the extension to be considered  (default:25000)
                         NOTE:In recursive extension, this limit only applies to each side separately
  --hyperT               Activate Hyperthreading (off by default)
  --hmmerIndex           Target of every nhmmer search: 'fm' (FM-index of the genome, built with makehmmerdb)
                         or 'fasta' (the genome fasta itself) (default:fasta)
  --alnFile         Alignment file of the consensus sequences in stockholm format.
  --maxRounds           Maximum number of rounds for the recursive extension (default:50)

  AncientMode (--AncientMode; see README.md and CHANGELOG.md):
  --rfAll                 Seed without #=GC RF: every column with a residue is a match column
  --rfFromOccupancy       Seed without #=GC RF: match columns by occupancy (>= rfMinOcc)
                          (without either, every seed family needs a #=GC RF line)
  --rfMinOcc              Min. fraction of spanning sequences for a match column (default:0.5)
  --minConservation       Min. conservation of the new edge of an extension (default:0.45)
  --supportWindow         Window, in match columns, to judge the new edge (default:10)
  --minCopies             Min. copies supporting each new edge column (default:10)
  --minBits               Min. nhmmer bit score of hits used for extension (default:30)
  --maxRetries            Failed rounds retried before a side stops (default:3)
  --maxIdentity           Identity above which copies are collapsed [auto|0.80-0.98] (default:auto)
  --curationIdentityExp   Column score: (1-entropy)^IdentityExp * (1-gaps)^GapExp (default:1.4)
  --curationGapExp        (default:0.3)
  --curationMaxThresh     Cap on the column-score threshold (default:0.1)
  --curationMinCoverage   Min. fraction of the copies with a base for a column to be kept (default:0.3)
  --anchorLength          Anchored stop rule: model bases searched with the new bases (default:500)
  --anchorSpan            Anchor bases next to the new bases that copies must span (default:300)
  --anchorMinRatio        Min. fraction of anchored copies continuing; 0 disables (default:0.2)
  --anchorMinCopies       Min. continuing copies (fewer in low-copy genomes) (default:5)
  --anchorMaxJump         Stop when anchored copies jump above this x previous (default:3)
  --refineRounds          Rounds of the final refinement of the models of the run, in which they compete for
                          their genome copies; 0 to 5, 0 skips it (default:5)
  --refineMinWon          Min. joined sequences a model must win: under it, it goes back to its seed sequences
                          in the next round and is dropped in the final competition (default:10)
  --refineRejoin          Re-join ladder models that went around a circular element: an LTR seed whose two
                          arms are the two ends of the same internal region and overlap (default:true)
  --refineSearchMinutes   Genome searches of the refinement are packed into tasks of about this long (default:10;
                          0: every search a task of its own)
  --extensionBatch        Repeats per extension task, one after the other (default:5)
  --refineSearchParts     Long models are searched against this many parts of the genome, side by side; the hits
                          are the same (default:8; 1: no parts)
  (further --refine* options: README.md)
  


  Help:
  --h,--help            Show this help message and exit.
  """.stripIndent()
  return ""
}


/************************************************
****                                         ****
****         Variable Initialization         ****
****                                         ****
************************************************/

//Initialize variables
params.Genome                      = ""
params.consensus                   = ""
params.outDir                      = "./Results"
params.extension                   = 250
params.workflow                    = ""
params.help                        = ""
params.h                           = ""
params.hmmerIndex                  = "fasta" //Target of every nhmmer search: fm (makehmmerdb FM-index) or fasta (the genome fasta)
params.maxExtensionSize            = 25000
params.hyperT                      = ""
params.alnFile                     = ""
params.maxRounds                   = 50  
params.maxFamilies                 = 10
params.SampleSeqs                  = 25

//Filtering parameters
params.hmmEValue                   = 1e-5

//Initialize Curation parameters
params.noiseThreshold              = 0.2

//Variables for debugging and advanced usage
params.maxCentralRounds            = 1 

//Other parameters
params.prevRoundCoverage           = 0.5

//Parameter for HMMER Results (in case of available)
params.hmmResults                  = ""

//Parameter for AncientMode
params.AncientMode                   = ""

//AncientMode: model building and extension judgement
params.rfMinOcc                    = 0.5   //Min. fraction of spanning sequences with a residue for a match (RF) column (extension rounds, and the seed with --rfFromOccupancy)
params.minConservation             = 0.45  //Min. mean frequency of the most common base at the new edge of an extension
params.supportWindow               = 10    //Window, in match columns, used to judge the new edge
params.minBits                     = 30    //Min. nhmmer bit score of hits used for extension
params.maxRetries                  = 3     //Failed rounds retried (with relaxed search) before a side stops
params.minCopies                   = 10    //Min. copies supporting each column of a new edge
params.maxIdentity                 = "auto" //Identity above which copies (segmental duplications) are collapsed into one representative;
                                            //auto: halfway between the median pairwise identity of the copies and 1
//AncientMode: refinement of the final models, all repeats of the run together (modules/04_OldExt/02_Refinement/loop.nf)
params.refineRounds                = 5      //Rounds of search, competition and rebuild (0 to 5; 0: no refinement, the final model stands)
params.refineMinWon                = 10     //Min. joined sequences won: under it a model goes back to its seed sequences, and is dropped in the final competition
params.refineTrimEdges             = true   //Trim noisy match columns from the ends of the ladder models before the refinement
params.refineMergeIdentity         = 95     //Ladder models are merged at >= this % identity
params.refineMergeCoverage         = 0.95   //... over >= this share of BOTH models
params.refineMergeWindow           = 200    //... unless a window of this many positions (0: no such check)
params.refineMergeWindowIdentity   = 90     //    is under this % identity
params.refineJoinGap               = 1000   //Hits of a ladder model within this many bp are parts of one copy
params.refineJoinSlack             = 20     //... if the next hit starts on the ladder not more than this before the end of the hit before it
params.refineJoinMaxLength         = 3      //... and the joined sequence is not longer than this x the ladder (0: no limit)
params.refineRejoin                = true   //Re-join ladder models that went around a circular element (an LTR seed whose two arms overlap)
params.refineRejoinShare           = 0.1    //... when this share of the hits of an arm are directly followed by a hit of the other arm, the wrong way round
params.refineRejoinPairs           = 20     //... and there are at least this many such pairs of hits
params.extensionBatch              = 5      //Repeats per extension task, one after the other (the shorter steps before and after it: 5 to 10 times as many)
params.refineSearchMinutes         = 10     //Genome searches are packed into tasks of about this long, estimated for HMMER 3.4 (0: every search a task of its own)
params.refineSearchSpeed           = 1      //... speed of the nhmmer that is used, relative to HMMER 3.4 (for a faster build)
params.refineSearchBatch           = ""     //Removed: use --refineSearchMinutes
params.refineSearchParts           = 8      //Long models are searched against this many parts of the genome, side by side (1: no parts;
                                            //only with --hmmerIndex fasta)
params.refineSplitLoad             = 5e11   //... a model is long if its columns x the bases of the genome reach this (2,000 columns at 250 Mb)
params.refineBuildBatch            = 10     //Models per build task
params.refineIterations            = ""     //Removed (iterations of the old refinement of each model on its own): use --refineRounds
params.curationIdentityExp        = 1.4    //AncientMode alignment cleaning (MSACuration.py) in the extension rounds: column score is
params.curationGapExp             = 0.3    //(1 - entropy)^curationIdentityExp * (1 - gap fraction)^curationGapExp,
params.curationMaxThresh          = 0.1    //and the threshold used to filter columns is capped at curationMaxThresh
params.curationMinCoverage        = 0.3    //Columns with bases in fewer than this fraction of the copies are removed (at least 2)
params.anchorLength              = 500    //Extension rounds: genomic copies of the model's outer anchorLength bases must
params.anchorSpan                = 300    //continue colinearly into the new bases: of the copies spanning the anchorSpan
params.anchorMinRatio            = 0.2    //anchor bases next to them, at least anchorMinRatio and anchorMinCopies; the
params.anchorMinCopies           = 5      //(at most half the anchored copies, at least 2, in low-copy genomes); the side stops at the second unsupported round in a row (anchorMinRatio 0: no check),
params.anchorMaxJump             = 3      //or when the anchored copies jump above anchorMaxJump x the lower of the last two rounds
params.rfAll                       = false  //AncientMode seed: every alignment column with a residue is a match column
params.rfFromOccupancy             = false  //AncientMode seed: match columns are those where >= rfMinOcc of the sequences spanning them have a base
                                            //Without either, every seed family must have a #=GC RF line

//Parameter for Horizontal cleaning
params.percentVertical             = 0.3

//Parameters for Polishing
params.polishminHits                = 10
params.polishLengthLimitMultiplier  = 1.5
params.polishWindow                 = 10000
params.polishCoverage               = 50

/************************************************
****                                         ****
****               Variable Check            ****
****                                         ****
************************************************/

//Check if help needed
if ( params.help || params.h ){
    exit 0, helpMessage()
}

//Check if required files/arguments to run are present
if ( !params.Genome){
    exit 1, helpMessage() + "--Genome not specified !!!"
} else if (!params.consensus && !params.AncientMode){
    exit 1, helpMessage() + "--consensus not specified !!!"
} else if (!params.alnFile){
    exit 1, helpMessage() + "--alnFile not specified !!!"
} else if ( !params.workflow ){
    exit 1, helpMessage() + "--workflow not specified !!!"
} else if ( params.workflow != "RRE" && params.workflow != "HEEA" ){
    exit 1, helpMessage() + "--workflow must be either 'RRE' or 'HEEA' !!!"
} else if ( params.hmmerIndex != "fm" && params.hmmerIndex != "fasta" ){
    exit 1, helpMessage() + "--hmmerIndex must be either 'fm' or 'fasta' !!!"
} else if ( params.rfAll && params.rfFromOccupancy ){
    exit 1, helpMessage() + "--rfAll and --rfFromOccupancy are alternatives, use only one !!!"
} else if ( (params.rfAll || params.rfFromOccupancy) && !params.AncientMode ){
    exit 1, helpMessage() + "--rfAll and --rfFromOccupancy are only used with --AncientMode !!!"
} else if ( !("${params.refineRounds}" ==~ /[0-5]/) ){
    exit 1, helpMessage() + "--refineRounds must be a whole number from 0 (no refinement) to 5 !!!"
} else if ( "${params.refineSearchBatch}" != "" ){
    exit 1, "--refineSearchBatch is no longer an option: use --refineSearchMinutes (0: every search a task of its own)"
} else if ( "${params.refineIterations}" != "" ){
    exit 1, "--refineIterations is no longer an option: the refinement of each model on its own was replaced by the refinement of " +
            "all models of the run together. Use --refineRounds (0 to 5, default 5; 0 skips the refinement) !!!"
}

//AncientMode takes the consensus of each family from the seed alignment
if ( params.AncientMode && params.consensus ){
    log.warn "--consensus is not used with --AncientMode: the consensus is derived from the match columns of the seed alignment"
}

/************************************************
****                                         ****
****              Variable Setup             ****
****                                         ****
************************************************/

//Setup hyperT parameter
if (params.hyperT){
    hyperT = "True"
} else {
    hyperT = "False"
}


if (params.hmmResults){
    hmmResults = file(params.hmmResults)
}

//Obtain the absolute paths for all the required files
outDir             = file(params.outDir)
Genome             = file(params.Genome)
consensus          = params.AncientMode ? null : file(params.consensus)
consensusAln       = file(params.alnFile)

CurateScript       = file("./utils/MSACuration.py")
SeedScript         = file("./utils/SeedPrep.py")
CoverageScript     = file("./utils/CoverageSelection.py")
RREScript          = file("./utils/RecursiveExtension.sh")
RREOLDScript       = file("./utils/RecursiveOldExt.sh")
CoordExtractScript = file("./utils/CoordinateExtraction.py")
OutlierScript      = file("./utils/FamilyDetection.py")
VerticalScript     = file("./utils/VerticalCleaning.py")
RefineScript       = file("./utils/RefineModel.sh")
ReportScript       = file("./utils/CurationReport.py")

/************************************************
****                                         ****
****                Print log                ****
****                                         ****
************************************************/
//Print log with used paths
log.info"""
  ==============================================================
    ▄▄▄▄▄▄▄   ▄▄▄▄▄▄▄    ▄▄▄▄▄▄▄ 
    ███▀▀███▄ ███▀▀███▄ ███▀▀▀▀▀ 
    ███▄▄███▀ ███▄▄███▀ ███▄▄    
    ███▀▀██▄  ███▀▀██▄  ███      
    ███  ▀███ ███  ▀███ ▀███████ 
    Recursive Repeat    Extension
  ==============================================================   
""".stripIndent()
log.info "Running the pipeline with the following parameters: "
log.info "============================================================="
log.info "Genome path                : ${params.Genome}"
log.info "Consensus path             : ${params.AncientMode ? "derived from the seed alignment" : params.consensus}"
log.info "Alignment file             : ${params.alnFile}"
log.info "Output path                : ${params.outDir}"
log.info "Extension size             : ${params.extension}"
log.info "Output path                : ${params.outDir}"
log.info "Maximum extension size     : ${params.maxExtensionSize}"
log.info "HMMER search target        : ${params.hmmerIndex == "fasta" ? "genome fasta" : "FM-index of the genome"}"
log.info "============================================================="
log.info "Running the pipeline with the following hardcoded parameters:"
log.info "Curation script path       : ${CurateScript}"
log.info "Coverage script path       : ${CoverageScript}"
log.info "Outlier detection script   : ${OutlierScript}"
log.info "Coordinate extraction scr. : ${CoordExtractScript}"
log.info "Vertical cleaning script   : ${VerticalScript}"
log.info "============================================================="

/************************************************
****                                         ****
****            Include modules              ****
****                                         ****
************************************************/

//Preprocessing
include {prepareSeeds       } from './modules/01_Preprocessing/00_SeedPrep'
include {prepareWorkDir    } from './modules/01_Preprocessing/01_WorkDirPrep'
include {makeHmmerDB     } from './modules/01_Preprocessing/02_HMMDBBuild'
include {buildSeedHMMs} from './modules/01_Preprocessing/03_CreateHMM'
include {searchSeeds      } from './modules/01_Preprocessing/04_HMMRun'
include {importSeedHits   } from './modules/01_Preprocessing/04_HMMRun'
include {selectFamilies   } from './modules/01_Preprocessing/05_HMMSelection'
include {indexGenome        } from './modules/01_Preprocessing/06_FAIndex'

//RRE
////Extension Central
if ( params.AncientMode ){
    include { centralExtension } from './modules/04_OldExt/01_CentralExtension/main.nf'
} else {
    include { centralExtension } from './modules/02_RRE/01_CentralExtension/main.nf'
}

////Recursive Extension
include {recursiveExtension } from './modules/02_RRE/02_RecursiveExtension/main.nf'

////Final model of each repeat and refinement of the models of the run (AncientMode)
include {buildFinalModel } from './modules/04_OldExt/02_Refinement/main.nf'
include {REFINE     } from './modules/04_OldExt/02_Refinement/loop.nf'
include {makeCurationReport } from './modules/04_OldExt/03_CurationReport/main.nf'

//HEEA
////Exntension HEEA
include { HEEAExtension } from './modules/03_HEEA/01_HEEAExtension/main.nf'

//Polishing
include { polishModels      } from './modules/05_Polishing/01_Polishing/main.nf'

//CDHit
include { clusterModels          } from './modules/06_CDHit/01_CDHit/main.nf'
include { clusterModelsHEEA      } from './modules/06_CDHit/02_CDHitHEEA/main.nf'

/************************************************
*************************************************
****                Workflow                 ****
*************************************************
************************************************/

workflow HEEA{
    take:
        Consensus
        HMMRDB
        ConsensusFasta
        GenomeIndex
        HMMROut
        outDir
        Genome
        CurateScript
        OutlierScript
        CoordExtractScript

    main:
    HEEAExtension(Consensus,
                        HMMRDB,
                        ConsensusFasta,
                        GenomeIndex,
                        HMMROut,
                        outDir,
                        Genome,
                        CurateScript,
                        OutlierScript,
                        CoordExtractScript)

    clusterModelsHEEA( HEEAExtension.out.flatten() ,
               outDir,
               ConsensusFasta,
               consensusAln )
}

workflow RRE{
    take:
        ConsensusSelection
        HMMRDB
        ConsensusFasta
        FAIndex
        HMMROut
        outDir
        Genome
        CurateScript
        OutlierScript
        CoordExtractScript
        RREScript
        RREOLDScript
        VerticalScript
        CoverageScript
        SeedAln
        RefineScript
        ReportScript

    main:
    //////////////////////////////////////////////
    //Central Extension
    //////////////////////////////////////////////
    //AncientMode has no central extension: the seed's model is handed to both sides
    //Repeats of the tasks of the steps that take one repeat after the other: in AncientMode --extensionBatch per task
    //(the same batches when the run is resumed). The names are dealt out in turn, so that the first ones, often the
    //largest families, do not share a task
    def batches = { ch, n ->
        n <= 1 ? ch.map { [ it ] } : ch.toSortedList().flatMap { L ->
            def B = Math.ceil( L.size() / n ) as int
            (0..<B).collect { b -> (0..<L.size()).findAll { i -> i % B == b }.collect { i -> L[i] } } } }
    def Batch = params.AncientMode ? params.extensionBatch as int : 1

    if ( params.AncientMode ){
    centralExtension( batches( ConsensusSelection.map { it.text.trim() }, 10 * Batch ),
                          HMMROut,
                          outDir,
                          SeedAln
                        )
    } else {
    centralExtension( ConsensusSelection,
                          HMMRDB,
                          ConsensusFasta,
                          FAIndex,
                          HMMROut,
                          outDir,
                          Genome,
                          CurateScript,
                          OutlierScript,
                          CoordExtractScript
                        )
    }

    //////////////////////////////////////////////
    //Recursive Extension
    //////////////////////////////////////////////
    //In case of AncientMode script
    if ( params.AncientMode ){
        RREScript = RREOLDScript
    }

    def Extend = params.AncientMode ? centralExtension.out.AllSides.flatten().map { it.name } : centralExtension.out.AllSides.map { it[0] }
    recursiveExtension( batches( Extend, Batch ),
                        HMMRDB,
                        FAIndex,
                        outDir,
                        CurateScript,
                        OutlierScript,
                        Genome,
                        RREScript,
                        CoordExtractScript,
                        VerticalScript )

    //////////////////////////////////////////////
    //Final model and refinement (AncientMode)
    //////////////////////////////////////////////
    //Final model of each repeat before refinement, WorkDir/<Repeat>/FinalModel: the merge of its extension rounds
    if ( params.AncientMode ){
    buildFinalModel( batches( recursiveExtension.out.flatten().map { it.name }, 5 * Batch ),
                    outDir,
                    RefineScript )

    //Refinement, on all repeats of the run together: they compete for their genome copies in --refineRounds rounds.
    //Writes WorkDir/<Repeat>/RefinedModel of the repeats it keeps, and Refinement/ with its tables
    if ( "${params.refineRounds}" != "0" ){
        def byName = { f -> tuple( f.name.replaceAll( /\.(stk|hmm)$/, '' ), f ) }
        Finals = buildFinalModel.out.Alignments.flatten().map( byName )
                                .join( buildFinalModel.out.Models.flatten().map( byName ) )
                                .join( buildFinalModel.out.Seeds.flatten().map( byName ) )
        REFINE( Finals,
                    HMMRDB,
                    Genome,
                    FAIndex,
                    outDir )
        Refined = buildFinalModel.out.Check.flatten().combine( REFINE.out.Done.ifEmpty( "none" ) ).map { it[0].name }
    } else {
        Refined = buildFinalModel.out.Check.flatten().map { it.name }
    }

    //Report of the alignment cleaning in each extension round and of the columns of the refined model: WorkDir/<Repeat>/Report
    makeCurationReport( batches( Refined, 10 * Batch ),
                        outDir,
                        ReportScript )
    }
    
    //////////////////////////////////////////////
    //Polishing
    //////////////////////////////////////////////
    if ( !params.AncientMode ){
    polishModels( recursiveExtension.out.flatten().map { tuple( it.name, it ) } ,
                outDir,
                CoverageScript,
                CurateScript,
                Genome,
                HMMRDB )

    //////////////////////////////////////////////
    //Merging
    //////////////////////////////////////////////
    clusterModels( polishModels.out.flatMap{ n -> [n[1]]}.collect(),
           outDir,
           ConsensusFasta,
           consensusAln )
    }
}

//Main workflow
workflow{
    //Create Workdir and result dir
    if (!outDir.exists()){
        outDir.mkdirs()
    }
    outDir=Channel.fromPath(outDir)
    prepareWorkDir(outDir)

    //Make Channels 
    Genome             = Channel.fromPath(Genome)
    consensusAln       = Channel.fromPath(consensusAln)
    SeedScript         = Channel.fromPath(SeedScript)
    CurateScript       = Channel.fromPath(CurateScript)
    CoverageScript     = Channel.fromPath(CoverageScript)
    OutlierScript      = Channel.fromPath(OutlierScript)
    RREScript          = Channel.fromPath(RREScript)
    RREOLDScript       = Channel.fromPath(RREOLDScript)
    CoordExtractScript = Channel.fromPath(CoordExtractScript)
    VerticalScript     = Channel.fromPath(VerticalScript)
    RefineScript       = Channel.fromPath(RefineScript)
    ReportScript       = Channel.fromPath(ReportScript)
    hyperTCh           = Channel.from(hyperT)

    /************************
    ***** Preprocessing ***** 
    *************************/
    //////////////////////////////////////////////
    //Preprocessing steps
    //////////////////////////////////////////////
    
    ////Create HMM database
    makeHmmerDB(Genome)

    ////AncientMode: match columns and consensus of each family from the seed alignment
    if ( params.AncientMode ){
        prepareSeeds(consensusAln, SeedScript)
        SeedAln   = prepareSeeds.out.Stk
        consensus = prepareSeeds.out.Fasta
    } else {
        SeedAln   = consensusAln
        consensus = Channel.fromPath(consensus)
    }

    ////Create HMM models and split them
    buildSeedHMMs(SeedAln)

    if ( params.hmmResults ){
        ////Hits given with --hmmResults: cleaned as the hits of searchSeeds, only the families of the seed alignment
        HMMER_Results = importSeedHits( Channel.fromPath(params.hmmResults, checkIfExists: true),
                                      buildSeedHMMs.out.AlHMM )
    } else {
        ////Run HMMERsearch
        searchSeeds( makeHmmerDB.out.collect(),
                   buildSeedHMMs.out.SplitHMM.flatMap() ) 

        ////Select the consensi to extend
        HMMER_Results = searchSeeds.out.collectFile(name:"HMMER_Results.txt")
    }

    selectFamilies(HMMER_Results)
    
    ////Create fai index for posterior runs
    indexGenome(Genome)

    if ( params.workflow == "RRE" ){
        RRE( selectFamilies.out.splitText(by:1, file:true),
                           makeHmmerDB.out.collect(),
                           consensus.collect(),
                           indexGenome.out.collect(),
                           HMMER_Results.collect(),
                           outDir.collect(),
                           Genome.collect(),
                           CurateScript.collect(),
                           OutlierScript.collect(),
                           CoordExtractScript.collect(),
                           RREScript.collect(),
                           RREOLDScript.collect(),
                           VerticalScript.collect(),
                           CoverageScript.collect(),
                           SeedAln.collect(),
                           RefineScript.collect(),
                           ReportScript.collect() )

    } else if ( params.workflow == "HEEA" ){
        HEEA( selectFamilies.out.splitText(by:1, file:true),
                           makeHmmerDB.out.collect(),
                           consensus.collect(),
                           indexGenome.out.collect(),
                           HMMER_Results.collect(),
                           outDir.collect(),
                           Genome.collect(),
                           CurateScript.collect(),
                           OutlierScript.collect(),
                           CoordExtractScript.collect() )
    } 
}