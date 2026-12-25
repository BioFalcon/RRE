# RRE – Recursive Repeat Extender

Recursive Repeat Extender (RRE) is a Nextflow DSL2 pipeline for extending and polishing repeat consensus sequences produced by tools like RepeatModeler2. It also ships an alternative HEEA workflow which employing an iterative extension strategy.

## Requirements
- Nextflow ≥ 22.03.0-edge (DSL2 enabled)
- Apptainer/Singularity or Docker (recommended to keep dependencies consistent, we provide a Docker container in dockerhub under `biofalcon/rre` which is already included in the nextflow config file and should be pulled automatically)
- Repeat libraries produced by RepeatModeler2 (`.stk` **and** `.fa` )
  
## Inputs
Required flags:
- `--Genome` — genome FASTA
- `--consensus` — consensus sequences FASTA (e.g. RepeatModeler2 output). Note that RRE expects sequence names to list the family classification after a `#` character (e.g. `>rnd-1_family-101#LTR`). Not used with `--AncientMode`, which takes each family's consensus from its seed alignment.
- `--alnFile` — seed alignments in Stockholm (`.stk`) alignment format. Note that sequence names must match the entries in the `--consensus` file.
- `--workflow` — either `RRE` or `HEEA`

Optional/advanced:
- `--outDir` — output folder (default `./Results`)
- `--hmmResults` — precomputed nhmmer hits, to skip the initial search: a raw `nhmmer --tblout` or the hit table of an earlier RRE run. Only hits with E-value ≤ `--hmmEValue` of the families in `--alnFile` are used; query names must match the `#=GF ID` of the seeds, target names the `--Genome` sequences
- `--AncientMode` — use extension strategy for older repeats (options below)
- `--hyperT` — enable hyperthreading flag passed to some tools
- `--hmmerIndex` — target of every nhmmer search: `fasta` (default; the genome fasta itself, no index) or `fm` (FM-index of the genome built with `makehmmerdb`, 10 Mb blocks)

Key parameters (current defaults from `RRE.nf`):
- `--extension` 250 (bases added each round)
- `--maxExtensionSize` 25000
- `--maxRounds` 50 (recursive rounds)
- `--maxCentralRounds` 1 (central extension rounds; AncientMode has none)
- `--maxFamilies` 10 (per repeat family)
- `--SampleSeqs` 25 (sequences sampled per round)
- `--hmmEValue` 1e-5 (HMMER filtering)
- `--noiseThreshold` 0.2 (For alignment cleaning)
- `--prevRoundCoverage` 0.5 (Overlap that is required when sampling new sequences)
- `--percentVertical` 0.3 (vertical cleaning)
- `--polishminHits` 10 
- `--polishLengthLimitMultiplier` 1.5
- `--polishWindow` 10000
- `--polishCoverage` 50

AncientMode options (only used with `--AncientMode`; see `CHANGELOG.md` for how each step works):

| Option | Default | What it does |
|---|---|---|
| `--rfAll` | off | Seed without a `#=GC RF` line: every alignment column with a residue is a match column. Right for alignments without insert columns (e.g. cut to consensus columns); a gappy alignment gives a long model of near-empty positions. |
| `--rfFromOccupancy` | off | Seed without a `#=GC RF` line: match columns are those where at least `--rfMinOcc` of the sequences spanning them have a base (as HMMER's `--symfrac`). Use for gappy alignments. Either option replaces the RF line of every family, also of families that have one. |
| `--rfMinOcc` | 0.5 | Minimum fraction of spanning sequences with a residue for a column to become a match (RF) column, in the extension rounds and for the seed with `--rfFromOccupancy`. |
| `--minConservation` | 0.45 | Minimum mean frequency of the most common base at the new edge of an extension; the unconserved edge is trimmed. |
| `--supportWindow` | 10 | Window, in match columns, used to judge the new edge. |
| `--minCopies` | 10 | Minimum copies supporting each column of a new edge. |
| `--minBits` | 30 | Minimum nhmmer bit score of the hits used for extension. |
| `--maxRetries` | 3 | Failed rounds retried, with a wider flank, more copies and a lower bit score, before a side stops. |
| `--maxIdentity` | auto | Identity above which copies are collapsed into one representative (segmental duplications). `auto`: halfway between the copies' median pairwise identity and 1, within 0.80–0.98. A number fixes it. |
| `--curationIdentityExp` | 1.4 | Alignment cleaning in the extension rounds: columns are scored as `(1 - entropy)^curationIdentityExp * (1 - gap fraction)^curationGapExp`. |
| `--curationGapExp` | 0.3 | See above. |
| `--curationMinCoverage` | 0.3 | Alignment cleaning: columns with a base in fewer than this fraction of the copies are removed (at least 2 copies), before the remaining columns are scored. |
| `--curationMaxThresh` | 0.1 | Cap on the column-score threshold used to filter columns. `Results/WorkDir/<Repeat>/Report/<Repeat>.CurationReport.pdf` shows, for every round and failed attempt, the distribution of the column scores, the valley selected and whether the cap was used (values in `<Repeat>.CurationRounds.tsv`), then the final model from the alignment of its copies: depth, agreement with the consensus base, deletions and call margin along the model, and where copies start and end (`<Repeat>.FinalModelColumns.tsv`), and the same metrics with copy divergence and length for the merged alignment and each refinement iteration, overlaid (`<Repeat>.RefinementColumns.tsv`). |
| `--anchorLength` | 500 | Genome-anchored stop rule: each round's new bases are searched joined to the model's outer `anchorLength` bases. |
| `--anchorSpan` | 300 | Copies spanning these anchor bases next to the new bases are the anchored copies. |
| `--anchorMinRatio` | 0.2 | Minimum fraction of the anchored copies that must continue into the new bases. 0 disables the anchored rule. |
| `--anchorMinCopies` | 5 | Minimum number of continuing copies (with fewer than 10 anchored copies: half of them, at least 2). A partly supported round keeps its supported bases; the side stops at the second such round in a row. |
| `--anchorMaxJump` | 3 | The side stops when the anchored copies rise above this many times the lower count of the previous two rounds (the edge has run into a more abundant repeat). The first round of a side is not used as a baseline. |
| `--refineRounds` | 5 | Rounds of the final refinement of the models, 0 to 5; 0 skips it (see "Refinement of the models" below). `--refineIterations` (the earlier refinement of each model on its own) no longer exists. |
| `--refineMinWon` | 10 | Minimum number of joined sequences a model must win in a round. Under it the model goes back to its seed sequences for the next round, and is dropped in the final competition. |
| `--refineTrimEdges` | true | Trim noisy match columns from both ends of each final model before the refinement (`utils/Refine/LadderTrim.py`). |
| `--refineMergeIdentity`, `--refineMergeCoverage` | 95, 0.95 | Two final models are merged (one is kept) when their consensi align at this identity (%) or more over this share or more of both. |
| `--refineMergeWindow`, `--refineMergeWindowIdentity` | 200, 90 | ... unless some window of this many positions is under this identity (%). `--refineMergeWindow 0` switches the check off. |
| `--refineJoinGap`, `--refineJoinSlack`, `--refineJoinMaxLength` | 1000, 20, 3 | Hits of a model on the same contig and strand are parts of one copy, and joined into one sequence, when they lie within `--refineJoinGap` bp, the next hit starts on the model at most `--refineJoinSlack` positions before the end of the hit before it, and the joined sequence is at most `--refineJoinMaxLength` times the model length (0: no limit). |
| `--refineRejoin`, `--refineRejoinShare`, `--refineRejoinPairs` | true, 0.1, 20 | A ladder model that went around a circular element is re-joined into element order and searched again (`utils/Refine/LadderRejoin.py`). The case: the seed is the LTR of an LTR element, so the left arm is the end of the internal region and the right arm its start, and after enough extension rounds the two overlap. It is triggered when, in the genome, hits of the right arm are directly followed by hits of the left arm: at least `--refineRejoinPairs` such pairs, and `--refineRejoinShare` of the hits of the rarer arm. The joint comes from the self-alignment of the ladder consensus and has to agree with the hit pairs; a model whose repeated ends are where its copies start (an LTR at both ends) is left as it is. |
| `--extensionBatch` | 5 | Repeats per extension task, one after the other. The short steps before and after the extension take 5 to 10 times as many per task. |
| `--refineSearchMinutes` | 10 | The genome searches of a round are packed into tasks of about this many minutes, from an estimate for HMMER 3.4 on 8 CPUs. With 0, every search is a task of its own. |
| `--refineSearchSpeed` | 1 | Speed of the nhmmer that is used relative to HMMER 3.4, for the estimate (2.5 for a build that is 2.5 times faster). |
| `--refineBuildBatch` | 10 | Models per model build task of the refinement. |
| `--refineSearchParts`, `--refineSplitLoad` | 8, 5e11 | A round waits for its slowest search. A long model, one whose match columns times the bases of the genome reach `--refineSplitLoad` (2,000 columns at 250 Mb), is searched against `--refineSearchParts` parts of the genome, one task each. The parts are made so that the hits are those of a search of the whole genome (whole sequences, the size of the whole genome for the E-values, and the same reading blocks of nhmmer; see `utils/Refine/SplitGenome.py`). `--refineSearchParts 1` switches it off; it is also off with `--hmmerIndex fm`. |

### Refinement of the models (AncientMode)

Each repeat gets, in `Results/WorkDir/<Repeat>/`: `Merge/`, the merge of the extension rounds (empty if neither side extended), and `FinalModel/`, the model of that merge, or of the seed if neither side extended (`SEED_ONLY.txt`). The final models are then refined together, all repeats of the run in one stage, because the models of related repeats find the same genome copies and have to compete for them (`modules/04_OldExt/02_Refinement/loop.nf`, scripts in `utils/Refine`):

1. **Ladder models.** The final model of each repeat (its seed and extension rounds merged) is its ladder model. Noisy ends are trimmed, and it stays fixed from then on. Near-identical ladder models are merged: one of the two is kept, with its own seed sequences only.
2. **Joined sequences.** The genome is searched with every ladder model. A ladder model that went around a circular element is re-joined and searched again (`--refineRejoin`). A copy of a long or old repeat is usually found as several hits, so hits of one model that are parts of one copy are joined into one sequence.
3. **Round 0.** The model of each repeat is built from its own seed sequences, aligned to its ladder model.
4. **Each round.** The genome is searched with every model (short searches share a task). Only hits inside the model's own joined sequences compete. Every hit goes to the model that scores best at its locus (bit score per model position), and a hit won wins its whole joined sequence. The model of the next round is built from the joined sequences won in this round, and from nothing else. A model that won fewer than `--refineMinWon` joined sequences goes back to its seed sequences.
5. **Final competition.** After `--refineRounds` rounds the genome is searched once more with the last models. Models that win fewer than `--refineMinWon` joined sequences are dropped, and the competition is repeated without them until none drops.

Results:

- `Results/WorkDir/<Repeat>/RefinedModel/`: the refined model of each repeat kept, with `<Repeat>.hmm`, `.Consensus.fa`, `.stk`, `.aln.fa`, `.RFclean.aln.fa`, `.support.tsv` and `.rounds.tsv`. A repeat that was merged into another, dropped in the final competition or could not be built has none; `FinalModel/NOT_REFINED.txt` says why.
- `Results/Refinement/`: `Refined.hmm` and `Refined.consensus.fa` (the refined models of the run), `repeats.tsv` (what happened to each repeat), `rejoin.tsv` (each ladder model: the hit pairs, the joint and whether it was re-joined) and `rejoined/` (the re-joined ladder models and their alignments), `rounds.tsv` (each repeat in each round: its set, its model, what it won, and how much its consensus changed against the round before), `round_summary.tsv` (one line per round, to judge whether the models settled or more rounds are needed), `ladders.tsv`, `merge.tsv`, `merge_pairs.tsv`, `merge_blocked.tsv`, `joined.tsv`, `final.tsv`, `final_passes.tsv`, `final_won.tsv` (the joined sequences every kept model won in the final competition, with their place in the genome: contig, start, end, model, strand, hits won, hits, bases, pieces, and the hits the model won in it with their bit scores), and `hits/<Repeat>.tbl.gz` (the final genome search of each refined model). `DONE` is written last (repeats of the run, repeats refined, rounds): the results of the stage are complete only when it is there.

A model build that fails on its data keeps the model of the round before (column `build` of `rounds.tsv`, and the note of the repeat in `repeats.tsv` if it was the last round). A build that is killed, out of memory or time, fails its task, which is run again with more memory (8, 32, 96, 256 GB). If no model can be built in a round the run stops with an error.

A repeat whose extension or final model keeps failing (after three retries, with more time and memory) is left out: Nextflow ignores the error (a `NOTE: ... Error is ignored` line in its log), the repeat gets no final model, and the run goes on with the other repeats.

All steps of the stage have the label `RRE_Refinement` in `nextflow.config`; the resources of the searches (`searchModels`, `searchLadders`) and builds (`buildModels`) are set by process name there. On genomes up to 600 MB the first attempt of the extension (2 h), the searches, the builds and the other steps of the refinement (1 h each) asks for little time, because the scheduler starts short jobs sooner; a task that needs longer is stopped and run again with more time (8 h, then 2 days), and an extension continues from its last finished round.

In AncientMode the seed Stockholm file (`--alnFile`) is the only input describing the families; `--consensus` is ignored. Each family needs a `#=GF ID` line, and a `#=GC RF` line marking its match columns (any non-gap character), as Dfam seeds have; without one, the run stops unless `--rfAll` or `--rfFromOccupancy` is given. The family's class is read from `#=GF TP` (`Unknown` if absent), and its consensus is the consensus of the model built from the match columns. Every AncientMode model, including the first genome search, is built from the match columns (`hmmbuild --hand`). To cut a Dfam seed down to a region of its consensus (for example its best conserved part):
```bash
bash DfamTruncationScript.sh Family.stk 81 281 [min_freq]
```
This keeps consensus positions 81 to 280 (the end is exclusive) and writes `<ID>.81-281.stk` and `<ID>.81-281.consensus.fa`, named after the `#=GF ID` of the input, ready for `--alnFile` and `--consensus`.

## Quickstart
1) Clone the pipeline using Git:

```bash
git clone https://github.com/BioFalcon/RRE
```

After cloning the repository, the `netflow.config` file need to be adjusted to run in the available compute environment.

2) Run the pipeline (RRE workflow example):

```bash
nextflow run RRE.nf \
	--Genome path/to/genome.fa \
	--consensus path/to/consensi.fa \
	--alnFile path/to/consensi.aln \
	--workflow RRE \
	--outDir ./Results \
```

Note: To run the HEEA workflow, set `--workflow HEEA` (same required inputs).

## Examples
1) Using the human genome (`HumanGenome.fa`; not included in this repository) to extend a repeat library:
```bash
nextflow run RRE.nf \
	--Genome ./HumanGenome.fa \
	--consensus ./examples/NormalRun/Consensus.fa \
	--alnFile ./examples/NormalRun/Consensus.stk \
	--workflow RRE \
	--outDir ./Results \
```

2) Using the human genome (`HumanGenome.fa`; not included in this repository) to extend an ancient repeat (CR1_Mam). The seed is the Dfam CR1_Mam seed (DF000000110.4) cut to positions 1464-2204 of its 2204, the 3' third, with its `#=GC RF` line:
```bash
nextflow run RRE.nf \
	--Genome ./HumanGenome.fa \
	--alnFile ./examples/AncientExtension/MamCR1.Truncated.stk \
	--workflow RRE \
	--AncientMode \
	--SampleSeqs 150 \
	--extension 90 \
	--outDir ./Results \
```
3) Using a turtle genome (*Emys orbicularis*; not included in this repository) to extend an ancient DNA transposon (OldhAT1) from a short seed. The seed is the Dfam OldhAT1 seed (DF000001275.2) cut to positions 2000-2399 of its 2842, with its `#=GC RF` line:
```bash
nextflow run RRE.nf \
	--Genome ./Emys_orbicularis.genome.fa \
	--alnFile ./examples/AncientExtension/OldhAT1.Truncated.stk \
	--workflow RRE \
	--AncientMode \
	--SampleSeqs 200 \
	--extension 90 \
	--maxRounds 80 \
	--outDir ./Results \
```

Extending ancient repeats is a challenging task and outputs should always be manually inspected. We recommend monitoring the results of each round of extension carefully, as highly decayed families might produce incorrect outputs (e.g. inclusion of other families, truncated extension, etc.). To do so, check the `Results/WorkDir/REPEAT_ID/Left/` and `Right/` directories to examine each round individually, `Merge/` for their merge, and `FinalModel/` and `RefinedModel/` for the final models. 


## Directory Structure
All files related to the run will be contained in the directory specified in the `--outDir` parameter. The structure is as follows:

<details>
<summary>For RRE</summary>

```
.
`-- Results
    `-- WorkDir
        |-- RepeatID1
        |   |-- Central - Contains the results of the first round of extensions (Module 2)
        |   |   |-- Central.FINISH.CHECK
        |   |   |-- Family_00
        |   |   |   |-- Central.GOOD.CHECK (Check to not repeat this step in case the run fails)
        |   |   |   |-- Final/
        |   |   |   |   |-- CentralPack.tar.gz 
        |   |   |   |   |-- FinalConsensi.aln.fa - Contains the alignment of the extended model 
        |   |   |   |   |-- FinalConsensi.consensus.fa - Contains the consensus sequence of the extended model
        |   |   |   |   |-- FinalConsensi.SidesCheck.Coords - Coordinates of the extended section of the repeat, the first line containes the coordinates of the 3' end, and the second the 5' end
        |   |   |   |   |-- Final.Consensus.LeftSide.Coord - Coordinates of the extended 3'section of the repeat. 
        |   |   |   |   |-- Final.Consensus.RightSide.Coord - Coordinates of the extended 5'section of the repeat. 
        |   |   |   |   |-- FinalSideCheck.aln.fa - Alignment between the consensus of the new model and the original model.
        |   |   |   |   |-- GoodCHECK - Check to skip if run is repeated.
        |   |   |   |   |-- LeftPackCentral - Directory with necesary files to extend the 3' end. 
        |   |   |   |   |   |-- FinalConsensi.aln.fa
        |   |   |   |   |   |-- FinalConsensi.consensus.fa
        |   |   |   |   |   |-- Final.Consensus.LeftSide.Coord
        |   |   |   |   |   `-- LEFT.GOOD.CHECK - Check to decide if 3' end should be extended.
        |   |   |   |   |-- LeftPack.Central.tar.gz - Compressed directory.
        |   |   |   |   |-- RightPackCentral - Directory with necesary files to extend the 3' end.
        |   |   |   |   |   |-- FinalConsensi.aln.fa
        |   |   |   |   |   |-- FinalConsensi.consensus.fa
        |   |   |   |   |   |-- Final.Consensus.RightSide.Coord
        |   |   |   |   |   `-- RIGHT.GOOD.CHECK - Check to decide if 5' end should be extended.
        |   |   |   |   `-- RightPack.Central.tar.gz - Compressed directory
        |   |   |   |-- Round_00/
        |   |   |   |   |-- 02_CurrentConsensi.Round00.Extended.bed - File containing the coordinates of individual instances.
        |   |   |   |   |-- 07_CurrentConsensi.Round00.Extended.Curated.Consensus.fa - File contanining original consensus.
        |   |   |   |   `-- GoodCHECK - Check to not generate directory again.
        |   |   |   `-- Round_01
        |   |   |       |-- 01_CurrentConsensi.Round01.Extended.bed - File containing the extended coordinates of individual isntances  ordered by bit-score
        |   |   |       |-- 02_CurrentConsensi.Round01.Extended.bed - File containing the instances that are to be used for the generation of the model  (the number is dependent of the --SampleSeqs parameter)
        |   |   |       |-- 03_CurrentConsensi.Round01.Extended.fa - Sequences to be used for the construction of the new repeat model.
        |   |   |       |-- 04_CurrentConsensi.Round01.Extended.aln - Raw alignment from the extended sequences.
        |   |   |       |-- 04_CurrentConsensi.Round01.Extended.Fams.Cluster_0.fa.aln - Alignment corresponding to Cluster 0 after the family splitting step
        |   |   |       |-- 04_CurrentConsensi.Round01.Extended.Fams.Plots.pdf - Plots corresponding to the family splitting
        |   |   |       |-- 04_CurrentConsensi.Round01.Extended.MAFFTlog
        |   |   |       |-- 05_CurrentConsensi.Round01.Extended.Curated.Consensus__Peak0.fa - Consensus of the clean alignment.
        |   |   |       |-- 05_CurrentConsensi.Round01.Extended.Curated.pdf - Plots corresponding the cleaning of the alignment.
        |   |   |       |-- 05_CurrentConsensi.Round01.Extended.Curated__Peak0.aln.fa - Clean alignment
        |   |   |       |-- 06_CurrentConsensi__Peak0.hmm - Model generated from the cleaned alignment
        |   |   |       |-- 06_CurrentConsensi__Peak0.tblout - Insntances found using the cleaned alignment
        |   |   |       |-- 07_CurrentConsensi.Round01.Extended.Curated.aln.fa - A copy of the cleaned alignment of the extended model.
        |   |   |       |-- 07_CurrentConsensi.Round01.Extended.Curated.Consensus.fa - A copy of the consensus sequence of the extended model.
        |   |   |       `-- GoodCHECK
        |   |   |-- .
        |   |   |-- .
        |   |   `-- Family_NN
        |   |-- Left
        |   |   |-- Family_00
        |   |   |   |-- GOOD.FAM.CHECK
        |   |   |   |-- Round_00
        |   |   |   |   |-- 07_CurrentConsensi.Left.Round00.Extended.Curated.aln.fa - Alignment of the extended model generated in Module 2 (Central extension).
        |   |   |   |   |-- 07_CurrentConsensi.Left.Round00.Extended.Curated.Consensus.fa - Consensus of the extended model generated in Module 2 (Central extension).
        |   |   |   |   |-- 08_CurrentConsensi.Left.Round00.Extended.Curated.hmm - HMM of the extended model from Module 2.
        |   |   |   |   |-- 08_CurrentConsensi.Left.Round00.ExtendedSide.Coord - Coordinates of the extended section of the extended model from Module 2. 
        |   |   |   |   `-- GoodCHECK - Check to not generate this directory again.
        |   |   |   |-- Round_01
        |   |   |   |   |-- 00_CurrentConsensi.Left.Round01.hmmout - nhmmer output using the previouys round model
        |   |   |   |   |-- 00_CurrentConsensi.Left.Round01.Raw.bed - Raw coordinates extracted from the nhmmer search
        |   |   |   |   |-- 01_CurrentConsensi.Left.Round01.Extended.bed - Extended coordinates of individual instances.
        |   |   |   |   |-- 02_CurrentConsensi.Left.Round01.Extended.bed - Selected extended coordinates from individual instances.
        |   |   |   |   |-- 03_CurrentConsensi.Left.Round01.Extended.fa - Genomic sequences of individual insntances to be used for repeat extension. 
        |   |   |   |   |-- 04_00_CurrentConsensi.Left.Round01.Extended.Curated.Consensus__Peak0.fa - Consensus sequence generated from cleaned alignment of the selected Family after family splitting step.
        |   |   |   |   |-- 04_00_CurrentConsensi.Left.Round01.Extended.Curated.pdf - Plots corresponding to alignment cleaning of selected Family after family splitting step.
        |   |   |   |   |-- 04_00_CurrentConsensi.Left.Round01.Extended.Curated__Peak0.aln.fa - Cleaned alignment of selected Family after family splitting step.
        |   |   |   |   |-- 04_CurrentConsensi.Left.Round01.Extended.aln - Raw alignment from the genomic sequences of the individual instances. 
        |   |   |   |   |-- 04_CurrentConsensi.Left.Round01.Extended.Fams.Cluster_0.fa.aln - Raw alignment corresponding to Cluster 0 after family splitting step.
        |   |   |   |   |-- 04_CurrentConsensi.Left.Round01.Extended.Fams.Plots.pdf - Plots corresponding to family splitting process.
        |   |   |   |   |-- 05_CurrentConsensi.Left.Round01.Extended.Curated.aln.fa - Cleaned alignment of extended sequences.
        |   |   |   |   |-- 05_CurrentConsensi.Left.Round01.Extended.Curated.Consensus.fa - Consensus sequences generated from the cleaned alignment of extended sequences.
        |   |   |   |   |-- 06_CurrentConsensi.Left.Round01.Extended.aln - Raw alignment after merging the current alignment with previous rounds' alignments.
        |   |   |   |   |-- 06_CurrentConsensi.Left.Round01.Extended.MAFFTlog 
        |   |   |   |   |-- 07_CurrentConsensi.Left.Round01.Extended.Curated.aln.fa - Cleaned merged alignment of this round.
        |   |   |   |   |-- 07_CurrentConsensi.Left.Round01.Extended.Curated.Consensus.fa - Consensus sequence generated from this round cleaned merged alignment. 
        |   |   |   |   |-- 07_CurrentConsensi.Left.Round01.Extended.Curated.pdf - Plots corresponding to the cleaning of the merged alignment.
        |   |   |   |   |-- 08_CurrentConsensi.Left.Round01.Extended.aln - Alignment between the current and previous rounds extended consensus.  
        |   |   |   |   |-- 08_CurrentConsensi.Left.Round01.Extended.Curated.hmm - HMM profile generated from the merged alignment. 
        |   |   |   |   `-- 08_CurrentConsensi.Left.Round01.ExtendedSide.Coord - Coordinates corresponding to the extended section of this round's extended model.
        |   |   |   |-- .
        |   |   |   |-- .
        |   |   |   `-- Round_NN
        |   |   |-- .
        |   |   |-- .
        |   |   |-- Family_NN
        |   |   |-- LEFT.DONE.CHECK
        |   |   `-- Staging
        |   |-- Merge
        |   |   |-- Family_00
        |   |   |   |-- FinalConsensi.aln.fa -  Merged alignment of the last round of extension.
        |   |   |   |-- FinalConsensi.aln.stk - Merged alignment of the last round of extension in stockholm format.
        |   |   |   |-- FinalConsensi.consensus.fa - Consensus generated from the alignment of the last round of extension.
        |   |   |   `-- GoodCHECK - Check not to do this step again
        |   |   `-- MERGE.GOOD.CHECK
        |   |-- Polishing
        |   |   |-- CHECKPolishing
        |   |   |-- Family_00
        |   |   |   |-- 01_ConsensusModel.hmm - HMM profile generated from the last round of extension.
        |   |   |   |-- 02_ConsensusHits.out - Results of the nhmmer search using the HMM profile from the last last round of extension.
        |   |   |   |-- 03_ConsensusHits.bed - Coordinates of individual instances.
        |   |   |   |-- 04_ConsensusHits.NoOverlaps.bed - Merged coordinates from individual instances.
        |   |   |   |-- 05_SequenceCoverage_CoveragePlot.pdf - Plots corresponding to instance selection.
        |   |   |   |-- 05_SequenceCoverage.CutCoverage.txt - Value to cut coverage at.
        |   |   |   |-- 05_SequenceCoverage.fa - Genomic sequences of the instances that will be used for the polished consensus. 
        |   |   |   |-- 05_SequenceCoverage.IndivHits.bed - 
        |   |   |   |-- 05_SequenceCoverage.Window.bed
        |   |   |   |-- 06_Polishing.Coverage.MAFFTlog
        |   |   |   |-- 06_SequenceCoverage.aln
        |   |   |   |-- 07_Polished.Curated.aln.fa
        |   |   |   |-- 07_Polished.Curated.bed
        |   |   |   |-- 07_Polished.Curated.Consensus.fa
        |   |   |   |-- 99_CoverageWarning
        |   |   |   `-- CHECKFamPolished
        |   |   `-- Staging
        |   `-- Right
        |       |-- Family_00
        |       |   |-- GOOD.FAM.CHECK
        |       |   |-- Round_00
        |       |   |-- Round_01
        |       |   |-- .
        |       |   |-- .
        |       |   `-- Round_NN
        |       |-- .
        |       |-- .
        |       |-- Family_NN
        |       |-- RIGHT.DONE.CHECK
        |       `-- Staging
        |-- .
        |-- .
        `-- RepeatIDN
```
</details>

<details>
<summary>For HEEA</summary>

```
.
`-- Results
    `-- WorkDir
        |-- RepeatID1
        |   `-- HEEA
        |       |-- HEEA.GOOD.CHECK - Check file to not re-do the extension on this repeat model. 
        |       |-- Final
        |       |   |-- Brute.tar.gz - Compressed directory with final files
        |       |   |-- FinalConsensi.aln.fa - Alignment of the last round of extension.
        |       |   |-- FinalConsensi.consensus.fa - Consensus generated from the alignment of the last round of extension
        |       |   `-- GoodCHECK - Check file to not generate this directory again.
        |       |-- Round_00
        |       |   |-- 02_CurrentConsensi.Round00.Extended.bed - Coordinates from the individual instances found in the nhmmer search.
        |       |   |-- 07_CurrentConsensi.Round00.Extended.Curated.Consensus.fa - Original consensus sequence of the repeat model. 
        |       |   `-- GoodCHECK - Check file to not generate this directory again.
        |       |-- Round_01
        |       |   |-- 01_CurrentConsensi.Round01.Extended.bed - Extended coordinates of all individual instances.
        |       |   |-- 02_CurrentConsensi.Round01.Extended.bed - Extended coordinates of individual instances that will be used for generating the repeat model.
        |       |   |-- 03_CurrentConsensi.Round01.Extended.fa - Genomic sequences of the individual instaqnces that will be used for generating the repeat model.
        |       |   |-- 04_CurrentConsensi.Round01.Extended.aln - Multiple sequence alignment of the genomic sequences.
        |       |   |-- 04_CurrentConsensi.Round01.Extended.MAFFTlog
        |       |   |-- 05_CurrentConsensi.Round01.Extended.Curated.Consensus__Peak0.fa - Consensus generated from the cleaned MSA.
        |       |   |-- 05_CurrentConsensi.Round01.Extended.Curated.pdf - Plots corresponding to MSA cleaning.
        |       |   |-- 05_CurrentConsensi.Round01.Extended.Curated__Peak0.aln.fa - Cleaned MSA.
        |       |   |-- 07_CurrentConsensi.Round01.Extended.Curated.aln.fa - A copy of the cleaned MSA.
        |       |   |-- 07_CurrentConsensi.Round01.Extended.Curated.Consensus.fa -  A copy of the consensus generated from the cleaned MSA.
        |       |   |-- 08_CurrentConsensi.Round01.Consensi.aln.fa - Alignment between the current and previous consensus sequence.
        |       |   |-- 08_CurrentConsensi.Round01.Consensi.coord.bed - Coordinates corresponding to the regions that have been extended in this round. The first line corresponds to the 3' end, and the second line to the 5' end.
        |       |   `-- GoodCHECK - Check file to not generate this directory again.
        |       |-- .
        |       |-- .
        |       |-- Round_NN
        |       `-- Staging
        |-- .
        |-- .
        `-- RepeatIDN
```
</details>

## Outputs
- `Results/WorkDir/` — per-repeat working directories containing intermediate HMMER hits, alignments, curated consensi, and logs.
- `Results/MergingLibrary` — final polished consensus sequences and checks from the Polishing and CD-HIT steps. Results are provided in `.stk` and `.fa` formats

## Notes & tips
- If you already have HMMER search results, provide `--hmmResults` to skip the genome search of the seeds (`searchSeeds`). This saves time in case you have already ran RRE before. A raw `nhmmer --tblout` works too.
- If extending a custom repeat library, make sure the names in the `.fasta` and `.stk` files match. The ID in the `.stk` file is contained in the `#=GF ID` field. In the fasta file, make sure the ID is followed by a `#` character, otherwise the pipeline won't work (**IMPORTANT**)
- If extending a model from DFAM (or other libraries that may contain very gappy alignments), we recommend running nhmmer using the HMM model provided by DFAM separately, and providing the results to RRE using the `--hmmResults` flag.
- Modify the provided nextflow.config file to take advantage of your HPC environment. We provide some values for memory, CPUs, and walltime, but this can be modified according to the available resources. While we use `slurm` as template, other workflow managers such as `pbs` and `sge` are compatible with Nextflow.
- Adjust to a higher `--extension` value to do less rounds, but increasing it might lead to chimeric families (e.g. inclussion of Alu families in other repeat families)
- RRE was built with "resumability" in mind. In case Nextflow is unable to resume a run through the `-resume` flag, as longs as the `--outDir` remains the same RRE will not overwrite any of the already generated results and will resume at the latest checkpoint.
- RRE is agnostic to the input genome. We observed long runtimes when segmental duplications are present. Usage of tools like [BISER](https://github.com/0xTCG/biser) can help detect this duplications to hard-mask them before starting a run.
- We like to use [AliView](https://ormbunkar.se/aliview/) to visualize our MSAs.
  
## Citation
Recursive Repeat Extender (RRE): A recursive approach to automatically extend repeat element models
Francisco Falcon, Elly M. Tanaka, Diego Rodriguez-Terrones
bioRxiv 2026.04.14.718546; doi: https://doi.org/10.64898/2026.04.14.718546
