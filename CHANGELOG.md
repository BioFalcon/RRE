# Changelog

## AncientModeOptimization (unreleased)

Branched from `dev_mafft_profile` (42e0993). Every change below affects only the
`--AncientMode` extension unless stated otherwise; the normal RRE and HEEA workflows
are unchanged. New command line options are listed in the README under
"AncientMode options".

### Starting model
- **The seed alignment is the only input in AncientMode; `--consensus` is ignored.** A new
  first step (`SeedPrep`, `utils/SeedPrep.py`) reads each family's ID (`#=GF ID`), class
  (`#=GF TP`, `Unknown` if absent) and match columns, and derives the consensus from the model
  built on those columns (`hmmbuild --hand`, `hmmemit -c`), so it always matches the starting
  model position by position.
- **Match columns must be defined.** Each family needs a `#=GC RF` line; without one the run
  stops with an error unless `--rfAll` (every column with a residue) or `--rfFromOccupancy`
  (columns where at least `--rfMinOcc` of the spanning sequences have a base) is given. Either
  option replaces the RF line of every family.
- **Every AncientMode model is built with `--hand`**, including the first genome search, which
  used `--symfrac 0.3`. The starting model is built from the family's block of the prepared
  seed, so a seed file with several families also works.
- **The seed is the starting model; there is no central round.** The HMM is built from
  the seed's own match columns (`#=GC RF`, as Dfam does) and both sides extend from it,
  so every seed position stays a consensus position of the final model. This works for a
  short seed fragment and for a full model taken from another genome. The central round
  (rebuilding the model from a MAFFT alignment of the seed's copies plus flanks) kept only
  a short core for long, old repeats and could give up a side; it is removed from
  AncientMode. Both sides always extend, and a side that finds no supported extension
  stops by itself.
- **The seed Stockholm file needs a `#=GC RF` line** marking match columns with
  uppercase `X` (Dfam seeds have one). `DfamTruncationScript.sh <in.stk> <start> <end>`
  cuts a Dfam seed to a region of its consensus and writes a matching
  `.stk` and consensus `.fa`.

### Model building
- **All models are built with `hmmbuild --hand`** from match columns set by column
  occupancy (`utils/HandRF.py`, `--rfMinOcc`), instead of `--symfrac`, so HMM match
  states, consensus positions and search coordinates agree.
- **Dfam settings for every build:** `--maxinsertlen 10`, exponential entropy
  weighting (`--eentexp`, HMMER's default target of 0.62 bits/position) and HMMER's
  default sequence weights instead of `--wnone`.
- **Near-identical copies are collapsed** (segmental duplications, or one locus sampled
  twice) with cd-hit-est in the central and every recursive round
  (`utils/CollapseNearIdentical.sh`, `--maxIdentity`). With `auto`, the threshold is
  halfway between the copies' median pairwise identity and 1, within 0.80–0.98.

### Extension rounds
- **Support-based judgement of each round.** The unconserved edge of an extension
  (random flank) is trimmed by windowed conservation (`--minConservation`,
  `--supportWindow`). A round counts only if enough supported bases are added, each
  edge column backed by at least `--minCopies` copies; hits below `--minBits` are not used.
- **Retry ladder.** A failed round restarts from the last good model with a wider flank,
  more copies and a lower bit score; a side stops after `--maxRetries` failures in a
  row. Failed attempts are kept as `Failed_RoundNN_RetryN` for inspection.
- **Genome-anchored stop rule** (`utils/AnchoredSupport.py`). Each round searches the
  genome with its new bases joined to the model's outer `--anchorLength` bases. Of the
  copies spanning the `--anchorSpan` anchor bases next to the new bases, at least
  `--anchorMinRatio` of them and `--anchorMinCopies` must continue colinearly into the
  new bases (in genomes with fewer than 10 anchored copies, half of them and at least 2).
  A partly supported round keeps only its supported bases (`utils/TrimEdge.py`); the
  side stops at the second such round in a row.
- **Jump guard.** When the anchored copies rise above `--anchorMaxJump` times the
  lower count of the previous two rounds, the edge has moved into a more abundant
  neighbouring repeat: the round is discarded and the side stops. The first round of a
  side is not a baseline: its anchor is the seed's edge, which may not match the genomic
  copies (CR1_Mam's last ~24 bases), so it can count too few anchored copies and make the
  next rounds look like a jump.
- **Alignment cleaning is tunable.** `MSACuration.py` scores columns as
  `(1 - entropy)^a * (1 - gap fraction)^g` with a capped threshold; `a`, `g` and the cap
  are now options (`--identityExp`, `--gapExp`, `--MaxThresh`) and pipeline parameters
  for the AncientMode rounds (`--curationIdentityExp`, `--curationGapExp`,
  `--curationMaxThresh`). AncientMode now defaults to 1.4 and 0.3 (was 2 and 0.5);
  other modes keep 2 and 0.5.
- **The minimum coverage of the alignment cleaning is an option** (`--curationMinCoverage`,
  default 0.3, the fixed value before): columns with a base in fewer than this fraction of
  the copies are removed (at least 2 copies).
- **The gap filter of the alignment cleaning runs first.** `MSACuration.py` removes the
  columns with bases in fewer than `MinCoverage` copies before it scores the columns, so the
  column-score density, its valley and the threshold come from the columns that can be kept.
  Before, columns with one or two bases scored high (zero entropy) and formed a peak above
  the noise. This applies wherever `MSACuration.py` is used.
- **Report of the alignment cleaning.** `MSACuration.py --stats <file.json>` writes the
  column scores of the raw alignment, their density, its peaks, the valley after the first
  peak, the cap and the threshold used. Each AncientMode round writes
  `05_CurrentConsensi.<Side>.RoundNN.Curation.json`, and a new step (`RRE_CurationReport`,
  `utils/CurationReport.py`) collects them into `Results/WorkDir/<Repeat>/Report/`:
  `<Repeat>.CurationReport.pdf`: the threshold per round on both sides; the final model
  from the alignment of its copies (consensus columns, each copy counted only within its own
  span, since most copies are fragments): depth, agreement with the consensus base,
  deletions and call margin along the model, and where copies start and end; the same
  metrics with copy divergence and length for the merged alignment and each refinement
  iteration, overlaid; then the score distribution of every round and failed attempt, with
  the valley, cap and threshold used. Tables: `<Repeat>.CurationRounds.tsv` (one row per
  attempt), `<Repeat>.RefinementColumns.tsv` (one row per iteration) and
  `<Repeat>.FinalModelColumns.tsv` (one row per model position). The step runs after the
  refinement. Rounds run before this change have no scores and are left
  out of the round pages.

### Merged model
- **Rounds are stitched, not re-aligned** (`utils/StitchMerge.py`). Re-aligning each
  round to the accumulated alignment could place the new block at the wrong end and
  duplicate part of the element. Each round's consensus is now aligned to the edge of
  the merged consensus and its match columns placed along that alignment.
- **Genome-wide refinement of the final model** (`utils/RefineModel.sh`,
  `--refineIterations`, default 8). The merged model is searched against the genome,
  the hits aligned back with hmmalign, match columns reset by occupancy and the model
  rebuilt, until the hits grow by < 2% and the consensus changes at < 3% of positions.
  An iteration that loses > 10% of the hits is discarded. Ends with few copies are
  trimmed by coverage, and blocks of a younger, abundant family the extension ran into
  are cut off (`utils/ForeignBlocks.py`).
- **Three folders per repeat**, in `Results/WorkDir/<Repeat>/`:
  - `Merge/`: the merge of the extension rounds only (empty if neither side extended).
  - `FinalModel/`: the model of that merge, or of the seed if neither side extended
    (`SEED_ONLY.txt`): `<Repeat>.hmm`, `.Consensus.fa`, `.stk` (Dfam style, match and
    insert columns), `.aln.fa`, `.RFclean.aln.fa` (consensus columns only) and
    `.Columns.txt`, built from its consensus columns without searching the genome
    (`RefineModel.sh -I 0`). `NOT_REFINED.txt` says why, if there is no refined model.
  - `RefinedModel/`: the final model refined genome-wide, only if the refinement ran and
    succeeded: the same files plus `.support.tsv`, `.iterations.tsv` and the files of
    each iteration in `Iterations/`.
- **The refinement is its own process** (`RRE_Refinement`, `modules/04_OldExt/02_Refinement`),
  with its own resources (label `RRE_Refinement`: 32 GB, then 64 and 128 GB). nhmmer with
  the full-length model against the whole genome needs far more memory than the extension
  rounds (20-26 GB for 3-5 kb models on human and coelacanth). A refinement killed for
  memory or time now fails the step, and Nextflow retries it with more resources without
  repeating the extension; before, the failure was hidden and the run ended without a
  refined model.

### Examples
- `examples/AncientExtension/MamCR1.Truncated.stk` is rebuilt from the Dfam CR1_Mam seed
  (positions 1464-2204) with its `#=GC RF` line, which AncientMode needs; the previous copy
  had lost it.
- New `examples/AncientExtension/OldhAT1.Truncated.stk`: the Dfam OldhAT1 seed cut to
  positions 2000-2399, the short seed used to develop these changes (turtle genome).

### All workflows
- **No LTR filter in the family selection (`HMMSelection`).** Every family with at least
  10 genome hits is extended. The filter removed families whose consensus name contained
  `Type=LTR`, which RepeatModeler2-style names (`#LTR/...`) and AncientMode names
  (`ID#<#=GF TP>`) do not, so in practice it rarely removed anything.
- `--maxRounds` defaults to 50 rounds per side (was 30).
- With `--refineIterations 0`, the `RRE_Refinement` step only copies the merged model and
  requests 1 CPU, 2 GB and 30 min instead of the refinement's 8 CPUs, 32 GB and 8 h.
- New `--hmmerIndex fasta|fm` (default `fasta`): every nhmmer search (family selection,
  extension rounds, anchored support, refinement, polishing) goes straight to the genome
  fasta, or, with `fm`, to the FM-index of the genome (`makehmmerdb`, built in 10 Mb blocks)
  as before. **The default no longer builds or uses the FM-index.**
- `--hmmResults` accepts a raw `nhmmer --tblout` (before, only the cleaned hit table of an
  RRE run worked; a raw tblout selected no family, silently). A new step (`HMMER_Import`)
  cleans it as `HMMER_Run` cleans its own hits, filters by `--hmmEValue`, and keeps only the
  families of the seed alignment. Family selection no longer needs a family's hits to be
  next to each other in the file.

- **A family that extends on neither side still gets a final model**: the seed model (its
  match columns, every one a consensus position), refined as usual; `SEED_ONLY.txt` in
  `FinalModel/` says so. Before, the family had no model, and `NOT_REFINED.txt` wrongly
  said the merged model was used.

### Fixes
- Extension size was overcounted when the previous consensus aligned poorly at the
  edge, so up to ~50 bases per round were stitched in twice (`utils/ExtensionSize.py`).
- The right side's search window was reset in merged-model coordinates while searching
  with the round model, so the right side always stopped at its first stall.
- A missing `-f` in the Merge step's test for the right side.
- The utils directory was resolved from inside the family directory, where it does not
  exist, so collapsing and extension measurement silently did not run.
- After a small but successful extension, the next search window is at least
  `--extension` bases wide.
