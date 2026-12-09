# RRE to-do

## AncientMode

- [ ] **Handling of match columns and RF tags in the extension rounds.**
  Each round aligns its copies from scratch with MAFFT (no RF line), and `BuildHandHMM`
  (`utils/RecursiveOldExt.sh`) sets the round's match columns with `utils/HandRF.py`:
  occupancy >= `rfMinOcc` (0.5) among the copies spanning a column, and at least 3 bases.
  Only those match columns are stitched into the merge (`utils/StitchMerge.py`), and
  `Merge.Columns.txt` calls a merged column `-` when it falls below 0.5 occupancy in the
  merged rows. Points to work on:
  - the seed's own `#=GC RF` is used only for the seed; rounds do not inherit or align to it;
  - a round's insert columns never reach the merge;
  - a column can be a match column in its round but a non-consensus column after stitching;
  - the rounds do not use the previous model to place the copies (no `hmmalign`), unlike
    the final refinement.
