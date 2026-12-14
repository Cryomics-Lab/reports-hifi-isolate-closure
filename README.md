# HiFi isolate closure: an agent-free closer, scored against finished genomes

Code and score tables for a benchmark of `autoclose.py`, a closer that takes an assembly graph and the reads,
tests each join the graph leaves open against all the reads, and writes circles. No language model is
involved in a run.

Status: measured, not independently reproduced.

## Data

50 public bacterial isolates, each with PacBio HiFi reads, Illumina reads and a finished genome at NCBI.
The finished genome is used only for scoring. `data/closure_scores.tsv` lists the sample, GenBank assembly
accession and species for each one.

## Method

1. Flye assembles the HiFi reads. Its assembly graph is the closer's input.
2. `code/autoclose.py` finds the unique segments in the graph and lists every way out of each segment end.
   `code/compare_paths.py` then tests each candidate join against all reads, long and short.
   - A replicon is `closed` when every join on it is supported by reads.
   - It is `candidate` when any join rests on the graph alone.
   - Chains that do not come back to their start are written as `open`.
3. `code/score_closure.py` matches each reference sequence of at least 1 kb to the replicon that covers most
   of it (minimap2 `-x asm5`). There are four calls:
   - `closed_correct`: a closed circle meeting three tests. Each sequence covers at least 99.5% of the
     other, and the circle's length is within 0.5% of the reference's.
   - `closed_wrong`: a closed circle that fails any of those tests.
   - `candidate_ok`: a candidate circle that passes them.
   - `open`: anything else.

   Base identity is reported in its own column and is not part of the call.

The length test was added after the first scoring. Coverage alone cannot see duplicated sequence or a
plasmid doubled into one circle. The column `call_coverage_only` keeps the earlier call. It is `NA` for
isolates that had no reference before the length test was added.

## Results

| | closed_correct | candidate_ok | open | closed_wrong |
|---|---|---|---|---|
| Chromosomes (largest reference sequence per isolate, n = 50) | 36 | 4 | 8 | 2 |
| All reference sequences (n = 119) | 85 | 6 | 21 | 7 |

The two wrong chromosomes are both longer than the reference: SAMN38562714 by 42.6 kb and SAMN45230899 by
30.3 kb. In both, every extra base matches reference sequence. The circle and the reference therefore
disagree on how many copies of a repeat there are, and either one could be wrong.

The length test changed three calls:
- one chromosome from correct to wrong;
- one plasmid that was a doubled circle, from correct to wrong;
- one doubled plasmid from candidate to open.

## Limits

- No comparison against Flye alone is included for all 50 isolates. The first 34 isolates were compared
  with an earlier closer version and the coverage-only scorer:
  - Flye alone closed 27 of 34 chromosomes correctly.
  - The closer on Flye's graph closed 26, and left 2 as candidates.
  - The closer kept fewer plasmids (16 vs 21 of 32 in one batch).

  So no gain over Flye is shown.
- Isolates were chosen because a finished genome exists. They may be easier than typical isolates.
- A single circle per replicon is scored. Base-level accuracy is reported but not judged.

## Files

- `code/autoclose.py`: the closer.
- `code/compare_paths.py`: tests competing paths for each join against the reads.
- `code/gfa_summary.py`: summarises a GFA graph.
- `code/score_closure.py`: the scorer.
- `data/closure_scores.tsv`: one row per reference sequence (scored with the current scorer).
- `scores/v4_scores.tar.gz`: the raw per-isolate score, replicon and timing files.
