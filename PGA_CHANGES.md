# PGA changes to shasta2

Branch `pga-325b9ac` is shasta2 [325b9ac](https://github.com/paoloshasta/shasta2/commit/325b9acdd3b0f3a504f8200767afe60a26c4b181)
(2026-11-18) with the changes that the [PGA workflow](https://github.com/shlokanegi/pga_workflow) assembles with.
The changes are still being tested and may change. Each commit is one binary that was built and tested, named
`shasta2_325b9ac_<part>`. The workflow's [CHANGELOG](https://github.com/shlokanegi/pga_workflow/blob/master/CHANGELOG.md)
names the commit each version of the workflow uses.

All the changes are in bubble cleanup and in the pseudo-assembly step (`AssemblyGraph::makePseudo`). They matter
with external anchors from `vg call`, whose names carry vg call's haplotype slot (`@s0` / `@s1`).

| Commit | Part | What it changes | Why |
|---|---|---|---|
| `e7151cd8c` | `bc1kmm` | Bubble cleanup merges two branches only when their lengths differ by at least 1 kb (mismatches allowed) | Merging heterozygous STR bubbles (differences under 1 kb) broke phasing in the chromosome arms; copy-number bubbles in satellite arrays differ by whole repeat units |
| `f85bc96f2` | `psc2` | At the start of the pseudo-assembly step, each superbubble with at most 1 kb inside is replaced by its best simple path (most anchors, then highest minimum coverage) | Pseudo-assembly paths ended at tiny unresolved tangles |
| `d870d1412` | `pbx2` | At the end of the pseudo-assembly step, each remaining superbubble is linked through one path; its other edges stay as separate segments | Pseudo contigs ended at unphased bubbles; no sequence is dropped |
| `6b3aaac75` | `pslog` | Logs every pairing decision of the pseudo-assembly to `PseudoPhasing-opt20.tsv` in the run folder | To see which pairings the reads could not decide; no change to the assembly |
| `99ecafc88` | `pss` | Where the reads do not decide how a segment between two bubbles pairs its haplotypes, vg call's haplotype slots decide | In long homozygous stretches no read spans both bubbles; vg call phases through the panel |
| `77ab74923` | `psst` | The reads decide when they lead by at least one read and the other pairing has at most a fifth as many | The read counts are fractions, so "unanimous" rarely held |
| `c25387df8` | `pssc` | Slot phase is carried through chains of bubbles that hold no slot information themselves | A long homozygous stretch is several such decisions in a row |
| `ff82ed7ac` | `pssd` | A segment between two bubbles at the coverage of one branch (below 0.7 of the two branches' sum) is attached to that haplotype only | Such a segment belongs to one parent; copying it into both haplotypes duplicated it falsely |

The commit messages give the details. The `opt20` in names and log files comes from the chr20 optimisation work
that produced these changes.

## Build

```bash
git clone https://github.com/shlokanegi/shasta2.git && cd shasta2
git checkout <commit>                         # the one the workflow's CHANGELOG names
mkdir ../shasta2-build && cd ../shasta2-build
cmake ../shasta2 -DBUILD_PYTHON_MODULE=OFF && make all -j 16
cp Executable/shasta2 /path/to/shasta2_325b9ac_bc1kmmpsc2pbx2pssd
```

The binaries the workflow has used were built this way with gcc 15.2 on Ubuntu 26.04.

## Rules for this branch

- Commits are only added, never rewritten, so every commit the workflow names stays reachable.
- Moving to a newer shasta2 starts a new branch, `pga-<upstream commit>`.
