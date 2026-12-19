# FrameLoom 1.0.0

## Algorithm

FrameLoom finds continuous protein-coding intervals in genomic DNA. It estimates sequence statistics from the current FASTA. The same fixed scoring rules apply across inputs. There are no model files or genome identifiers in the algorithm.

### Reading frames and stops

The input is represented in forward and reverse complement orientations. Runs of at least nine unknown bases separate segments with independent open frames. Coordinates retain the original segment offsets. Similar contigs share statistics. For a heterogeneous collection, the caller can split the contigs by GC fraction up to three times. Each side must have at least 60,000 known bases. The difference in mean GC fraction must reach 0.10 and the between-group variance must exceed 0.0016. The split maximizing this variance wins, with ties resolved in sorted order.

The default stop set is TAA, TAG and TGA. For each of three possible stop sets, the caller sums the bases beyond 750 in stop-delimited open frames ending at an observed stop. It can remove TGA or TAG when one such change produces a large, distinct increase in this sum and the standard-code total is small. This identifies stop behavior only.

A backward pass in each frame enumerates starts with their next stop. The initial path uses ATG, GTG and TTG. Refinement also considers ATT, ATC, ATA and CTG with low prior probability. A candidate can start at the first complete in-frame codon of a segment without an initiation codon. The minimum span is 75 bases for a closed gene or 42 for a candidate open at either end. Open intervals without a terminal stop can compete for space but are omitted from output.

### Selection and refinement

Seed scores combine length, initiation triplet, a spacer-dependent local match to the purine-rich sequence AAGGAGGTG, and evidence for codon position bias in GC-rich inputs. The motif calculation splits each ungapped alignment into four- and five-base pieces. Tables of local, prefix and suffix scores are computed by enumeration at startup from the match and mismatch rules in the source. They contain no fitted sequences.

A dynamic program processes intervals by increasing right endpoint. Each step can start a path or append to a predecessor, with a score for orientation, intergenic distance and overlap. Small same-strand overlaps of one or four bases receive bonuses. A prefix maximum handles distant predecessors and nearby transitions are examined individually. The main path requires both endpoints to advance. It bounds overlaps by 110 bases and two thirds of the shorter span.

For each refinement, the selected intervals supply codon-pair counts. The conditional probabilities for the three successive bases of a codon use up to three, four and five previous bases. Shorter contexts supply pseudocounts. A clipped log likelihood ratio contrasts coding sequence with a background from the whole input group and the gaps in the path. Candidate starts sharing a stop reuse the same coding sum as the interval extends.

The initiation score uses observed start triplet frequencies, a smoothed base profile from 36 positions before the start through position +20 with the first start base at zero, and enrichment of four-base words from −16 through −5. These statistics compare selected sites with the pool of possible starts. The strength of the motif term depends on its enrichment. Length, start evidence and coding log odds enter a new path selection. Small inputs give less weight to the estimated coding model. Large AT-rich groups get one refinement, groups at or above 58% GC get three, and the rest get two.

On small inputs with strong strand preference, a final pass can add genes in a different overlapping frame. It checks start signal, length relative to stop frequency, proximity to neighboring genes, distance from the previous stop and competition with existing starts and stops. It does not require agreement with the primary frame's codon usage.

## Workflow

The only supported execution profile is CPU with DNA input, declared in `tool.json`. From a fresh copy of this directory, run the following commands with the desired filenames and thread budget.

```sh
./build.sh
./run.sh genome.fna out.gff3 8
```

* `build.sh` builds `main.cpp` as C++17 with threads. It uses the supplied prefix G++ if available and otherwise uses CXX or g++. The executable `frameloom` is written beside the source. `run.sh` will build it if absent.
* `sequence.hpp` parses FASTA identifiers up to the first whitespace, constructs both orientations, counts six-base words, estimates stop behavior and enumerates intervals. `groups.hpp` handles the optional composition split.
* `signals.hpp` and `coding.hpp` estimate initiation and coding scores. `path.hpp` implements the dynamic program and secondary search. `main.cpp` schedules the passes, restores input order and writes nine-column GFF3 CDS records with phase zero, unique IDs, strand and one-based inclusive coordinates including the stop.
* The thread count is an upper bound. Work is divided among strands, frames and contigs with a cap of eight workers and fewer for small inputs. Count reductions are sums of integer-valued counts. Candidate order is fixed by right coordinate, left coordinate and orientation. Strict improvements determine ties in the path scan. The secondary search breaks ties by frame and candidate order. There is no random sampling.
* Inference reads only the query FASTA and writes the requested GFF3. All development helpers, truth, timing records and builds stay outside the source directory.

## References

No external research references or competing implementations were used. The supplied `../TASK.md` and `../score.py` define the file interface and scoring. Fixed heuristic choices were assessed using only the supplied development data. Sequence-specific counts are computed locally on each invocation and discarded afterward.

## Development results

### Final measurements

I used all five items in `../dev/mini/`, each with its supplied `genome.fna` and `truth.tsv`. The item-weighted means from `score.score_run` were **0.969456 exact CDS F1** and **0.994574 stop F1**. Mean exact precision was 0.969469 and mean exact recall was 0.969445. Mean start accuracy on matched complete genes was 0.974658. All five items passed. There were 1,907 emitted features, zero invalid rows and zero duplicate stop keys. The scorer retained 1,869 predictions. The truth column counts distinct scored stop keys, which matters for a shared stop on i04.

|Item|Bases|Emitted|Truth|Scored calls|Exact hits|Stop hits|Exact F1|Stop F1|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|i01|668961|726|724|725|683|714|0.942719|0.985507|
|i02|655725|592|577|575|549|575|0.953125|0.998264|
|i03|580076|521|504|505|480|499|0.951437|0.989098|
|i04|39937|58|56|56|56|56|1.000000|1.000000|
|i05|5386|10|8|8|8|8|1.000000|1.000000|

Times are in milliseconds. Each cell is the median of nine separate end-to-end invocations with the indicated thread request. Wall time includes process startup, FASTA loading, inference and output close. CPU time sums child user and system time across threads. Build, scoring and independent validation were separate. The last column is maximum resident set size in KiB from one additional eight-thread invocation per item.

|Item|Wall 8|CPU 8|Wall 1|CPU 1|RSS 8|
|---|---:|---:|---:|---:|---:|
|i01|20.522|35.507|32.875|31.834|10912|
|i02|19.508|33.871|30.671|29.652|10404|
|i03|20.852|34.091|32.135|31.117|10408|
|i04|6.461|5.629|6.507|5.662|4552|
|i05|4.185|3.321|4.113|3.341|4616|
|Sum of medians|71.529|112.419|106.300|101.606| |

The sums of arithmetic mean wall times were 93.964 ms for eight threads and 106.608 ms for one. One eight-thread i01 invocation took 222.860 ms wall and 35.628 ms CPU. The other eight wall times for that case ranged from 20.181 to 20.892 ms. The outlier is included and its cause is unknown. Repeats and both thread settings produced byte-identical GFF3 for each input.

### Final commands

I ran `timeout 180 bash finalcheck.sh` from work. This workspace-only script performed the following operations, one input at a time, in a new copy. Paths in these commands are relative to work.

```bash
ulimit -v 4194304
cp -R genecaller finalcopy
PATH=/usr/bin:/bin timeout 60 finalcopy/build.sh
for n in 8 1; do
  for path in ../dev/mini/i*; do
    id=${path##*/}
    out=final$n/$id
    mkdir -p "$out"
    timeout 20 /usr/bin/time -f '%M' -o "$out/rss" finalcopy/run.sh "$path/genome.fna" "$out/out.gff3" "$n"
    cmp "tidy/$id/out.gff3" "$out/out.gff3"
  done
  timeout 30 python3 -B validate.py final$n
done
timeout 90 python3 -B duration.py
```

The comparison used the preceding development build's files. `validate.py` checked all nine fields, ID and stop uniqueness, bounds, frame, initiation or edge, a terminal stop and no internal stops with the scorer's inferred stop sets. `duration.py` invoked `finalcopy/run.sh ../dev/mini/ITEM/genome.fna finalN/ITEM/out.gff3 N` via Python subprocess.run with a 20 second timeout and captured streams. It measured elapsed time with perf_counter and CPU deltas with resource.getrusage(RUSAGE_CHILDREN), checked byte equality on every repetition, and used the supplied module for validity and scores. To rescore the eight-thread output directly without those workspace helpers, run the following from work.

```bash
PYTHONPATH=.. python3 -B -c 'import score; print(score.score_run("../dev/mini","final8","../dev/mini",None))'
```

### Development history

I copied the directory to testbuild and built using `bash buildtest.sh` (copies just the source and runs `timeout 60 testbuild/build.sh`). The first smoke command `(ulimit -v 4194304; timeout 10 testbuild/run.sh ../dev/mini/i05/genome.fna smoke.gff3 8)` produced nine valid CDS rows. With `REPS=3 python3 -B bench.py base`, the initial serial length and motif heuristic averaged 0.850050 exact F1 and 0.920609 stop F1. Median wall seconds per item in order were 0.02024, 0.02076, 0.02167, 0.00572 and 0.00414, including process startup. The workspace helper executes `testbuild/run.sh ../dev/mini/ITEM/genome.fna base/ITEM/out.gff3 8` serially with a 20 second timeout and 4 GiB virtual memory limit. It compares repeated outputs, checks nine fields and invalid counts and uses score_one and score_run from the supplied score.py. Only the development workspace contains these helpers. The supplied development inputs are `../dev/mini/i01` through `i05`. I inspected the nucleotide compositions, codons, lengths and adjacent intervals with `OPENBLAS_NUM_THREADS=1 python3 survey.py` in the development workspace. The third item contains internal TGA codons, and the two shortest inputs have extensive overlaps.

### Exploratory measurements

The development checks used the supplied i01 through i05 in order. For each version I rebuilt with `bash buildtest.sh` before the benchmark. The following are exploratory measurements, one run per item per version. The wall column sums the five separate inference times.

|Command|Changes|Mean exact F1|Mean stop F1|Wall seconds|
|---|---|---:|---:|---:|
|`python3 -B bench.py v2`|Codon pair statistics and input-specific initiation priors|0.902776|0.952432|0.19664|
|`python3 -B bench.py context`|Start profile, spacing and length scores|0.923468|0.956748|0.23169|
|`python3 -B bench.py nested`|Secondary search for overlapping frames and motif spacer adjustment|0.963333|0.992554|0.23637|

Diagnostic commands included `OPENBLAS_NUM_THREADS=1 python3 -B diag.py nested` to classify disagreements and `bash trace.sh` to collect intermediate feature scores from a diagnostic build on the same five inputs. I inspected these with development-only scripts including `OPENBLAS_NUM_THREADS=1 python3 -B analyze.py err i04 i05`. An intermediate build failed when a helper was named conditional, conflicting with a standard C++ type. I renamed the helper. A verbose diagnostic sent to head stopped at a closed pipe. That affected only console inspection.

I profiled the stages on i01 with `bash profile.sh` before parallelization. The scoring loops in the two refinements took 16.70 and 16.05 ms. The updated implementation computes the sequence motif once, partitions frame work among CPU threads and limits the local predecessor search. `REPS=5 python3 -B bench.py fast` and `TH=1 REPS=3 python3 -B bench.py fast1` gave sums of median wall times of 0.10044 and 0.17468 s. GFF3 files were identical to each other and to nested via `cmp` for each item.

I varied one global setting at a time with `timeout 90 python3 -B variants.py` using an instrumented copy of this version. For example, without the motif term the mean exact F1 fell to 0.94612. I also checked gap composition, short-CDS penalties and initiation versus extension scores on the larger three items (`timeout 90 python3 -B enhanced.py`) and combinations on all five (`timeout 60 python3 -B joint.py`). With a gap background, adaptive length weight and short-gene penalty, `REPS=3 python3 -B bench.py adapt` gave 0.965916 exact and 0.993436 stop F1, 0.10517 s summed median wall. Changing two refinements to one in the build copy and rebuilding (`REPS=3 python3 -B bench.py once`) gave 0.966174 exact, 0.993251 stop F1 and 0.08600 s. Results include development tuning and are not independent test estimates.

I used `timeout 90 python3 -B short.py` for short-gene and rare-start penalties. With `REPS=3 python3 -B bench.py phase`, I measured 0.967079 exact and 0.993923 stop F1 (0.09024 s summed medians). `REPS=2 python3 -B bench.py boundaries` retained those scores after adding assembly-gap handling. `timeout 90 python3 -B wordtest.py` and `timeout 60 python3 -B wordmix.py` checked the relative contribution of several short sequence windows in instrumented copies. Adding four-base words in the upstream window brought `REPS=3 python3 -B bench.py words` to 0.969456 exact and 0.994574 stop F1 in 0.09010 s summed median wall and 0.16943 s summed median CPU. An equivalent split alignment lookup (`REPS=5 python3 -B bench.py accel`) saved CPU time. The sums were 0.08190 s wall and 0.12853 s CPU, with identical files. `TH=1 REPS=3 python3 -B bench.py accel1` produced the same bytes with 0.11841 s wall and 0.11370 s CPU.

After code cleanup, `REPS=3 python3 -B bench.py tidy` retained the same predictions. I checked the multi-contig example with `python3 -B bench.py grouped i02` and `timeout 80 bash splitcheck.sh`. The latter relaxed the split thresholds in a build copy to exercise partitioning on the supplied contigs. Its exact F1 was 0.95065 versus 0.953125 when pooled. The default did not split this example.

The first portability check tried to raise an inherited 4 GiB address space limit to 8 GiB and failed. I kept the 4 GiB cap for that check. The system compiler at `/usr/bin/g++` could not find the standard algorithm header. The final build prefers the supplied toolchain. `timeout 150 bash portability.sh` then succeeded with a restricted PATH, and a separate checked build also ran on all five inputs without diagnostics. The following commands were used in that test, with outputs compared to tidy using cmp for every item.

```bash
ulimit -v 4194304
cp genecaller/* testbuild/
PATH=/usr/bin:/bin timeout 60 testbuild/build.sh
python3 -B bench.py systemtest
timeout 60 g++ -std=c++17 -pthread -O1 -Wall -Wextra -Wpedantic -Wshadow -Wconversion -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all testbuild/main.cpp -o testbuild/frameloom
python3 -B bench.py checked
```

Other workspace-only diagnostics included `OPENBLAS_NUM_THREADS=1 python3 -B stats.py`, `OPENBLAS_NUM_THREADS=1 python3 -B pwm.py`, `OPENBLAS_NUM_THREADS=1 python3 -B codemass.py`, `OPENBLAS_NUM_THREADS=1 python3 -B composition.py adapt` and `OPENBLAS_NUM_THREADS=1 python3 -B enrich.py` for start alternatives, base profiles, stop-set support, composition and word enrichment. The last packaging check, `timeout 120 bash audit.sh`, copied only genecaller into a fresh directory and invoked run.sh directly on i05 first to check automatic compilation. It checked both shell entry points, metadata, report headings and score rows, file types and sizes, and byte equality on all five inputs. All checks passed.

## Limits

* These are development results on five small items used for tuning. The two smallest have only 56 and 8 scored stops. The largest FASTA has fewer than 0.7 million bases. There was no independent held-out set, so generalization, performance on larger inputs, evaluation hardware and comparative results against other tools were not measured.
* No verified starts file or scored cds5p examples were supplied. Verified-start accuracy and truncated-start recovery are unmeasured. All five FASTAs use only A, C, G and T. Handling of ambiguous sequence and assembly gaps was not exercised. No high-GC item, mixed-code collection or collection requiring the default composition split was available. The supplied examples exercise standard stops and TGA reassignment, leaving TAG reassignment unmeasured.
* FrameLoom assumes continuous microbial CDSs. It does not resolve introns, programmed frameshifts, RNA editing, occasional recoding, pseudogenes or genes spanning a circular origin. One stop set is used per composition group. A weak initiation signal, very short ORF or long overlap can cause a miss. Unusual coding composition can also produce spurious calls. A sequence without a selected stop-bearing interval may have no CDS output.
* The program holds the sequences and candidate lists in memory. Long stop-poor regions can increase memory and time. Coordinates use signed int within a contig. Peak memory for larger collections and a worst-case runtime bound were not measured because only the supplied examples were used. GPU performance is unmeasured because this implementation is CPU only.
