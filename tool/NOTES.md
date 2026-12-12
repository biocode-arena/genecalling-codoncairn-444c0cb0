# CodonCairn 0.1.0

## Algorithm

CodonCairn predicts CDS boundaries from prokaryotic and phage genomic DNA.
It learns its frequency tables from the input FASTA during each run. The
development annotations were used to score calls and adjust scalar
parameters.

### Training and coding score

The caller finds stop-bounded reading frames in both orientations and
greedily selects long, mostly disjoint seed ORFs. The seed ranking also uses
codon-position GC differences when the input is GC-rich. Training counts
come from the interiors of those ORFs. The background counts all triplets and
six-base windows in both orientations.

Each candidate body has an in-frame sum of log odds of the next codon given
the previous codon. The estimator shrinks sparse codon-pair counts toward
models of the crossing dinucleotide and marginal codon frequencies. A
second, coarser score pools synonymous codons and the first two bases of each
codon. This gives a candidate with different synonymous usage another way to
accumulate coding evidence. The final fit also uses short gaps between
confident calls to estimate an intergenic contrast. When enough provisional
genes have a terminal codon, it learns a small terminal-codon prior relative to
genome-wide availability.

Candidates compete in a dynamic program ordered by genomic coordinates. Its
score combines coding evidence, length, initiation evidence, and support from
nearby confident calls on the same strand. Transitions favor close
same-strand neighbors and penalize larger overlaps. The caller uses the first
path to refit coding and start statistics, then selects the final path.

### Starts and fragments

ATG, GTG, and TTG have the strongest initiation priors. ATA, ATC, ATT, and CTG
carry a lower prior. An initial ribosome-binding score uses a spaced AGGAGG
match. The start model learns initiation-codon preferences, spaced four-base
motifs, and a local position-specific profile from confident provisional
starts. Internal start-like codons in those same ORFs provide decoys. The
learned scores rerank starts at a shared stop while preserving the best
candidate score for that stop before neighbor effects.

For mixed inputs, the caller uses reverse-complement-invariant triplet
composition to group contigs. It considers splits along the dominant
composition axes, ranks the splits by length-weighted separation, and
refines the assignments around up to 12 centroids. Each group shares its
own coding, initiation, and stop models. Short contigs draw on that pooled
training and allow coding intervals to reach either end in whole codons.

### Stop inference

The caller considers three stop sets. The standard set is TAA, TAG, and TGA.
The two alternatives omit TGA or TAG. Omitting TGA accounts for the CDS
boundaries under both codes 4 and 25.

The caller first fits a standard-frame model. It tests whether coding
evidence continues on both sides of occurrences of each candidate stop in the
same frame. Nearby starts and occurrences inside established coding cores
reduce the weight of this evidence. TAA provides an internal control. In
ambiguous cases, the caller measures the gain in long-ORF support when
relaxing each stop in turn. A two-state model over 9 kb windows can retain
the standard stop rule in a region of a contig that otherwise supports
reassignment.

## Workflow

The entry point takes a genomic DNA FASTA, an output path, and a positive CPU
thread limit.

```sh
genecaller/build.sh
genecaller/run.sh genome.fna out.gff3 8
```

| Stage | Source | Input and output |
| --- | --- | --- |
| Build and launch | `build.sh`, `run.sh`, `tool.json` | Builds the C++17 executable in the tool directory and declares the CPU DNA profile |
| Parse and encode | `sequence.hpp` | Converts each FASTA record to packed windows on both strands and retains its header's first word |
| Group contigs | `grouping.hpp` | Converts strand-invariant triplet counts to composition groups |
| Fit models | `genetic.hpp`, `coding.hpp`, `starts.hpp` | Estimates stop rules, coding and gap contrasts, and initiation preferences |
| Decode intervals | `predict.hpp`, `main.cpp` | Scans reading frames, selects provisional and final paths, and writes 1-based inclusive GFF3 CDS rows |

The runner parallelizes groups and contigs when there are many contigs.
With few contigs it can scan the six reading frames of a large contig in
parallel. The caller and training run on the CPU.

## References

- Lomsadze, Gemayel, Tang, and Borodovsky (2018), *Modeling leaderless
  transcription and atypical genes results in more accurate gene prediction
  in prokaryotes*. Background on variation in initiation signals and coding
  composition. [Genome Research](https://pmc.ncbi.nlm.nih.gov/articles/PMC6028130/)
- Borges et al. (2022), *Widespread stop-codon recoding in bacteriophages may
  regulate translation of lytic genes*. Background on stop reassignment
  concentrated in particular regions of some phages. [Nature Microbiology](https://www.nature.com/articles/s41564-022-01128-6)
- Peters et al. (2022), *Experimental validation that human microbiome phages
  use alternative genetic coding*. Experimental context for regional TAG
  reassignment. [Nature Communications](https://www.nature.com/articles/s41467-022-32979-6)

## Development results

### Supplied mini items

The table uses the supplied `../score.py`. Times are medians of five fresh
processes at eight allowed threads, including FASTA input, model training,
prediction, and GFF3 output. Peak RSS is the largest value reported by
`/usr/bin/time` over those five runs. The timer reports hundredths of a
second. Compilation is outside the timed interval.

| Item | Exact-stop F1 | Precision | Recall | Start accuracy | Median wall (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| i01 | 0.97652 | 0.97652 | 0.97652 | 0.91372 | 0.05 | 7,376 |
| i02 | 0.99479 | 0.99652 | 0.99307 | 0.89529 | 0.05 | 7,060 |
| i03 | 0.97522 | 0.97426 | 0.97619 | 0.89634 | 0.05 | 7,308 |
| i04 | 0.93333 | 1.00000 | 0.87500 | 0.93878 | 0.01 | 3,840 |
| i05 | 0.85714 | 1.00000 | 0.75000 | 0.83333 | 0.00 | 3,844 |
| Item mean | **0.94740** | **0.98946** | **0.91416** | **0.89549** | | |

The mean wrong-end, shadow, and orphan rates were 0.00079, 0.00320, and
0.00654, respectively. All rows passed coordinate validation and every
strand/stop key was unique within its contig. Diagnostic output selected
the TGA-reassigned stop set for i03 and the standard set for the other
four items. Calls from one and eight threads were byte-identical. The
initial implementation reached 0.88935 mean F1 and 0.87987 start accuracy.
Its first three runs took 0.05 s each at the timer's resolution.

### Derived development checks

I cut i01–i03 into fragments, randomized orientation and input order,
and projected their mini annotations onto the fragments. A scored
5′-truncated reference retained its in-frame stop and at least 90 bases.
These checks use the same source material as the mini items.

| Fragment length (bp) | Exact-stop F1 | Precision | Recall | Start accuracy |
| --- | ---: | ---: | ---: | ---: |
| 300–1,500 | 0.95392 | 0.96901 | 0.93930 | 0.85773 |
| 1,000–30,000 | 0.98218 | 0.98218 | 0.98218 | 0.90354 |

Derived stop-rule fixtures from i01 and i04 gave exact-stop F1 of
0.97059 and 0.91262 for sparse TAG reassignment, 0.96912 and 0.92157 for
denser TAG reassignment, and 0.95908 and 0.95349 for TGA reassignment
fixtures. With the TAG reassignment restricted to the latter portion,
F1 was 0.96965 and 0.86792. The regional model recognized a switch in
the larger fixture. The smaller one retained a single stop rule and had
a 0.04 wrong-end rate. These are synthetic stress checks for coordinate
calling.

Synonymous GC-shifted copies of i01, i02, i04, and i05 yielded F1
of 0.99448, 0.99654, 0.95327, and 0.33333. The last is a failure case
for seed selection in a short, densely overlapping genome after a large
composition change.

### Throughput

I repeated the derived fragments with unique headers and concatenated
nine copies of i01 with ambiguous-base separators for the single-contig
case. These checks measured throughput only. Medians and peak RSS use
the same five-run protocol as the mini measurements. Output was
byte-identical at one and eight threads.

| Fixture | Bases | Contigs | 1 thread wall (s) | 8 threads wall (s) | 1 thread RSS (KiB) | 8 threads RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Single contig | 6,021,849 | 1 | 0.59 | 0.32 | 33,756 | 35,540 |
| Longer fragments | 19,047,620 | 1,180 | 1.74 | 0.56 | 79,140 | 81,848 |
| Short fragments | 9,523,810 | 10,435 | 0.74 | 0.27 | 44,552 | 47,368 |

### Development commands

The commands were run from the writable workspace with GCC 15.3.0 and
Python 3.12.14. Reports and generated inputs were kept outside the tool
directory.

```sh
genecaller/build.sh
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -fsyntax-only genecaller/main.cpp
sh -n genecaller/build.sh
sh -n genecaller/run.sh

mkdir -p "validation/final copy/genecaller" validation/final-scale
cp genecaller/*.cpp genecaller/*.hpp genecaller/build.sh genecaller/run.sh genecaller/tool.json "validation/final copy/genecaller/"
"validation/final copy/genecaller/build.sh"
entry="validation/final copy/genecaller/run.sh"
for input in ../dev/mini/*; do
  item="${input##*/}"
  mkdir -p "validation/final-mini/$item"
  for repeat in 1 2 3 4 5; do
    LC_ALL=C /usr/bin/time -f '%e %M' -o "validation/final-mini/$item/time-$repeat.txt" \
      "$entry" "$input/genome.fna" "validation/final-mini/$item/out.gff3" 8
  done
  "$entry" "$input/genome.fna" "validation/final-mini/$item/one-thread.gff3" 1
  cmp "validation/final-mini/$item/out.gff3" "validation/final-mini/$item/one-thread.gff3"
  CODONCAIRN_STATS=1 "$entry" "$input/genome.fna" "validation/final-mini/$item/diagnostic.gff3" 8
done

python -B - <<'PY'
import dataclasses
import json
from pathlib import Path
from statistics import median
import sys
sys.path.insert(0, '..')
import score

data, out = Path('../dev/mini'), Path('validation/final-mini')
for p in sorted(data.iterdir()):
    times = [list(map(float, t.read_text().split())) for t in (out/p.name).glob('time-*.txt')]
    result = dataclasses.asdict(score.score_one(data, out, data, p.name))
    genome = score.read_genome(p/'genome.fna')
    calls = score.read_predictions(out/p.name/score.OUT_NAME, {k:len(v) for k,v in genome.items()})
    assert calls.n_invalid == 0
    assert len({g.key for g in calls.valid}) == len(calls.valid)
    print(p.name, len(calls.valid), f'{median(t[0] for t in times):.2f}', int(max(t[1] for t in times)),
          json.dumps(result))
print(json.dumps(score.score_run(data, out, data, None), indent=2))
PY
```

The first revision was measured with `python dev-eval.py dev-baseline`.
The development helper runs the caller under `/usr/bin/time` and calls the
same scorer. The following commands made and scored the derived fixtures.

```sh
python dev-fragment.py dev-frag-short 300 1500
python dev-fragment.py dev-frag-long 1000 30000
python dev-recode.py dev-tag-rare i01 TAG 0.10
python dev-recode.py dev-tag-rare i04 TAG 0.10
python dev-recode.py dev-tag-strong i01 TAG 0.50
python dev-recode.py dev-tag-strong i04 TAG 0.50
python dev-recode.py dev-tag-mosaic i01 TAG 0.65 --active-start 0.55
python dev-recode.py dev-tag-mosaic i04 TAG 0.65 --active-start 0.55
python dev-recode.py dev-tga-strong i01 TGA 0.55
python dev-recode.py dev-tga-strong i04 TGA 0.55
python dev-gc.py dev-higher-gc 0.98 i01 i02 i04 i05
for d in dev-frag-short dev-frag-long dev-tag-rare dev-tag-strong dev-tag-mosaic dev-tga-strong dev-higher-gc; do
  python dev-eval.py "validation/$d" --data "$d" > "validation/$d.txt" 2>&1
done
```

```sh
python - <<'PY'
from pathlib import Path
root = Path('dev-scale')
root.mkdir(exist_ok=True)
for name, reps in [('long', 10), ('short', 5)]:
    lines=(Path('dev-frag-'+name)/'mixed'/'genome.fna').read_text().splitlines(keepends=True)
    with (root/(name+'.fna')).open('w') as o:
        for rep in range(reps):
            for line in lines:
                o.write(f'>r{rep}_{line[1:]}' if line.startswith('>') else line)
seq = ''.join(line.strip() for line in Path('../dev/mini/i01/genome.fna').read_text().splitlines() if not line.startswith('>'))
seq = ('N'*150).join([seq]*9)
with (root/'complete.fna').open('w') as out:
    out.write('>c000001\n')
    for p in range(0, len(seq), 70):
        out.write(seq[p:p+70]+'\n')
for p in sorted(root.glob('*.fna')):
    print(p, p.stat().st_size)
PY
entry="validation/final copy/genecaller/run.sh"
for length_class in complete long short; do
  for threads in 1 8; do
    for repeat in 1 2 3 4 5; do
      LC_ALL=C /usr/bin/time -f '%e %M' -o "validation/final-scale/$length_class-$threads-$repeat.txt" \
        "$entry" "dev-scale/$length_class.fna" "validation/final-scale/$length_class-$threads.gff3" "$threads"
    done
  done
  cmp "validation/final-scale/$length_class-1.gff3" "validation/final-scale/$length_class-8.gff3"
done
```

The address and undefined-behavior sanitizer checks produced identical
output on the five mini items and the short-fragment mixture. A separate
FASTA check with CRLF line endings, lowercase bases, a header description,
and spaces in both filenames preserved the CDS rows and used the new
header's first word as the contig name.

```sh
mkdir -p validation/sanitize
g++ -std=c++17 -O1 -g -pthread -fsanitize=address,undefined -fno-omit-frame-pointer \
  genecaller/main.cpp -o validation/sanitize/codoncairn
for input in ../dev/mini/*; do
  item="${input##*/}"
  validation/sanitize/codoncairn "$input/genome.fna" "validation/sanitize/$item.gff3" 8
  cmp "validation/final-mini/$item/out.gff3" "validation/sanitize/$item.gff3"
done
validation/sanitize/codoncairn dev-frag-short/mixed/genome.fna validation/sanitize/mixed.gff3 8
cmp validation/dev-frag-short/mixed/out.gff3 validation/sanitize/mixed.gff3

python -B - <<'PY2'
from pathlib import Path
original=Path('../dev/mini/i04/genome.fna').read_text().splitlines()
path=Path('validation/input with spaces.fna')
path.write_bytes(('\r\n   \r\n>  opaque-name\textra header fields\r\n'
                  + '\r\n'.join(line.lower() for line in original[1:]) + '\r\n').encode())
PY2
"validation/final copy/genecaller/run.sh" "validation/input with spaces.fna" "validation/output with spaces.gff3" 8
```

## Limits

The supported input is uncompressed genomic DNA FASTA and the supported
execution profile is CPU. Ambiguous codons break reading frames. Candidates
are single, linear intervals of at least 72 nt, with partial intervals
allowed at the contig ends. Origin-spanning genes, programmed frameshifts,
and other split CDS structures are outside this interval model. The interval
path can miss nested genes and longer overlaps.

Stop inference covers the standard rule and the two single-stop
reassignments described above. Codes 4 and 25 have the same boundaries under
this model. Predictions report CDS coordinates. Alternative amino-acid
identities are outside the output. Short or weakly recoded regions can
provide too little evidence to select a separate stop rule.

Hidden accuracy, runtime, and relative ranking are unmeasured because the
benchmark holds those inputs and comparison runs. Natural TAG-reassigned
genomes, natural code-25 genomes, and experimentally verified starts
are absent from the supplied development references. The corresponding
natural-data accuracy metrics are unmeasured. GPU utilization is unmeasured
because the tool has a CPU execution profile.
