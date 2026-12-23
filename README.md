# DNA-Sequence-Toolkit
Reads 12 DNA sequences with Biopython and reports length, GC content and the longest open reading frame on both strands.

## How to run
```
pip install -r requirements.txt
pytest -q
mkdir -p results
python seqtools.py bio-sequences-sample.fasta results/sequence_summary.csv
```

## Results
See sequence_summary.csv

## How the ORF search works
Both strands are read in 3 frames, from ATG to the first stop (TAA, TAG, TGA). The length includes the stop. Positions are 1-based on the forward strand.

## Hand checks
- Reverse complement of ATGC is GCAT.
- ATGGCCTAA translates to MA, then stop.

## Comparison with NCBI ORFfinder
Settings: standard genetic code, ATG start only, minimum length 75 nt. The longest ORF matched for both sequences.

| Sequence | Strand | Start-end (forward strand) | Length (nt) | Protein (aa) |
|---|---|---|---|---|
| SYN_SEQ_02 | - | 175-435 | 261 | 86 |
| SYN_SEQ_11 | + | 3-347 | 345 | 114 |

## Data
Synthetic, fictional training data from EdVyro.

## Optional upgrade
Choose a minimum ORF length and plot GC content:
```
python seqtools.py bio-sequences-sample.fasta filtered.csv --min-orf 300 --plot gc_content.png
```
Sequences with a longest ORF shorter than the minimum have no ORF listed.

![GC content of each sequence](gc_content.png)
