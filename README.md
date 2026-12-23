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

## Data
Synthetic, fictional training data from EdVyro.
