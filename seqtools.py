"""seqtools: basic DNA sequence tools (EdVyro Bioinformatics Task 1).

Run the tests:      pytest -q
Run the report:     python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv

You may use Biopython to READ the FASTA file (Bio.SeqIO). Write gc_content, reverse_complement,
translate and the ORF search yourself, so you understand them. Replace every NotImplementedError.
"""
import csv
import sys

STOPS = {"TAA", "TAG", "TGA"}

# Standard genetic code. Fill the dictionary or build it from the compact table below.
# Bases in order T, C, A, G for the 1st, 2nd and 3rd positions:
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def read_fasta(path):
    """Return a list of (id, sequence) with sequences in upper case."""
    # TODO: use Bio.SeqIO.parse(path, "fasta") or read the file line by line
    from Bio import SeqIO
    return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(path, "fasta")]


def gc_content(seq):
    """Percentage of G and C (0 to 100). Ignore case. Empty sequence -> 0.0."""
    if len(seq) == 0:
        return 0.0
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / len(seq) * 100

def reverse_complement(seq):
    """ATGC -> GCAT."""
    seq = seq.upper()
    friends = str.maketrans("ACGT", "TGCA")
    swapped = seq.translate(friends)
    return swapped[::-1]

def translate(seq, to_stop=False):
    """Translate from the first base, codon by codon. '*' marks a stop.
    Ignore an incomplete codon at the end. If to_stop is True, stop before the first stop codon."""
    seq = seq.upper()
    codons = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
    dictionary = dict(zip(codons, AMINO))
    message = ""
    for i in range(0, len(seq) - 2, 3):
        letter = dictionary[seq[i:i+3]]
        if letter == "*" and to_stop:
            break
        message = message + letter
    return message


def longest_orf(seq):
    """Longest ORF on either strand: ATG ... first in-frame stop (stop included in the length).
    Return a dict: strand ('+' or '-'), start and end (1-based, on the FORWARD strand, start < end),
    length_nt, protein (without the stop). Return None if there is no ORF."""
    seq = seq.upper()
    best = None
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for frame in range(3):
            start = None
            for i in range(frame, len(s) - 2, 3):
                codon = s[i:i+3]
                if start is None and codon == "ATG":
                    start = i
                elif start is not None and codon in STOPS:
                    end = i + 3
                    if best is None or end - start > best["length_nt"]:
                        if strand == "+":
                            first, last = start + 1, end
                        else:
                            first, last = len(s) - end + 1, len(s) - start
                        best = {"strand": strand, "start": first, "end": last,
                                "length_nt": end - start,
                                "protein": translate(s[start:end], to_stop=True)}
                    start = None
    return best


def main(fasta_path, out_csv, min_orf=0, plot=None):
    rows = []
    for seq_id, seq in read_fasta(fasta_path):
        orf = longest_orf(seq)
        if orf and orf["length_nt"] < min_orf:
            orf = None
        rows.append({
            "id": seq_id, "length": len(seq), "gc_percent": round(gc_content(seq), 2),
            "orf_strand": orf["strand"] if orf else "", "orf_start": orf["start"] if orf else "",
            "orf_end": orf["end"] if orf else "", "orf_length_nt": orf["length_nt"] if orf else 0,
            "protein_length_aa": len(orf["protein"]) if orf else 0,
        })
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"{'ID':<14}{'Length':>8}{'GC%':>8}")
    for r in rows:
        print(f"{r['id']:<14}{r['length']:>8}{r['gc_percent']:>8}")
    if plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.figure(figsize=(10, 5))
        plt.bar([r["id"] for r in rows], [r["gc_percent"] for r in rows])
        plt.ylabel("GC content (%)")
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()
        plt.savefig(plot)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("fasta")
    parser.add_argument("out_csv")
    parser.add_argument("--min-orf", type=int, default=0)
    parser.add_argument("--plot")
    args = parser.parse_args()
    main(args.fasta, args.out_csv, args.min_orf, args.plot)
