#!/usr/bin/env python3
"""
Create an example genome FASTA for testing vcf_to_flanks_fasta.py with ex2.vcf.

Contig "20": 1,300,000 bp with REF bases at ex2.vcf variant positions.
Contig "16": 50,746,030 bp with REF C at position 50745926 (rs2066844).

Run: python make_example_genome.py
Output: genome.fa
"""

import os

# REF bases required by ex2.vcf at 1-based POS
REF_SITES = {
    "20": [(14370, "G"), (17330, "T"), (1110696, "A"), (1230237, "T"), (1230288, "T"), (1234567, "GTCT")],
    "16": [(50745926, "C")],
}

LINE_LEN = 60


def base_at(pos_1based: int, ref_sites: list) -> str:
    """Return the base(s) at pos_1based; if inside a ref site, return that char; else ACGT cycle."""
    for ref_start, ref_str in ref_sites:
        if ref_start <= pos_1based < ref_start + len(ref_str):
            return ref_str[pos_1based - ref_start]
    return "ACGT"[(pos_1based - 1) % 4]


def write_contig(f, name: str, length: int, ref_sites: list) -> None:
    """Stream one contig to file f."""
    f.write(f">{name}\n")
    pos = 1
    while pos <= length:
        line_len = min(LINE_LEN, length - pos + 1)
        line = "".join(base_at(pos + i, ref_sites) for i in range(line_len))
        f.write(line + "\n")
        pos += line_len


def main():
    out = "genome.fa"
    lengths = {"20": 1_300_000, "16": 50_746_030}
    with open(out, "w") as f:
        write_contig(f, "20", lengths["20"], REF_SITES["20"])
        write_contig(f, "16", lengths["16"], REF_SITES["16"])
    total = sum(lengths.values())
    print(f"Wrote {out} (contigs 20 and 16, {total:,} bp total)")


if __name__ == "__main__":
    main()
