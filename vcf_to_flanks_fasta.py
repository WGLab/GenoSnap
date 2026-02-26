#!/usr/bin/env python3
"""
Extract flanking sequences from a reference FASTA for each variant in a VCF.

Usage example:
  python vcf_to_flanks_fasta.py --fasta genome.fa --vcf ex2.vcf --out out.fa
  python vcf_to_flanks_fasta.py --fasta genome.fa --vcf ex2.vcf --out out.fa --include-ref --up 100 --down 100
"""

import argparse
import os
import re
import sys


# ---------------------------------------------------------------------------
# FASTA index (.fai) handling
# ---------------------------------------------------------------------------

def parse_fai_line(line: str) -> tuple[str, int, int, int, int]:
    """Parse one line of a .fai file. Returns (name, length, offset, bases_per_line, bytes_per_line)."""
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) < 5:
        raise ValueError(f"Invalid .fai line: {line!r}")
    name = parts[0]
    length = int(parts[1])
    offset = int(parts[2])
    bases_per_line = int(parts[3])
    bytes_per_line = int(parts[4])
    return (name, length, offset, bases_per_line, bytes_per_line)


def load_fai(fai_path: str) -> dict[str, tuple[int, int, int, int]]:
    """
    Load a .fai file. Returns dict: chrom -> (length, offset, bases_per_line, bytes_per_line).
    """
    contigs = {}
    with open(fai_path, "r") as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            name, length, offset, bpl, bpb = parse_fai_line(line)
            contigs[name] = (length, offset, bpl, bpb)
    return contigs


def build_fai(fasta_path: str, fai_path: str) -> dict[str, tuple[int, int, int, int]]:
    """
    Build a .fai file for the given FASTA (if missing) and return the same structure as load_fai.
    """
    contigs = {}
    with open(fasta_path, "rb") as f:
        current_name = None
        current_length = 0
        current_offset = None
        bases_per_line = None
        bytes_per_line = None

        while True:
            line = f.readline()
            if not line:
                if current_name is not None:
                    contigs[current_name] = (current_length, current_offset, bases_per_line or 60, bytes_per_line or 61)
                break

            if line.startswith(b">"):
                if current_name is not None:
                    contigs[current_name] = (current_length, current_offset, bases_per_line or 60, bytes_per_line or 61)
                name = line[1:].split(None, 1)[0].decode("ascii")
                current_name = name
                current_length = 0
                current_offset = f.tell()
                bases_per_line = None
                bytes_per_line = None
            else:
                stripped = line.rstrip(b"\n\r")
                seq_part = bytes(b for b in stripped if b in b"ACGTacgtNn")
                current_length += len(seq_part)
                if bases_per_line is None:
                    bases_per_line = len(seq_part)
                    bytes_per_line = len(line)

    with open(fai_path, "w") as out:
        for name, (length, off, bpl, bpb) in contigs.items():
            out.write(f"{name}\t{length}\t{off}\t{bpl}\t{bpb}\n")
    return contigs


def get_or_build_fai(fasta_path: str) -> tuple[dict, str]:
    """
    If <fasta>.fai exists, load it; otherwise build it.
    Returns (contigs_dict, fai_path).
    """
    fai_path = fasta_path + ".fai"
    if os.path.isfile(fai_path):
        return load_fai(fai_path), fai_path
    return build_fai(fasta_path, fai_path), fai_path


def fetch(
    fasta_path: str,
    contigs: dict[str, tuple[int, int, int, int]],
    chrom: str,
    start_1based: int,
    end_1based: int,
) -> str:
    """
    Fetch reference sequence for the interval [start_1based, end_1based] (inclusive).
    Returns uppercase sequence without newlines.
    Tries exact chrom first, then toggles 'chr' prefix if not found.
    """
    return fetch_sequence(fasta_path, contigs, chrom, start_1based, end_1based)


def fetch_sequence(
    fasta_path: str,
    contigs: dict[str, tuple[int, int, int, int]],
    chrom: str,
    start_1based: int,
    end_1based: int,
) -> str:
    """
    Internal: fetch reference sequence for [start_1based, end_1based] (inclusive).
    See fetch() for the public API.
    """
    if chrom not in contigs:
        alt = "chr" + chrom if not chrom.startswith("chr") else chrom[3:]
        if alt in contigs:
            chrom = alt
        else:
            raise KeyError(f"Chromosome {chrom!r} not found in FASTA index")
    length, offset, bases_per_line, bytes_per_line = contigs[chrom]
    if bases_per_line <= 0:
        bases_per_line = 60
    if bytes_per_line <= 0:
        bytes_per_line = bases_per_line + 1
    start_1based = max(1, min(start_1based, length))
    end_1based = max(1, min(end_1based, length))
    if start_1based > end_1based:
        return ""

    # 1-based to 0-based for indexing within contig sequence
    start0 = start_1based - 1
    end0 = end_1based - 1
    n_bases = end0 - start0 + 1

    # Compute byte offset: first line starts at `offset`; each line has bases_per_line bases, bytes_per_line bytes
    line0 = start0 // bases_per_line
    col0 = start0 % bases_per_line
    byte_start = offset + line0 * bytes_per_line + col0

    line1 = end0 // bases_per_line
    col1 = end0 % bases_per_line
    byte_end = offset + line1 * bytes_per_line + col1 + 1

    with open(fasta_path, "rb") as f:
        f.seek(byte_start)
        raw = f.read(byte_end - byte_start)
    seq = raw.decode("ascii", errors="replace").replace("\n", "").replace("\r", "").upper()
    # Filter to only valid bases if we picked up extra newlines
    seq = re.sub(r"[^ACGTN]", "", seq)
    if len(seq) > n_bases:
        seq = seq[:n_bases]
    return seq


# ---------------------------------------------------------------------------
# VCF parsing
# ---------------------------------------------------------------------------

def parse_vcf_line(line: str) -> dict | None:
    """
    Parse a single VCF data line. Returns dict with CHROM, POS, ID, REF, ALT (list), etc.
    ID is '' when missing ('.'). ALT is list of alleles (split by ',').
    """
    line = line.rstrip("\n")
    if not line or line.startswith("#"):
        return None
    parts = line.split("\t")
    if len(parts) < 5:
        return None
    chrom = parts[0]
    try:
        pos = int(parts[1])
    except ValueError:
        return None
    id_ = parts[2] if len(parts) > 2 else "."
    if id_ == ".":
        id_ = ""
    ref = parts[3] if len(parts) > 3 else ""
    alt_str = parts[4] if len(parts) > 4 else "."
    if alt_str == ".":
        alts = []
    else:
        alts = [a.strip() for a in alt_str.split(",") if a.strip()]
    return {
        "CHROM": chrom,
        "POS": pos,
        "ID": id_,
        "REF": ref,
        "ALT": alts,
        "QUAL": parts[5] if len(parts) > 5 else "",
        "FILTER": parts[6] if len(parts) > 6 else "",
        "INFO": parts[7] if len(parts) > 7 else "",
    }


def iter_vcf_records(vcf_path: str):
    """Yield parsed VCF records (dicts) from the file, skipping header lines."""
    with open(vcf_path, "r") as f:
        for line in f:
            rec = parse_vcf_line(line)
            if rec is not None:
                yield rec


# ---------------------------------------------------------------------------
# Window and output
# ---------------------------------------------------------------------------

def get_window(
    pos: int,
    ref_len: int,
    up: int,
    down: int,
    include_ref: bool,
    chrom_len: int,
) -> tuple[int, int]:
    """
    Compute 1-based [start, end] for the flank window.
    Clamped to [1, chrom_len].
    """
    if include_ref:
        start = max(1, pos - up)
        end = min(chrom_len, pos + (ref_len - 1) + down)
    else:
        start = max(1, pos - up)
        end = min(chrom_len, pos + down)
    return start, end


def format_fasta_header(chrom: str, pos: int, ref: str, alt: str, id_: str, seq_len: int, start: int, end: int) -> str:
    """Build FASTA header: >CHROM:POS:REF:ALT id=ID len=LEN window=start-end"""
    id_part = id_ if id_ else "."
    return f">{chrom}:{pos}:{ref}:{alt} id={id_part} len={seq_len} window={start}-{end}"


def wrap_fasta(seq: str, width: int = 60) -> str:
    """Wrap sequence to `width` characters per line."""
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def run(
    vcf_path: str,
    fasta_path: str,
    out_path: str,
    up: int = 100,
    down: int = 100,
    include_ref: bool = False,
    skip_multi_allelic: bool = False,
    strict: bool = False,
) -> None:
    contigs, _ = get_or_build_fai(fasta_path)
    stats = {"read": 0, "written": 0, "skipped": 0, "ref_mismatch": 0}

    with open(out_path, "w") as out:
        for rec in iter_vcf_records(vcf_path):
            stats["read"] += 1
            chrom = rec["CHROM"]
            pos = rec["POS"]
            id_ = rec["ID"]
            ref = rec["REF"]
            alts = rec["ALT"]

            # Resolve chrom name (chr1 vs 1)
            chrom_key = chrom
            if chrom not in contigs:
                chrom_key = "chr" + chrom if not chrom.startswith("chr") else chrom[3:]
                if chrom_key not in contigs:
                    print(f"Warning: chromosome {chrom!r} not found in FASTA, skipping record at {chrom}:{pos}", file=sys.stderr)
                    stats["skipped"] += 1
                    continue

            chrom_len = contigs[chrom_key][0]
            ref_len = len(ref)

            if skip_multi_allelic and len(alts) > 1:
                stats["skipped"] += 1
                continue

            if not alts:
                stats["skipped"] += 1
                continue

            start, end = get_window(pos, ref_len, up, down, include_ref, chrom_len)
            try:
                seq = fetch_sequence(fasta_path, contigs, chrom_key, start, end)
            except KeyError:
                stats["skipped"] += 1
                continue

            # Validate REF in FASTA at POS
            ref_start_1 = pos
            ref_end_1 = pos + ref_len - 1
            if ref_start_1 <= chrom_len and ref_end_1 >= 1:
                ref_span_start = max(1, ref_start_1)
                ref_span_end = min(chrom_len, ref_end_1)
                ref_in_fasta = fetch_sequence(fasta_path, contigs, chrom_key, ref_span_start, ref_span_end)
                if ref_in_fasta.upper() != ref.upper():
                    stats["ref_mismatch"] += 1
                    msg = f"REF mismatch at {chrom}:{pos}: VCF REF={ref!r} FASTA={ref_in_fasta!r}"
                    if strict:
                        raise ValueError(msg)
                    print(f"Warning: {msg}", file=sys.stderr)

            for alt in alts:
                header = format_fasta_header(chrom, pos, ref, alt, id_, len(seq), start, end)
                out.write(header + "\n")
                out.write(wrap_fasta(seq) + "\n")
                stats["written"] += 1

    print(
        f"Summary: VCF records read={stats['read']}, FASTA records written={stats['written']}, skipped={stats['skipped']}, REF mismatches={stats['ref_mismatch']}",
        file=sys.stderr,
    )


def main():
    parser = argparse.ArgumentParser(description="Extract flanking sequences from FASTA for each VCF variant.")
    parser.add_argument("--vcf", default="ex2.vcf", help="Input VCF path")
    parser.add_argument("--fasta", required=True, help="Reference FASTA path")
    parser.add_argument("--out", default="flanks_200bp.fasta", help="Output FASTA path")
    parser.add_argument("--up", type=int, default=100, help="Bases upstream of variant")
    parser.add_argument("--down", type=int, default=100, help="Bases downstream")
    parser.add_argument("--include-ref", action="store_true", help="Include REF allele in the middle of the window")
    parser.add_argument("--skip-multi-allelic", action="store_true", help="Skip records with multiple ALTs")
    parser.add_argument("--strict", action="store_true", help="Raise on REF mismatch instead of warning")
    args = parser.parse_args()

    run(
        vcf_path=args.vcf,
        fasta_path=args.fasta,
        out_path=args.out,
        up=args.up,
        down=args.down,
        include_ref=args.include_ref,
        skip_multi_allelic=args.skip_multi_allelic,
        strict=args.strict,
    )


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------------------
# Self-test / manual verification
# ---------------------------------------------------------------------------
# After running:
#   python vcf_to_flanks_fasta.py --fasta genome.fa --vcf ex2.vcf --out flanks_200bp.fasta
#
# 1. Count output records:  grep -c '^>' flanks_200bp.fasta
# 2. Check one header:     grep '^>' flanks_200bp.fasta | head -1
#    Expect format: >CHROM:POS:REF:ALT id=... len=... window=start-end
# 3. Check sequence length: awk '/^>/{getline; print length}' flanks_200bp.fasta | head -1
#    Without --include-ref and with --up 100 --down 100: len = 201 (or less near contig ends).
#    With --include-ref: len = 100 + len(REF) + 100.
# 4. REF mismatch count appears in stderr summary; ensure REF in FASTA matches VCF at each POS.
