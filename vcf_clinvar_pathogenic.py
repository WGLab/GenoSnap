#!/usr/bin/env python3
"""
Check VCF variants against ClinVar via NCBI E-utilities; write pathogenic/likely pathogenic
hits to a tab-delimited file. Supports GRCh37 or GRCh38.

Usage:
  python vcf_clinvar_pathogenic.py --vcf input.vcf --assembly GRCh38 --out clinvar_hits.tsv
  python vcf_clinvar_pathogenic.py --vcf input.vcf --assembly GRCh37 --out hits.tsv
"""

import argparse
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from urllib.parse import quote
from urllib.request import urlopen, Request

# NCBI rate limit: 3 requests/sec without API key
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
REQUEST_DELAY_S = 0.34


def parse_vcf_line(line: str):
    """
    Parse one VCF data line. Yields (chrom, pos, ref, alt) for each ALT.
    Skips lines that are not data (header, blank, etc.).
    """
    line = line.rstrip("\n")
    if not line or line.startswith("#"):
        return None
    parts = line.split("\t")
    if len(parts) < 5:
        return None
    chrom = parts[0].strip()
    try:
        pos = int(parts[1])
    except ValueError:
        return None
    ref = (parts[3] or "").strip()
    alt_str = (parts[4] or "").strip()
    if not ref or not alt_str or alt_str == ".":
        return None
    for alt in alt_str.split(","):
        alt = alt.strip()
        if alt:
            yield (chrom, pos, ref, alt)


def iter_vcf_variants(path: str):
    """Yield (chrom, pos, ref, alt) from VCF file."""
    with open(path, "r") as f:
        for line in f:
            for item in parse_vcf_line(line) or []:
                yield item


def normalize_chrom(c: str) -> str:
    """Return chromosome string for ClinVar query (e.g. chr1 -> 1, 01 -> 1)."""
    c = c.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.lstrip("0"):
        return str(int(c)) if c.isdigit() else c
    return c or "1"


def build_clinvar_term(chrom: str, pos: int, ref: str, alt: str, assembly: str) -> str:
    """Build ClinVar search term: gnomAD-style chrom:pos:ref:alt(Assembly)."""
    c = normalize_chrom(chrom)
    return f"{c}:{pos}:{ref}:{alt}({assembly})"


def esearch_clinvar(term: str, api_key: str | None = None) -> list[str]:
    """Query ClinVar via esearch; return list of variation IDs (VCV)."""
    url = f"{EUTILS_BASE}/esearch.fcgi?db=clinvar&term={quote(term)}&retmax=50&retmode=json"
    if api_key:
        url += f"&api_key={quote(api_key)}"
    req = Request(url, headers={"User-Agent": "vcf_clinvar_pathogenic.py/1.0"})
    with urlopen(req, timeout=30) as resp:
        data = resp.read().decode()
    try:
        j = json.loads(data)
        ids = j.get("esearchresult", {}).get("idlist", [])
        return ids if isinstance(ids, list) else []
    except Exception:
        return []


def efetch_clinvar(variation_ids: list[str], api_key: str | None = None) -> str:
    """Fetch ClinVar records by variation IDs; return raw XML."""
    if not variation_ids:
        return ""
    ids = ",".join(variation_ids[:20])
    url = f"{EUTILS_BASE}/efetch.fcgi?db=clinvar&id={ids}&rettype=vcv&retmode=xml"
    if api_key:
        url += f"&api_key={quote(api_key)}"
    req = Request(url, headers={"User-Agent": "vcf_clinvar_pathogenic.py/1.0"})
    with urlopen(req, timeout=60) as resp:
        return resp.read().decode(errors="replace")


def parse_clinical_significance(xml_str: str) -> tuple[list[str], list[str]]:
    """
    Parse ClinVar efetch XML: extract GermlineClassification/Description and VariationArchive Accession.
    Returns (list of significance strings, list of VCV IDs e.g. VCV000012345).
    """
    significances = []
    vcv_ids = []
    if not xml_str.strip():
        return significances, vcv_ids
    try:
        root = ET.fromstring(xml_str)
    except ET.ParseError:
        return significances, vcv_ids
    for elem in root.iter():
        tag = elem.tag.split("}")[-1] if "}" in elem.tag else elem.tag
        if tag == "Description" and elem.text:
            t = elem.text.strip()
            if t and t not in significances:
                significances.append(t)
        if tag == "VariationArchive":
            acc = elem.get("Accession")
            if acc and acc not in vcv_ids:
                vcv_ids.append(acc)
    return significances, vcv_ids


def is_pathogenic_or_likely(significances: list[str]) -> bool:
    """Check if any reported significance is Pathogenic or Likely pathogenic."""
    pathogenic_terms = ("pathogenic", "likely pathogenic")
    for s in significances:
        lower = s.lower()
        if "pathogenic" in lower and "likely benign" not in lower and "benign" not in lower:
            return True
        if "likely pathogenic" in lower:
            return True
    return False


def run(
    vcf_path: str,
    out_path: str,
    assembly: str,
    api_key: str | None,
) -> None:
    seen = set()
    rows = []
    n_checked = 0
    n_pathogenic = 0

    for chrom, pos, ref, alt in iter_vcf_variants(vcf_path):
        key = (chrom, pos, ref, alt)
        if key in seen:
            continue
        seen.add(key)
        n_checked += 1

        term = build_clinvar_term(chrom, pos, ref, alt, assembly)
        time.sleep(REQUEST_DELAY_S)
        ids = esearch_clinvar(term, api_key)

        if not ids:
            continue

        time.sleep(REQUEST_DELAY_S)
        xml_str = efetch_clinvar(ids, api_key)
        significances, vcv_ids = parse_clinical_significance(xml_str)

        if is_pathogenic_or_likely(significances):
            n_pathogenic += 1
            sig_str = "; ".join(significances) if significances else "Pathogenic/Likely pathogenic"
            vcv_str = "; ".join(vcv_ids[:5]) if vcv_ids else ""
            rows.append((chrom, pos, ref, alt, assembly, sig_str, vcv_str))

    with open(out_path, "w") as f:
        f.write("chrom\tpos\tref\talt\tassembly\tclinical_significance\tvariation_id\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")

    print(f"Checked {n_checked} variants; wrote {n_pathogenic} pathogenic/likely pathogenic to {out_path}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Check VCF variants against ClinVar for pathogenic/likely pathogenic.")
    parser.add_argument("--vcf", required=True, help="Input VCF path")
    parser.add_argument("--out", required=True, help="Output tab-delimited file")
    parser.add_argument("--assembly", choices=["GRCh37", "GRCh38"], default="GRCh38", help="Reference assembly (default: GRCh38)")
    parser.add_argument("--api_key", default=None, help="NCBI API key for higher rate limit (optional)")
    args = parser.parse_args()
    run(args.vcf, args.out, args.assembly, args.api_key)


if __name__ == "__main__":
    main()
