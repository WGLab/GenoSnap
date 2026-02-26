#!/usr/bin/env python3
"""
Predict likely causal genes from a patient's HPO terms using an HPO annotation database.

Usage example:
  python hpo_terms_to_gene.py --hpo_terms patient_hpo.txt --hpoa phenotype.hpoa --topk 20 --show_diseases
  python hpo_terms_to_gene.py --hpo_terms terms.txt --tsv disease_hpo_gene.tsv --out results.tsv --weights ic

Minimal TSV example (alternative to --hpoa):
  disease_id	hpo_id	gene
  OMIM:123456	HP:0001250	GENE1
  OMIM:123456	HP:0001252	GENE1
  ORPHA:558	HP:0001250	GENE2
"""

import argparse
import math
import re
import sys
from collections import defaultdict


def read_terms(path: str, strict: bool = False) -> set[str]:
    """
    Read HPO term IDs from file (one per line). Skip blank lines and lines starting with '#'.
    Returns set of normalized term IDs (e.g. HP:0001250).
    """
    terms = set()
    hp_pattern = re.compile(r"^(HP:\d+)$")
    with open(path, "r") as f:
        for i, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            # Allow line to be just the ID or "ID\t..." 
            raw = line.split()[0].strip()
            if hp_pattern.match(raw):
                terms.add(raw)
            elif strict:
                raise ValueError(f"{path}:{i}: invalid or unknown HPO ID {raw!r}")
            # else skip malformed line
    return terms


def load_obo_graph(obo_path: str) -> dict[str, set[str]]:
    """
    Parse hp.obo and build term_id -> set of all ancestor IDs (including self).
    Uses 'is_a' relations only. Returns dict term -> set(ancestor terms including term).
    """
    term_to_parents: dict[str, list[str]] = {}
    current_id = None

    with open(obo_path, "r") as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line == "[Term]":
                current_id = None
                continue
            if line.startswith("id: "):
                current_id = line[4:].strip().split(" !")[0].strip()
                if current_id not in term_to_parents:
                    term_to_parents[current_id] = []
                continue
            if line.startswith("is_a: ") and current_id:
                parent = line[6:].strip().split(" !")[0].strip()
                term_to_parents[current_id].append(parent)
                if parent not in term_to_parents:
                    term_to_parents[parent] = []

    # Compute transitive closure of ancestors for each term (BFS)
    term_to_ancestors: dict[str, set[str]] = {}

    def get_ancestors(tid: str) -> set[str]:
        if tid in term_to_ancestors:
            return term_to_ancestors[tid]
        result = {tid}
        for p in term_to_parents.get(tid, []):
            result |= get_ancestors(p)
        term_to_ancestors[tid] = result
        return result

    for tid in term_to_parents:
        get_ancestors(tid)

    return term_to_ancestors


def expand_terms_with_ancestors(terms: set[str], obo_graph: dict[str, set[str]], strict: bool = False) -> set[str]:
    """Expand set of HPO terms to include all ancestors. Unknown terms kept as-is unless strict."""
    expanded = set()
    for t in terms:
        if t in obo_graph:
            expanded |= obo_graph[t]
        elif strict:
            raise ValueError(f"Unknown HPO ID in OBO graph: {t!r}")
        else:
            expanded.add(t)
    return expanded


def parse_hpoa(path: str) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """
    Parse phenotype.hpoa (or phenotype_annotation.tab). Lines starting with # are comments.
    Returns (disease_to_hpo: disease_id -> set(HPO IDs), disease_to_genes: disease_id -> set(gene symbols)).
    disease_id = DB:DB_Object_ID (e.g. OMIM:604318). If no gene column exists, disease_to_genes is empty per disease.
    """
    disease_to_hpo: dict[str, set[str]] = defaultdict(set)
    disease_to_genes: dict[str, set[str]] = defaultdict(set)
    db_col = obj_id_col = hpo_col = gene_col = None
    header_found = False
    hp_pattern = re.compile(r"^HP:\d+$")

    with open(path, "r") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                if line.startswith("#") and "Format:" in line:
                    continue
                if line.startswith("#") and "\t" in line:
                    # Header row (e.g. #DB	DB_Object_ID	...	HPO_ID	...)
                    parts = line.lstrip("#").split("\t")
                    parts = [p.strip().lower().replace("-", "_").replace(" ", "_") for p in parts]
                    for i, p in enumerate(parts):
                        if p in ("databaseid", "db") and db_col is None:
                            db_col = i
                        elif p in ("db_object_id", "object_id") and obj_id_col is None:
                            obj_id_col = i
                        elif p in ("hpo_id", "hpoid"):
                            hpo_col = i
                        elif p in ("gene", "gene_symbol", "gene_id", "geneid"):
                            gene_col = i
                    if db_col is None and len(parts) > 0:
                        db_col = 0
                    if obj_id_col is None and len(parts) > 1:
                        obj_id_col = 1
                    if hpo_col is None and len(parts) > 4:
                        hpo_col = 4  # common position
                    header_found = True
                continue

            parts = line.split("\t")
            if not header_found:
                if len(parts) >= 5:
                    db_col, obj_id_col, hpo_col = 0, 1, 4
                    if len(parts) > 5:
                        gene_col = 5
                    header_found = True
                else:
                    continue

            if db_col is not None and obj_id_col is not None and hpo_col is not None:
                try:
                    db = parts[db_col].strip()
                    oid = parts[obj_id_col].strip()
                    hpo = parts[hpo_col].strip() if hpo_col < len(parts) else ""
                except IndexError:
                    continue
                if not db or not oid:
                    continue
                disease_id = f"{db}:{oid}"
                if hpo and hp_pattern.match(hpo):
                    disease_to_hpo[disease_id].add(hpo)
                if gene_col is not None and gene_col < len(parts):
                    g = parts[gene_col].strip()
                    if g and g != ".":
                        disease_to_genes[disease_id].add(g)

    return dict(disease_to_hpo), dict(disease_to_genes)


def parse_tsv(path: str) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """
    Parse a TSV mapping file with columns like disease_id, hpo_id, gene (names flexible).
    Returns (disease_to_hpo, disease_to_genes).
    """
    disease_to_hpo: dict[str, set[str]] = defaultdict(set)
    disease_to_genes: dict[str, set[str]] = defaultdict(set)
    hp_pattern = re.compile(r"^HP:\d+$")
    header = None
    di_col = hi_col = g_col = None

    with open(path, "r") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if header is None:
                header = [p.strip().lower().replace("-", "_") for p in parts]
                for i, p in enumerate(header):
                    if p in ("disease_id", "disease", "diseaseid", "db_object_id"):
                        di_col = i
                    elif p in ("hpo_id", "hpo", "hpos", "hpoid", "phenotype"):
                        hi_col = i
                    elif p in ("gene", "gene_symbol", "geneid"):
                        g_col = i
                if di_col is None:
                    di_col = 0
                if hi_col is None:
                    hi_col = 1
                continue

            try:
                did = parts[di_col].strip() if di_col < len(parts) else ""
                hpo_raw = parts[hi_col].strip() if hi_col < len(parts) else ""
            except IndexError:
                continue
            if not did:
                continue
            for hpo in (hpo_raw.replace(",", " ").split() if hpo_raw else []):
                h = hpo.strip()
                if hp_pattern.match(h):
                    disease_to_hpo[did].add(h)
            if g_col is not None and g_col < len(parts):
                g = parts[g_col].strip()
                if g and g != ".":
                    disease_to_genes[did].add(g)

    return dict(disease_to_hpo), dict(disease_to_genes)


def load_disease_genes(
    path: str,
    existing: dict[str, set[str]],
) -> dict[str, set[str]]:
    """
    Load optional disease->gene TSV (columns: disease_id, gene) and merge into existing.
    """
    out = defaultdict(set, {k: set(v) for k, v in existing.items()})
    with open(path, "r") as f:
        header = None
        di_col = 0
        g_col = 1
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if header is None:
                header = [p.strip().lower().replace("-", "_") for p in parts]
                for i, p in enumerate(header):
                    if p in ("disease_id", "disease", "diseaseid"):
                        di_col = i
                    elif p in ("gene", "gene_symbol", "geneid"):
                        g_col = i
                continue
            if di_col < len(parts) and g_col < len(parts):
                did = parts[di_col].strip()
                g = parts[g_col].strip()
                if did and g and g != ".":
                    out[did].add(g)
    return dict(out)


def compute_term_ic(disease_to_hpo: dict[str, set[str]]) -> dict[str, float]:
    """Information content: IC(term) = -log((count_diseases_with_term + 1) / (total_diseases + 1))."""
    total = len(disease_to_hpo) + 1
    term_count: dict[str, int] = defaultdict(int)
    for hpos in disease_to_hpo.values():
        for h in hpos:
            term_count[h] += 1
    return {t: -math.log((c + 1) / total) for t, c in term_count.items()}


def score_diseases(
    patient_terms: set[str],
    disease_to_hpo: dict[str, set[str]],
    weights: str,
    min_hpo: int,
    term_ic: dict[str, float] | None,
) -> list[tuple[str, float, int]]:
    """
    For each disease compute score and matched term count. Filter by min_hpo.
    Returns list of (disease_id, score, matched_terms_count) sorted by score desc.
    """
    total_diseases = len(disease_to_hpo) + 1
    results = []
    for disease_id, d_terms in disease_to_hpo.items():
        overlap = patient_terms & d_terms
        n = len(overlap)
        if n < min_hpo:
            continue
        if weights == "binary":
            score = float(n)
        else:
            score = sum(term_ic.get(t, 0.0) for t in overlap)
        results.append((disease_id, score, n))
    results.sort(key=lambda x: (-x[1], -x[2]))
    return results


def score_genes(
    disease_ranked: list[tuple[str, float, int]],
    disease_to_genes: dict[str, set[str]],
) -> list[tuple[str, float, int, str, float, int]]:
    """
    Aggregate disease scores to genes. For each gene: gene_score = sum(disease_score),
    supporting_diseases_count, best_disease_id, best_disease_score, matched_terms_count (of best disease).
    Returns list of (gene, gene_score, n_supporting_diseases, best_disease_id, best_disease_score, best_matched_terms).
    """
    gene_to_diseases: dict[str, list[tuple[str, float, int]]] = defaultdict(list)
    for disease_id, score, n_terms in disease_ranked:
        for g in disease_to_genes.get(disease_id, []):
            gene_to_diseases[g].append((disease_id, score, n_terms))

    out = []
    for gene, dis_list in gene_to_diseases.items():
        total_score = sum(s for _, s, _ in dis_list)
        best = max(dis_list, key=lambda x: (x[1], x[2]))
        out.append((gene, total_score, len(dis_list), best[0], best[1], best[2]))
    out.sort(key=lambda x: (-x[1], -x[2]))
    return out


def write_output(
    genes_ranked: list[tuple[str, float, int, str, float, int]],
    diseases_ranked: list[tuple[str, float, int]],
    show_diseases: bool,
    topk: int,
    out_path: str | None,
    file=sys.stdout,
) -> None:
    """Print gene table and optionally top diseases. If out_path is None, use file (default stdout)."""
    dest = open(out_path, "w") if out_path else file
    try:
        dest.write("rank\tgene\tgene_score\tsupporting_diseases\tbest_disease\tbest_disease_score\tmatched_terms\n")
        for i, (gene, g_score, n_sup, best_did, best_d_score, n_terms) in enumerate(genes_ranked[:topk], 1):
            dest.write(f"{i}\t{gene}\t{g_score:.4f}\t{n_sup}\t{best_did}\t{best_d_score:.4f}\t{n_terms}\n")
        if show_diseases and diseases_ranked:
            dest.write("\n# Top diseases\nrank\tdisease_id\tdisease_score\tmatched_terms\n")
            for i, (did, score, n) in enumerate(diseases_ranked[:topk], 1):
                dest.write(f"{i}\t{did}\t{score:.4f}\t{n}\n")
    finally:
        if out_path:
            dest.close()


def run(args: argparse.Namespace) -> None:
    patient_terms = read_terms(args.hpo_terms, getattr(args, "strict", False))
    print(f"Read {len(patient_terms)} HPO terms from {args.hpo_terms}", file=sys.stderr)

    if args.propagate:
        if not args.obo:
            raise SystemExit("--obo is required when --propagate is set")
        obo_graph = load_obo_graph(args.obo)
        patient_terms = expand_terms_with_ancestors(patient_terms, obo_graph, getattr(args, "strict", False))
        print(f"After propagation: {len(patient_terms)} terms", file=sys.stderr)

    if args.hpoa:
        disease_to_hpo, disease_to_genes = parse_hpoa(args.hpoa)
        n_genes = len(set().union(*[s for s in disease_to_genes.values() if s])) if disease_to_genes else 0
        print(f"Parsed HPOA: {len(disease_to_hpo)} diseases, {n_genes} genes (from HPOA)", file=sys.stderr)
    elif args.tsv:
        disease_to_hpo, disease_to_genes = parse_tsv(args.tsv)
        n_genes = len(set().union(*[s for s in disease_to_genes.values() if s])) if disease_to_genes else 0
        print(f"Parsed TSV: {len(disease_to_hpo)} diseases, {n_genes} genes", file=sys.stderr)
    else:
        raise SystemExit("Provide either --hpoa or --tsv")

    if getattr(args, "disease_genes", None):
        disease_to_genes = load_disease_genes(args.disease_genes, disease_to_genes)
        n_genes = len(set().union(*[s for s in disease_to_genes.values() if s])) if disease_to_genes else 0
        print(f"Loaded disease–gene mapping: {n_genes} genes", file=sys.stderr)

    if not disease_to_hpo:
        raise SystemExit("No disease–phenotype mappings found")

    term_ic = None
    if args.weights == "ic":
        term_ic = compute_term_ic(disease_to_hpo)

    disease_ranked = score_diseases(
        patient_terms, disease_to_hpo, args.weights, args.min_hpo, term_ic
    )
    print(f"Diseases passing min_hpo={args.min_hpo}: {len(disease_ranked)}", file=sys.stderr)

    genes_ranked = score_genes(disease_ranked, disease_to_genes)
    if not genes_ranked and disease_ranked:
        print("Warning: No gene mappings in annotation; outputting diseases only. Gene ranking requires disease→gene mapping (e.g. optional disease–gene file).", file=sys.stderr)

    write_output(
        genes_ranked,
        disease_ranked,
        args.show_diseases,
        args.topk,
        args.out,
    )
    out_desc = f" to {args.out}" if args.out else " to stdout"
    print(f"Wrote top {min(args.topk, len(genes_ranked))} genes" + (f" and top diseases{out_desc}" if args.show_diseases and disease_ranked else out_desc), file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Predict causal genes from HPO terms using an annotation DB.")
    parser.add_argument("--hpo_terms", required=True, help="Path to file with one HPO ID per line")
    parser.add_argument("--hpoa", help="Path to phenotype.hpoa (recommended)")
    parser.add_argument("--tsv", help="Alternative: TSV mapping disease / HPO / gene")
    parser.add_argument("--out", default=None, help="Output path (default: stdout)")
    parser.add_argument("--topk", type=int, default=20, help="Top K genes (and diseases if --show_diseases)")
    parser.add_argument("--min_hpo", type=int, default=1, help="Minimum matched HPO terms per disease")
    parser.add_argument("--propagate", action="store_true", help="Expand terms to ancestors using hp.obo")
    parser.add_argument("--obo", help="Path to hp.obo (required if --propagate)")
    parser.add_argument("--weights", choices=("binary", "ic"), default="binary", help="Disease scoring: binary or ic")
    parser.add_argument("--show_diseases", action="store_true", help="Also print top diseases with scores")
    parser.add_argument("--strict", action="store_true", help="Fail on unknown HPO IDs or malformed lines")
    parser.add_argument("--disease_genes", help="Optional TSV: disease_id, gene (merge with HPOA for gene mapping)")
    args = parser.parse_args()

    if not args.hpoa and not args.tsv:
        parser.error("Provide either --hpoa or --tsv")
    if args.hpoa and args.tsv:
        print("Both --hpoa and --tsv given; using --hpoa.", file=sys.stderr)
        args.tsv = None

    run(args)


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------------------
# Sanity check without downloading HPO files
# ---------------------------------------------------------------------------
# Create minimal files in the current directory:
#
#   echo "HP:0001250" > patient_hpo.txt
#   echo "HP:0001252" >> patient_hpo.txt
#
#   printf "disease_id\thpo_id\tgene\nOMIM:123456\tHP:0001250\tGENE1\nOMIM:123456\tHP:0001252\tGENE1\nORPHA:558\tHP:0001250\tGENE2\n" > mini.tsv
#
# Then run:
#   python hpo_terms_to_gene.py --hpo_terms patient_hpo.txt --tsv mini.tsv --topk 5 --show_diseases
#
# Expected: GENE1 ranks first (both terms match OMIM:123456), GENE2 second (one term).
# Diseases: OMIM:123456 has score 2 (binary), ORPHA:558 has score 1.
