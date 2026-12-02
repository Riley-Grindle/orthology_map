#!/usr/bin/env python3
"""
Generate supplementary i-ADHoRe gene pairs from TreeGrafter+PANTHER12
orthology calls, to seed synteny anchor points for divergent-but-
phylogenetically-confirmed orthologs that DIAMOND's all-vs-all blast scores
too low to include on its own (e.g. zebrafish/mouse Esrrb, confirmed as a
real PANTHER-subfamily match that an unmodified i-ADHoRe run still dropped
because it never appeared in the blast-derived gene-pairs table at all).
Purely additive: iadhore.nf appends this output onto its existing
DIAMOND-derived blast_table.stripped.tsv, never replacing it, and only runs
at all when params.synteny_treegrafter_pairs is enabled.

Usage:
    treegrafter_synteny_pairs.py TREE_GRAFTER_RAW QUERY_FASTA CLASSIFICATION_DIR \
        XREF_DIR REF_PREFIXES REF_GENELISTS_DIR OUT_TSV

TREE_GRAFTER_RAW: TreeGrafter's own un-split "*.out.txt" (same file
    nearest_ref_node_distance.py and post_panther.sh/PANTHER_API consume),
    tab-delimited rows of sanitized_query_id / family / annotation.
QUERY_FASTA: the same peptide FASTA TreeGrafter ran on, used to reverse its
    id-sanitization exactly (same forward transform as
    build_treegrafter_id_map.py, replicated here rather than shelling out
    so this script has no other bin/ dependency).
CLASSIFICATION_DIR: PANTHER12.0 per-organism sequence classification bulk
    files, one per prefix (same /mnt/jfs/nextflow/panther12_classifications
    directory panther_local_lookup.py reads; same lookup/normalization
    logic duplicated here so this script's matches stay consistent with
    PANTHER_API's).
XREF_DIR: one file per PANTHER prefix (e.g. "MGI"), each a 2-column TSV of
    "<native_id>\t<Ensembl gene id>" -- currently only MGI exists, built
    from MGI's own MGI_Gene_Model_Coord.rpt (columns 1 and 11). A prefix
    with no xref file here is skipped with a warning: this is new,
    deliberately narrow infrastructure (only as many organisms as are
    actually used as a reference), not a hard requirement.
REF_PREFIXES: same comma-separated PANTHER gene-id prefix list PANTHER_API
    uses, e.g. "MGI".
REF_GENELISTS_DIR: the reference species' i-ADHoRe gene-list (.lst) files
    (GTF_TO_GENELISTS_REF's output) -- used to translate an Ensembl GENE id
    into the specific "gene~~transcript" ids i-ADHoRe's pairs table needs
    (a gene can have multiple annotated transcripts; any of them anchors
    the same genomic position, so all are emitted).
OUT_TSV: TAB-separated "query_id\tref_id" pairs, already in the exact
    format iadhore.nf's blast_table.stripped.tsv uses (gene~~transcript, no
    ORF/.pN suffix, no trailing strand character) -- meant to be
    concatenated directly onto that file with no further stripping.
"""

import os
import re
import sys
from collections import defaultdict

SANITIZE = re.compile(r"[^A-Za-z0-9_]")
SF_RE = re.compile(r"SF:(PTHR\d+(?::SF\d+)?)")
PN_SUFFIX = re.compile(r"\.p\d+$")


def build_query_id_map(fasta_path):
    """sanitized -> original, replaying treeGrafter.pl's own `s/[^\\w]/_/g`
    transform (see build_treegrafter_id_map.py, which this mirrors)."""
    mapping = {}
    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            original = line[1:].split()[0]
            sanitized = SANITIZE.sub("_", original)
            mapping[sanitized] = original
    return mapping


def load_classification_index(path):
    """subfamily/family id (column 3, exact) -> list of raw gene-id fields (column 1)."""
    index = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            gene_field, pthr_id = fields[0], fields[2]
            if not pthr_id.startswith("PTHR"):
                continue
            index.setdefault(pthr_id, []).append(gene_field)
    return index


def normalize_gene_id(gene_field, prefix):
    """Same collapsing rule as panther_local_lookup.py:
    "MOUSE|MGI=MGI=3042273|UniProtKB=..." -> "MGI=3042273"."""
    parts = gene_field.split("|")
    if len(parts) < 2:
        return None
    mid = parts[1]
    marker = prefix + "="
    if not mid.startswith(marker):
        return None
    rest = mid[len(marker):]
    if rest.startswith(marker):
        rest = rest[len(marker):]
    return f"{prefix}={rest}"


def lookup_subfamily(query_id, index):
    """Exact subfamily match; family-only ids also pull in every subfamily
    under that family (same broadening rule as panther_local_lookup.py)."""
    matches = list(index.get(query_id, []))
    if ":" not in query_id:
        family_prefix = query_id + ":"
        for key, values in index.items():
            if key.startswith(family_prefix):
                matches.extend(values)
    return matches


def load_xref(path):
    xref = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            xref[parts[0]] = parts[1]
    return xref


def load_genelist_index(genelists_dir):
    """Ensembl gene id -> list of "gene~~transcript" ids present in the
    reference gene lists (gtf_to_genelists.py writes one such id, with a
    trailing +/- strand character and no other delimiter, per line)."""
    index = defaultdict(list)
    for fname in os.listdir(genelists_dir):
        path = os.path.join(genelists_dir, fname)
        if not os.path.isfile(path):
            continue
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                tx_id = line[:-1] if line[-1] in "+-" else line
                gene_id = tx_id.split("~~", 1)[0]
                index[gene_id].append(tx_id)
    return index


def main():
    if len(sys.argv) != 8:
        sys.stderr.write(
            "usage: treegrafter_synteny_pairs.py TREE_GRAFTER_RAW QUERY_FASTA "
            "CLASSIFICATION_DIR XREF_DIR REF_PREFIXES REF_GENELISTS_DIR OUT_TSV\n"
        )
        sys.exit(1)

    (tree_grafter_raw, query_fasta, classification_dir, xref_dir,
     ref_prefixes_arg, ref_genelists_dir, out_path) = sys.argv[1:8]

    prefixes = [p.strip() for p in ref_prefixes_arg.split(",") if p.strip()]

    classification_indexes = {}
    xrefs = {}
    for prefix in prefixes:
        class_path = os.path.join(classification_dir, prefix)
        if os.path.isfile(class_path):
            classification_indexes[prefix] = load_classification_index(class_path)
        else:
            sys.stderr.write(
                f"WARNING: no classification file for prefix '{prefix}' at "
                f"{class_path}; skipping this prefix\n"
            )

        xref_path = os.path.join(xref_dir, prefix)
        if os.path.isfile(xref_path):
            xrefs[prefix] = load_xref(xref_path)
        else:
            sys.stderr.write(
                f"WARNING: no Ensembl cross-reference file for prefix "
                f"'{prefix}' at {xref_path} -- this prefix's hits can't be "
                "translated to an Ensembl id and will be skipped\n"
            )

    query_id_map = build_query_id_map(query_fasta)
    genelist_index = load_genelist_index(ref_genelists_dir)

    seen_pairs = set()
    with open(tree_grafter_raw, encoding="utf-8", errors="replace") as fh, \
         open(out_path, "w", encoding="utf-8") as out:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sanitized_qid, _family, annot = parts[0], parts[1], parts[2]
            m = SF_RE.search(annot)
            if not m:
                continue
            subfamily_or_family = m.group(1)

            original_qid = query_id_map.get(sanitized_qid)
            if original_qid is None:
                continue
            query_id = PN_SUFFIX.sub("", original_qid)

            for prefix in prefixes:
                index = classification_indexes.get(prefix)
                xref = xrefs.get(prefix)
                if index is None or xref is None:
                    continue
                for gene_field in lookup_subfamily(subfamily_or_family, index):
                    value = normalize_gene_id(gene_field, prefix)
                    if value is None:
                        continue
                    native_id = value.split("=", 1)[1]
                    ensembl_gene_id = xref.get(native_id)
                    if ensembl_gene_id is None:
                        continue
                    for ref_tx_id in genelist_index.get(ensembl_gene_id, ()):
                        pair = (query_id, ref_tx_id)
                        if pair in seen_pairs:
                            continue
                        seen_pairs.add(pair)
                        out.write(f"{query_id}\t{ref_tx_id}\n")


if __name__ == "__main__":
    main()
