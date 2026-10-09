"""
Map the Roary-internal gene IDs you extracted from one orthologous protein across all 103
genomes (e.g. "GCF_000006725_01044", "CFBP8416_01083") back to human-readable strain names.

Roary's convention (confirmed from your data): it re-locustags every genome using either (a) the
RefSeq assembly accession without the version suffix (GCF_XXXXXXXXX) for genomes annotated by
accession, or (b) the real strain name for genomes you annotated with a custom --locustag in
Prokka (CFBP8416, Dixon, Fb7, GB514, Griffin-1 — these are exactly the 5 "missing_genomes" in
Andrea_Master_Project/xylella_data_set.zip, annotated separately from the main GCF_* batch). In
both cases, an underscore separates the strain identifier from Roary's per-genome ortholog
number — split on the LAST underscore-delimited numeric suffix, not the first underscore, since
GCF_ accessions themselves contain an underscore.

Requires: `ncbi-datasets-cli` (already in environment_local.yml) for the GCF_* -> strain name
lookup. The 5 named strains need no lookup — they're already human-readable.

Run on: laptop.

Usage:
    python 00_map_genome_ids_to_strains.py data/primary_genome_roary_ids_raw.txt
"""
import subprocess
import json
import sys
import re
from pathlib import Path

NAMED_STRAINS = {"CFBP8416", "Dixon", "Fb7", "GB514", "Griffin-1"}


def parse_roary_id(roary_id: str) -> str:
    """'GCF_000006725_01044' -> 'GCF_000006725'; 'CFBP8416_01083' -> 'CFBP8416'."""
    if roary_id.startswith("GCF_") or roary_id.startswith("GCA_"):
        parts = roary_id.split("_")
        return f"{parts[0]}_{parts[1]}"
    # named strain: strip the trailing _NNNNN ortholog number
    return re.sub(r"_\d+$", "", roary_id)


def fetch_strain_names(accessions: list[str]) -> dict[str, str]:
    """Batch-query NCBI Datasets for organism/strain name per RefSeq accession."""
    tmp_list = Path("/tmp/_gcf_accessions.txt")
    tmp_list.write_text("\n".join(accessions))
    result = subprocess.run(
        ["datasets", "summary", "genome", "accession",
         "--inputfile", str(tmp_list), "--as-json-lines"],
        capture_output=True, text=True, check=True,
    )
    mapping = {}
    for line in result.stdout.strip().split("\n"):
        if not line:
            continue
        rec = json.loads(line)
        acc = rec.get("accession", "")
        # 'GCF_000006725.1' -> 'GCF_000006725' (drop version to match Roary's un-versioned id)
        acc_noversion = acc.split(".")[0]
        strain = rec.get("organism", {}).get("infraspecific_names", {}).get("strain", "")
        mapping[acc_noversion] = strain or "(no strain field returned — check manually)"
    return mapping


def main():
    raw_file = Path(sys.argv[1] if len(sys.argv) > 1 else "data/primary_genome_roary_ids_raw.txt")
    roary_ids = [l.strip() for l in raw_file.read_text().splitlines() if l.strip()]

    accessions = sorted({parse_roary_id(r) for r in roary_ids})
    gcf_accessions = [a for a in accessions if a not in NAMED_STRAINS]
    print(f"{len(roary_ids)} Roary IDs -> {len(accessions)} unique genomes "
          f"({len(gcf_accessions)} need NCBI lookup, {len(accessions) - len(gcf_accessions)} already named)")

    strain_map = fetch_strain_names(gcf_accessions) if gcf_accessions else {}
    for named in NAMED_STRAINS:
        if named in accessions:
            strain_map[named] = named  # already human-readable

    out_path = Path("data/genome_id_to_strain_name.tsv")
    with out_path.open("w") as fh:
        fh.write("roary_gene_id\taccession\tstrain_name\n")
        for roary_id in roary_ids:
            acc = parse_roary_id(roary_id)
            strain = strain_map.get(acc, "NOT FOUND — check accession manually")
            fh.write(f"{roary_id}\t{acc}\t{strain}\n")

    print(f"Wrote {out_path}")
    not_found = [k for k, v in strain_map.items() if "NOT FOUND" in v or "no strain" in v]
    if not_found:
        print(f"\n{len(not_found)} accessions need manual checking: {not_found}")


if __name__ == "__main__":
    main()
