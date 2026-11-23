"""List exact antiSMASH X-domain annotations in local region GenBank files."""

import argparse
import csv
import gzip
from pathlib import Path

from Bio import SeqIO

COLUMNS = (
    "file", "region", "contig", "domain_id", "protein_id", "locus_tag", "strand",
    "region_start_1based", "region_end_1based", "protein_start_raw", "protein_end_raw",
)


def find_domains(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        count = 0
        for record in SeqIO.parse(handle, "genbank"):
            count += 1
            for feature in record.features:
                q = feature.qualifiers
                tags = [v for k, vals in q.items() if k.lower() == "asdomain" for v in vals]
                if "X" not in tags:
                    continue
                if feature.location is None:
                    raise ValueError(f"X-domain feature without coordinates in {path}, record {record.id}")
                strand = feature.location.strand
                yield dict(
                    file=path.name, region=path.name.removesuffix(".gz").rsplit(".", 1)[0],
                    contig=record.id, domain_id=q.get("domain_id", [""])[0],
                    protein_id=q.get("protein_id", [""])[0], locus_tag=q.get("locus_tag", [""])[0],
                    strand={1: "+", -1: "-"}.get(strand, ""),
                    region_start_1based=int(feature.location.start) + 1,
                    region_end_1based=int(feature.location.end),
                    protein_start_raw=q.get("protein_start", [""])[0],
                    protein_end_raw=q.get("protein_end", [""])[0],
                )
        if not count:
            raise ValueError(f"No GenBank records in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions", required=True, type=Path, help="Directory of antiSMASH region files")
    parser.add_argument("--output", required=True, type=Path, help="Output TSV path")
    args = parser.parse_args()
    try:
        suffixes = (".gbk", ".gbff", ".gb", ".gbk.gz", ".gbff.gz", ".gb.gz")
        paths = sorted(p for p in args.regions.iterdir() if p.is_file() and p.name.lower().endswith(suffixes))
        if not paths:
            raise ValueError(f"No GenBank region files found in {args.regions}")
        hits = [row for path in paths for row in find_domains(path)]
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(hits)
        print(f"{len(hits)} X-domain annotations across {len(paths)} region files")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"Error: {exc}\n")


if __name__ == "__main__":
    main()
