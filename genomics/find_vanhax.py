"""Find VanHAX homologues and their genomic neighbourhoods in annotated GenBank files."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from itertools import groupby, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from Bio import SeqIO
from Bio.SeqFeature import ExactPosition

FAMILIES = ("VanH", "VanA", "VanX")
PRIMARY = (40.0, 75.0)
MAX_GAP = 1000
NEARBY_SPAN = 10000
EVALUE = "1e-5"
HSP_COLUMNS = ("qseqid", "sseqid", "pident", "length", "qstart", "qend", "qlen",
               "sstart", "send", "slen", "qcovhsp", "scovhsp", "evalue", "bitscore")


@dataclass(frozen=True)
class CDS:
    id: str
    contig: str
    start: int
    end: int
    strand: int | None
    locus: str
    protein: str
    gene: str
    annotation: str
    partial: bool


@dataclass(frozen=True)
class Region:
    id: str
    contig: str
    start: int
    end: int


def diamond_search(db, query, output, threads):
    subprocess.run([
        "diamond", "blastp", "--db", str(db), "--query", str(query), "--out", str(output),
        "--sensitive", "--evalue", EVALUE, "--max-target-seqs", "0", "--max-hsps", "1",
        "--threads", str(threads), "--quiet", "--outfmt", "6", *HSP_COLUMNS
    ], check=True)
    with output.open() as f:
        return list(csv.DictReader(f, fieldnames=HSP_COLUMNS, delimiter="\t"))


def hsp_sort_key(hit):
    return (-float(hit["bitscore"]), float(hit["evalue"]), hit["qseqid"])


def passes(hit, criteria):
    identity, coverage = criteria
    return (float(hit["pident"]) >= identity
            and min(float(hit["qcovhsp"]), float(hit["scovhsp"])) >= coverage)


def family_hits(alignments, families, genes, criteria):
    grouped = defaultdict(list)
    for hsp in alignments:
        family = families[hsp["qseqid"]]
        grouped[(family, hsp["sseqid"])].append(hsp)
    results = {fam: {} for fam in FAMILIES}
    for (family, target), hsps in grouped.items():
        if family not in FAMILIES:
            continue
        passed = [hsp for hsp in hsps if passes(hsp, criteria)]
        hit = min(passed or hsps, key=hsp_sort_key)
        ddl = min(grouped.get(("Ddl", target), []), key=hsp_sort_key, default=None)
        if not passed:
            status = "below_identity_or_coverage"
        elif genes[target].partial:
            status = "partial_or_pseudogene"
        elif family == "VanA" and ddl and float(ddl["bitscore"]) == float(hit["bitscore"]):
            status = "unresolved VanA or Ddl"
        elif family == "VanA" and ddl and float(ddl["bitscore"]) > float(hit["bitscore"]):
            status = "Ddl_favored"
        else:
            status = "detected"
        results[family][target] = (status, hit, ddl)
    return results


def relationship(contig, start, end, region):
    if contig != region.contig:
        return "different_contig", ""
    if region.start <= start and end <= region.end:
        return "inside", 0
    if start < region.end and end > region.start:
        return "crosses_boundary", 0
    return "outside_same_contig", max(region.start - end, start - region.end)


def neighborhood_calls(genes, hits, gap_limit=MAX_GAP):
    calls = []
    accepted = {family: {i for i, (status, _, _) in values.items() if status == "detected"}
                for family, values in hits.items()}
    ordered = sorted(genes.values(), key=lambda g: (g.contig, g.start, g.end, g.id))
    for contig, group in groupby(ordered, key=lambda g: g.contig):
        features = list(group)
        by_id = {gene.id: index for index, gene in enumerate(features)}
        by_family = [[g for g in features if g.id in accepted[f]] for f in FAMILIES]
        for h, a, x in product(*by_family):
            if len({h.id, a.id, x.id}) != 3:
                continue
            low, middle, high = sorted((h, a, x), key=lambda g: by_id[g.id])
            start, end = low.start, max(g.end for g in (h, a, x))
            if end - start > NEARBY_SPAN:
                continue
            forward = (low, middle, high) == (h, a, x) and h.strand == a.strand == x.strand == 1
            reverse = (low, middle, high) == (x, a, h) and h.strand == a.strand == x.strand == -1
            gaps = (middle.start - low.end, high.start - middle.end)
            consecutive = by_id[high.id] - by_id[low.id] == 2
            status = ("canonical" if (forward or reverse) and consecutive and max(gaps) <= gap_limit
                      else "interrupted_or_noncanonical")
            calls.append((status, contig, start, end, (h, a, x), gaps))
        triplet_members = [{g.id for g in call[4]} for call in calls if call[1] == contig]
        for left, right in ((0, 1), (0, 2), (1, 2)):
            for first, second in product(by_family[left], by_family[right]):
                if first.id == second.id or any({first.id, second.id} <= t for t in triplet_members):
                    continue
                start, end = min(first.start, second.start), max(first.end, second.end)
                if end - start <= NEARBY_SPAN:
                    calls.append(("partial_neighborhood", contig, start, end, (first, second), ()))
    return sorted(calls, key=lambda c: (c[1], c[2], c[3], c[0], tuple(g.id for g in c[4])))


def hit_metadata(genome, gene):
    return dict(genome=genome, contig=gene.contig, cds_id=gene.id,
                locus_tag=gene.locus, protein_accession=gene.protein, annotated_gene=gene.gene,
                annotated_product=gene.annotation, start_1based=gene.start + 1, end_1based=gene.end,
                strand="+" if gene.strand == 1 else "-" if gene.strand == -1 else "",
                partial_or_pseudogene=gene.partial)


def classify_vs_regions(contig, start, end, regions):
    if not regions:
        return "not_assessed", "", ""
    comparisons = [(r.id, *relationship(contig, start, end, r)) for r in regions]
    inside = [r for r, status, _ in comparisons if status == "inside"]
    overlap = [r for r, status, _ in comparisons if status == "crosses_boundary"]
    others = [(dist, r) for r, status, dist in comparisons if status == "outside_same_contig"]
    if inside:
        return "inside", ";".join(inside), 0
    if overlap:
        return "crosses_boundary", ";".join(overlap), 0
    if others:
        dist, region = min(others)
        return "outside_same_contig", region, dist
    return "different_contig", "", ""


def cassette_rows(genome, calls, regions, hits, genes):
    rows = []
    membership = defaultdict(list)
    accepted_families = defaultdict(list)
    for family, entries in hits.items():
        for target, (status, _, _) in entries.items():
            if status == "detected":
                accepted_families[target].append(family)
    for i, (status, contig, start, end, members, gaps) in enumerate(calls, 1):
        neighborhood = f"{genome}.N{i:02d}"
        for gene in members:
            membership[gene.id].append((neighborhood, status))
        position, region_id, distance = classify_vs_regions(contig, start, end, regions)
        rows.append(dict(genome=genome, neighborhood_id=neighborhood,
                         status=status, contig=contig, start_1based=start + 1, end_1based=end,
                         member_locus_tags=";".join(g.locus or g.protein or g.id for g in members),
                         member_families=";".join("/".join(accepted_families[g.id]) for g in members),
                         member_strands=";".join("+" if g.strand == 1 else "-" for g in members),
                         intervening_cds_locus_tags=";".join(g.locus or g.protein or g.id
                             for g in sorted(genes.values(), key=lambda g: (g.start, g.end, g.id))
                             if g.contig == contig and start < g.start < max(m.start for m in members)
                             and g not in members),
                         member_protein_accessions=";".join(g.protein for g in members),
                         genomic_order_gaps_bp=";".join(map(str, gaps)), gpa_relationship=position,
                         matched_or_nearest_gpa_region=region_id, gpa_distance_bp=distance))
    return rows, membership


HIT_COLUMNS = (
    "genome", "contig", "cds_id", "locus_tag", "protein_accession", "annotated_gene",
    "annotated_product", "start_1based", "end_1based", "strand", "partial_or_pseudogene",
    "family", "status", "query_id", "identity_pct", "query_coverage_pct", "subject_coverage_pct",
    "e_value", "bit_score", "ddl_bit_score", "neighborhood_ids", "gpa_relationship",
    "matched_or_nearest_gpa_region", "gpa_distance_bp",
)
NEIGHBORHOOD_COLUMNS = (
    "genome", "neighborhood_id", "status", "contig", "start_1based", "end_1based",
    "member_locus_tags", "member_families", "member_strands", "intervening_cds_locus_tags",
    "member_protein_accessions", "genomic_order_gaps_bp", "gpa_relationship",
    "matched_or_nearest_gpa_region", "gpa_distance_bp",
)
SUMMARY_COLUMNS = (
    "genome", "VanH_detected", "VanA_detected", "VanX_detected", "canonical_cassettes",
    "noncanonical_triplets", "partial_neighborhoods", "regions_assessed",
)


def read_queries(path):
    families = {}
    for record in SeqIO.parse(path, "fasta"):
        family, separator, accession = record.id.partition("|")
        if (not separator or not accession or family not in (*FAMILIES, "Ddl")
                or record.id in families or not record.seq):
            raise ValueError(f"Invalid query {record.id!r}. Use unique Family|Accession FASTA IDs.")
        families[record.id] = family
    missing = set((*FAMILIES, "Ddl")) - set(families.values())
    if missing:
        raise ValueError(f"Missing query families: {', '.join(sorted(missing))}")
    return families


def genbank_records(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        yield from SeqIO.parse(handle, "genbank")


def load_region(path):
    records = list(genbank_records(path))
    if len(records) != 1:
        raise ValueError(f"Expected one antiSMASH region record in {path}")
    record = records[0]
    data = record.annotations.get("structured_comment", {}).get("antiSMASH-Data", {})
    try:
        start, end = int(data["Orig. start"]), int(data["Orig. end"])
    except (KeyError, ValueError) as exc:
        raise ValueError(f"Missing or invalid antiSMASH region coordinates in {path}") from exc
    if start < 0 or end - start != len(record) or not len(record):
        raise ValueError(f"AntiSMASH coordinates do not match the region length in {path}")
    return Region(path.name.removesuffix(".gz").rsplit(".", 1)[0], record.id, start, end), str(record.seq).upper()


def region_paths_by_genome(manifest, genomes):
    regions = defaultdict(list)
    if manifest is None:
        return regions
    names = {path.name for path in genomes}
    with manifest.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not {"genome", "region"}.issubset(reader.fieldnames or ()):
            raise ValueError("Region map needs genome and region columns")
        for row in reader:
            if row["genome"] not in names or not row["region"]:
                raise ValueError(f"Invalid region map row {reader.line_num}: {row}")
            regions[row["genome"]].append(load_region(manifest.parent / row["region"]))
    for name, entries in regions.items():
        if len({r.id for r, _ in entries}) != len(entries):
            raise ValueError(f"Duplicate region identifiers for {name}")
    return regions


def read_genome(path, candidates, fasta):
    contigs = set()
    genes = {}
    matches = defaultdict(list)
    with fasta.open("w", encoding="utf-8") as proteins:
        for record in genbank_records(path):
            if record.id in contigs:
                raise ValueError(f"Duplicate contig ID {record.id!r} in {path}")
            contigs.add(record.id)
            if candidates:
                seq = str(record.seq).upper()
                for region, target in candidates:
                    if seq[region.start:region.end] == target:
                        matches[region.id].append(record.id)
            for idx, feature in enumerate((f for f in record.features if f.type == "CDS"), 1):
                if feature.location is None:
                    raise ValueError(f"CDS without usable coordinates in {path}, record {record.id}")
                q = feature.qualifiers
                translation = q.get("translation", [""])[0]
                partial = ("pseudo" in q or "pseudogene" in q or
                           any(not isinstance(bound, ExactPosition)
                               for part in feature.location.parts for bound in (part.start, part.end)))
                ident = f"c{len(contigs)}_{idx}"
                genes[ident] = CDS(
                    ident, record.id, int(feature.location.start), int(feature.location.end),
                    feature.location.strand, q.get("locus_tag", [""])[0],
                    q.get("protein_id", [""])[0], q.get("gene", [""])[0],
                    q.get("product", [""])[0], partial,
                )
                if translation:
                    proteins.write(f">{ident}\n{translation}\n")
    if not fasta.stat().st_size:
        raise ValueError(f"No translated CDSs in {path}. Supply an annotated genome.")
    mapped = []
    for region, _ in candidates:
        matching = matches[region.id]
        if region.contig in matching:
            contig = region.contig
        elif len(matching) == 1:
            contig = matching[0]
        else:
            raise ValueError(f"Cannot map {region.id} to one contig in {path}: {matching}")
        mapped.append(Region(region.id, contig, region.start, region.end))
    return genes, mapped


def locus_rows(genome, regions, genes, hits, membership):
    for family, entries in hits.items():
        statuses = Counter(status for status, _, _ in entries.values())
        for target, (status, hsp, ddl) in sorted(
            entries.items(), key=lambda item: (genes[item[0]].contig, genes[item[0]].start)
        ):
            gene = genes[target]
            relation, region, distance = classify_vs_regions(gene.contig, gene.start, gene.end, regions)
            yield dict(
                hit_metadata(genome, gene), family=family, status=status, query_id=hsp["qseqid"],
                identity_pct=hsp["pident"], query_coverage_pct=hsp["qcovhsp"],
                subject_coverage_pct=hsp["scovhsp"], e_value=hsp["evalue"], bit_score=hsp["bitscore"],
                ddl_bit_score=ddl["bitscore"] if ddl and family == "VanA" else "",
                neighborhood_ids=";".join(x[0] for x in membership.get(target, ())),
                gpa_relationship=relation, matched_or_nearest_gpa_region=region, gpa_distance_bp=distance,
            )
        if not (statuses["detected"] or statuses["partial_or_pseudogene"] or statuses["unresolved VanA or Ddl"]):
            yield {"genome": genome, "family": family, "status": "not_detected"}


def write_table(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(args):
    families = read_queries(args.queries)
    suffixes = (".gbk", ".gbff", ".gb", ".gbk.gz", ".gbff.gz", ".gb.gz")
    genomes = sorted(p for p in args.genomes.iterdir() if p.is_file() and p.name.lower().endswith(suffixes))
    if not genomes:
        raise ValueError(f"No GenBank genome files found in {args.genomes}")
    inputs = region_paths_by_genome(args.region_map, genomes)
    all_hits, all_neighborhoods, summary = [], [], []
    with TemporaryDirectory(prefix="vanhax-") as tmp:
        work = Path(tmp)
        for number, path in enumerate(genomes):
            genome = next(path.name[:-len(suffix)] for suffix in suffixes if path.name.lower().endswith(suffix))
            fasta = work / "proteins.faa"
            db = work / f"proteins{number}"
            genes, regions = read_genome(path, inputs[path.name], fasta)
            subprocess.run(["diamond", "makedb", "--in", str(fasta), "--db", str(db), "--quiet"], check=True)
            alignments = diamond_search(db, args.queries, work / "hits.tsv", args.threads)
            hits = family_hits(alignments, families, genes, PRIMARY)
            neighborhoods, membership = cassette_rows(genome, neighborhood_calls(genes, hits), regions, hits, genes)
            all_hits.extend(locus_rows(genome, regions, genes, hits, membership))
            all_neighborhoods.extend(neighborhoods)
            counts = Counter(row["status"] for row in neighborhoods)
            summary.append(dict(
                genome=genome, **{f"{f}_detected": any(v[0] == "detected" for v in hits[f].values()) for f in FAMILIES},
                canonical_cassettes=counts["canonical"], noncanonical_triplets=counts["interrupted_or_noncanonical"],
                partial_neighborhoods=counts["partial_neighborhood"], regions_assessed=len(regions),
            ))
            db.with_suffix(".dmnd").unlink()
    if len({row["genome"] for row in summary}) != len(summary):
        raise ValueError("Genome filenames must have distinct stems")
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_table(args.outdir / "vanhax_hits.tsv", HIT_COLUMNS, all_hits)
    write_table(args.outdir / "vanhax_neighborhoods.tsv", NEIGHBORHOOD_COLUMNS, all_neighborhoods)
    write_table(args.outdir / "vanhax_summary.tsv", SUMMARY_COLUMNS, summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes", required=True, type=Path, help="Directory of annotated genome GenBank files")
    parser.add_argument("--queries", required=True, type=Path, help="Protein FASTA with Family|Accession IDs")
    parser.add_argument("--region-map", type=Path, help="Optional CSV with genome and region columns")
    parser.add_argument("--outdir", required=True, type=Path, help="Directory for result tables")
    parser.add_argument("--threads", type=int, default=4, help="DIAMOND threads per genome (default: 4)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    try:
        run(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Error: {exc}\n")


if __name__ == "__main__":
    main()
