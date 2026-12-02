"""Build SI tables from the original VanHAX tables, whole-collection cblaster output, and antiSMASH region files."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO

CANONICAL_GROUP = {
    'NBC_00450': 'GCF1',
    'NBC_00654': 'GCF1',
    'NBC_00878': 'GCF1',
    'NBC_01261': 'GCF2',
    'NBC_00343': 'GCF2',
    'NBC_01518': 'GCF2',
    'NBC_00028': 'GCF3',
    'NBC_00663': 'GCF3',
    'NBC_00669': 'GCF3',
    'NBC_00988': 'GCF3',
    'NBC_01317': 'S1',
    'NBC_01808': 'S2',
    'NBC_01381': 'S3',
}

GROUP_ORDER = {'GCF1': 1, 'GCF2': 2, 'GCF3': 3, 'S1': 4, 'S2': 5, 'S3': 6}

COLOC_MAP = {
    'inside': 'fully inside',
    'crosses_boundary': 'crosses boundary',
    'outside_same_contig': 'outside same contig',
    'different_contig': 'different contig',
    '': 'not applicable',
}


def read(path):
    with path.open(newline='', encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle))


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    project = args.project
    original = project / '04_Manuscript/vanHAX analysis'
    hits = read(original / 'Supplementary_Table_VanHAX.csv')
    regions = read(original / 'VanHAX_candidate_region_summary.csv')
    neighborhoods = read(original / 'VanHAX_neighborhoods.csv')
    cblaster_path = args.output / 'vanhax/cblaster_NBC1034_vanHAX_identity.csv'
    if not cblaster_path.exists():
        cblaster_path = original / 'cblaster_NBC1034_vanHAX_identity.csv'
    cblaster_rows = read(cblaster_path)

    cblaster_by_locus = {
        (r['Organism'], r['Scaffold'], r['End']): r
        for r in cblaster_rows
    }
    neigh_by_id = {n['neighborhood_id']: n for n in neighborhoods}
    neigh_by_strain = defaultdict(list)
    for n in neighborhoods:
        neigh_by_strain[n['strain']].append(n)

    with (original / 'audit/producer_reference_alignments.tsv').open(newline='') as h:
        alignments = list(csv.DictReader(h, delimiter='\t'))
    by_target = defaultdict(list)
    for h in alignments:
        by_target[(h['strain'], h['family'], h['cds_id'])].append(h)

    for row in hits:
        row['manuscript_group'] = CANONICAL_GROUP[row['strain']]
        alternatives = by_target[(row['strain'], row['family'], row['cds_id'])]
        selected = next((x for x in alternatives if x['qseqid'] == row['query_accession']), None)
        row['positive_substitution_similarity_pct'] = 'not reported by DIAMOND search'
        row['alignment_length_aa'] = selected['length'] if selected else ''
        row['query_length_aa'] = selected['qlen'] if selected else ''
        row['subject_length_aa'] = selected['slen'] if selected else ''
        row['threshold_evalue_max'] = '1e-5'
        row['threshold_identity_pct_min'] = '40'
        row['threshold_query_coverage_pct_min'] = '75'
        row['threshold_subject_coverage_pct_min'] = '75'
        row['colocalisation_with_candidate_BGC'] = COLOC_MAP[row['gpa_relationship']]
        cb = None
        if row['neighborhood_ids']:
            nid = row['neighborhood_ids'].split(';')[0]
            n = neigh_by_id[nid]
            cb = cblaster_by_locus.get((n['strain'], n['contig'], n['end_1based']))
        row['cblaster_vanH_identity_pct'] = f"{float(cb['AEI58859.1']):.1f}" if cb else ''
        row['cblaster_vanA_identity_pct'] = f"{float(cb['AEI58860.1']):.1f}" if cb else ''
        row['cblaster_vanX_identity_pct'] = f"{float(cb['AEI58861.1']):.1f}" if cb else ''
        assert row['status'] != 'detected' or selected

    args.output.joinpath('vanhax').mkdir(parents=True, exist_ok=True)
    write(args.output / 'vanhax/Supplementary_Table_VanHAX.csv', hits)
    write(args.output / 'vanhax/VanHAX_neighborhoods.csv', neighborhoods)

    xrows = []
    x_by_region = {}
    for entry in regions:
        group = CANONICAL_GROUP[entry['strain']]
        entry['manuscript_group'] = group
        path = project / entry['source']
        record = SeqIO.read(path, 'genbank')
        info = record.annotations['structured_comment']['antiSMASH-Data']
        offset = int(info['Orig. start'])
        end = int(info['Orig. end'])
        features = [f for f in record.features if f.type == 'aSDomain' and 'X' in f.qualifiers.get('aSDomain', [])]
        assert len(features) <= 1
        q = features[0].qualifiers if features else {}
        domain = features[0] if features else None
        locus = q.get('locus_tag', [''])[0]
        if not domain and entry['strain'] == 'NBC_00663':
            locus = 'OG866_24035'
            domain = next(
                (f for f in record.features if f.type == 'aSDomain'
                 and locus in f.qualifiers.get('locus_tag', [])
                 and 'Condensation_LCL.8' in f.qualifiers.get('domain_id', [''])[0]),
                None,
            )
            q = domain.qualifiers if domain else {}
            status = 'no antiSMASH X call; annotated Condensation_LCL.8 (hmmscan split X-domain match across internal insertion)'
        else:
            status = 'antiSMASH annotated X' if domain else 'no annotated X; candidate requires manual review'

        cds = [f for f in record.features if f.type == 'CDS' and locus and locus in f.qualifiers.get('locus_tag', [])]
        assert not domain or len(cds) == 1, (entry['region_id'], locus)
        gene = cds[0] if cds else None
        row = dict(
            strain=entry['strain'],
            manuscript_group=group,
            region_id=entry['region_id'],
            assembly=entry['assembly'],
            contig=entry['contig'],
            antismash_version=info['Version'],
            region_start_1based=offset + 1,
            region_end_1based=end,
            x_domain_status=status,
            nrps_locus_tag=locus,
            nrps_protein_id=gene.qualifiers.get('protein_id', [''])[0] if gene else '',
            nrps_product=gene.qualifiers.get('product', [''])[0] if gene else '',
            nrps_start_1based=offset + int(gene.location.start) + 1 if gene else '',
            nrps_end_1based=offset + int(gene.location.end) if gene else '',
            strand={1: '+', -1: '-'}.get(gene.location.strand, '') if gene else '',
            x_domain_id=q.get('domain_id', [''])[0],
            x_domain_start_1based=offset + int(domain.location.start) + 1 if domain else '',
            x_domain_end_1based=offset + int(domain.location.end) if domain else '',
            source_region_gbk=entry['source'],
        )
        if gene:
            assert offset <= offset + int(domain.location.start) and int(gene.location.start) <= int(domain.location.start) < int(domain.location.end) <= int(gene.location.end) <= len(record)
        xrows.append(row)
        x_by_region[entry['region_id']] = row

    assert len(xrows) == 14 and len(hits) == 46
    args.output.joinpath('x-domains').mkdir(parents=True, exist_ok=True)
    write(args.output / 'x-domains/Supplementary_Table_X_domains.csv', xrows)

    # Index DIAMOND hits per (strain, neighborhood, family) and per (strain, family)
    hits_by_neigh = {}
    hits_by_strain_fam = defaultdict(list)
    for h in hits:
        if h['status'] == 'detected':
            hits_by_strain_fam[(h['strain'], h['family'])].append(h)
            if h['neighborhood_ids']:
                hits_by_neigh[(h['neighborhood_ids'].split(';')[0], h['family'])] = h

    enriched_regions = []
    s1_rows = []
    for entry in regions:
        st = entry['strain']
        rid = entry['region_id']
        xr = x_by_region[rid]
        # Match specific neighborhood for this region (NBC_00450 has two regions)
        matched_n = next((n for n in neigh_by_strain.get(st, []) if n['matched_or_nearest_gpa_region'] == rid), None)
        if matched_n:
            cassette_status = matched_n['status']
            rel = matched_n['gpa_relationship']
            coloc = 'crosses boundary (vanX 154 bp outside)' if rel == 'crosses_boundary' else COLOC_MAP[rel]
            dist_bp = matched_n['gpa_distance_bp']
            cb = cblaster_by_locus.get((st, matched_n['contig'], matched_n['end_1based']))
            dh = hits_by_neigh.get((matched_n['neighborhood_id'], 'VanH'))
            da = hits_by_neigh.get((matched_n['neighborhood_id'], 'VanA'))
            dx = hits_by_neigh.get((matched_n['neighborhood_id'], 'VanX'))
        else:
            cassette_status = 'not detected'
            coloc = 'not applicable'
            dist_bp = ''
            cb = None
            dh = da = dx = None

        row_sum = dict(entry)
        row_sum['cassette_status'] = cassette_status
        row_sum['colocalisation_with_candidate_BGC'] = coloc
        row_sum['gpa_distance_bp'] = dist_bp
        row_sum['diamond_VanH_identity_pct'] = dh['identity_pct'] if dh else ''
        row_sum['diamond_VanA_identity_pct'] = da['identity_pct'] if da else ''
        row_sum['diamond_VanX_identity_pct'] = dx['identity_pct'] if dx else ''
        row_sum['cblaster_AEI58859_1_VanH_identity_pct'] = f"{float(cb['AEI58859.1']):.1f}" if cb else ''
        row_sum['cblaster_AEI58860_1_VanA_identity_pct'] = f"{float(cb['AEI58860.1']):.1f}" if cb else ''
        row_sum['cblaster_AEI58861_1_VanX_identity_pct'] = f"{float(cb['AEI58861.1']):.1f}" if cb else ''
        row_sum['nrps_locus_tag'] = xr['nrps_locus_tag']
        row_sum['x_domain_start_1based'] = xr['x_domain_start_1based']
        row_sum['x_domain_end_1based'] = xr['x_domain_end_1based']
        enriched_regions.append(row_sum)

        s1_rows.append({
            'strain': st,
            'manuscript_group': xr['manuscript_group'],
            'assembly': xr['assembly'],
            'contig': xr['contig'],
            'region_id': rid,
            'antismash_version': xr['antismash_version'],
            'bgc_start_1based': xr['region_start_1based'],
            'bgc_end_1based': xr['region_end_1based'],
            'nrps_locus_tag': xr['nrps_locus_tag'],
            'nrps_protein_id': xr['nrps_protein_id'],
            'nrps_strand': xr['strand'],
            'x_domain_status': xr['x_domain_status'],
            'x_domain_id': xr['x_domain_id'],
            'x_domain_start_1based': xr['x_domain_start_1based'],
            'x_domain_end_1based': xr['x_domain_end_1based'],
            'vanhax_cassette_status': cassette_status,
            'colocalisation_with_candidate_BGC': coloc,
            'gpa_distance_bp': dist_bp,
            'diamond_VanH_identity_pct': row_sum['diamond_VanH_identity_pct'],
            'diamond_VanH_query': dh['query_accession'] if dh else '',
            'diamond_VanA_identity_pct': row_sum['diamond_VanA_identity_pct'],
            'diamond_VanA_query': da['query_accession'] if da else '',
            'diamond_VanX_identity_pct': row_sum['diamond_VanX_identity_pct'],
            'diamond_VanX_query': dx['query_accession'] if dx else '',
            'cblaster_AEI58859_1_VanH_identity_pct': row_sum['cblaster_AEI58859_1_VanH_identity_pct'],
            'cblaster_AEI58860_1_VanA_identity_pct': row_sum['cblaster_AEI58860_1_VanA_identity_pct'],
            'cblaster_AEI58861_1_VanX_identity_pct': row_sum['cblaster_AEI58861_1_VanX_identity_pct'],
        })

    s1_rows.sort(key=lambda r: (GROUP_ORDER[r['manuscript_group']], r['strain'], int(r['bgc_start_1based'])))
    write(args.output / 'vanhax/VanHAX_candidate_region_summary.csv', enriched_regions)
    write(args.output / 'Supplementary_Table_S1_Candidate_GPA_BGCs_Xdomain_VanHAX.csv', s1_rows)
    print('Wrote', len(hits), 'VanHAX rows,', len(xrows), 'X-domain rows, and', len(s1_rows), 'unified Table S1 rows')


if __name__ == '__main__':
    main()
