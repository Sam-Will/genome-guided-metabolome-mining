"""Build SI tables from the original VanHAX tables and antiSMASH region files."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO

def read(path):
    with path.open(newline='', encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle))

def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator='\n')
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
    with (original / 'audit/producer_reference_alignments.tsv').open(newline='') as h:
        alignments = list(csv.DictReader(h, delimiter='\t'))
    by_target = defaultdict(list)
    for h in alignments:
        by_target[(h['strain'], h['family'], h['cds_id'])].append(h)
    for row in hits:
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
        row['colocalisation_with_candidate_BGC'] = {
            'inside':'fully inside', 'crosses_boundary':'crosses boundary',
            'outside_same_contig':'outside same contig', 'different_contig':'different contig',
            '':'not applicable'
        }[row['gpa_relationship']]
        assert row['status'] != 'detected' or selected
    args.output.joinpath('vanhax').mkdir(parents=True, exist_ok=True)
    write(args.output/'vanhax/Supplementary_Table_VanHAX.csv', hits)
    xrows=[]
    for entry in regions:
        path=project / entry['source']
        record=SeqIO.read(path, 'genbank')
        info=record.annotations['structured_comment']['antiSMASH-Data']
        offset=int(info['Orig. start']); end=int(info['Orig. end'])
        features=[f for f in record.features if f.type=='aSDomain' and 'X' in f.qualifiers.get('aSDomain', [])]
        assert len(features)<=1
        q=features[0].qualifiers if features else {}
        domain=features[0] if features else None
        locus=q.get('locus_tag',[''])[0]
        cds=[f for f in record.features if f.type=='CDS' and locus and locus in f.qualifiers.get('locus_tag',[])]
        assert not domain or len(cds)==1, (entry['region_id'], locus)
        gene=cds[0] if cds else None
        row=dict(strain=entry['strain'], manuscript_group=entry['manuscript_group'],
                 region_id=entry['region_id'], assembly=entry['assembly'], contig=entry['contig'],
                 antismash_version=info['Version'], region_start_1based=offset+1,
                 region_end_1based=end,
                 x_domain_status='antiSMASH annotated X' if domain else 'no annotated X; candidate requires manual review',
                 nrps_locus_tag=locus, nrps_protein_id=gene.qualifiers.get('protein_id',[''])[0] if gene else '',
                 nrps_product=gene.qualifiers.get('product',[''])[0] if gene else '',
                 nrps_start_1based=offset+int(gene.location.start)+1 if gene else '',
                 nrps_end_1based=offset+int(gene.location.end) if gene else '',
                 strand={1:'+',-1:'-'}.get(gene.location.strand,'') if gene else '',
                 x_domain_id=q.get('domain_id',[''])[0],
                 x_domain_start_1based=offset+int(domain.location.start)+1 if domain else '',
                 x_domain_end_1based=offset+int(domain.location.end) if domain else '',
                 source_region_gbk=entry['source'])
        if gene: assert offset <= offset+int(domain.location.start) and int(gene.location.start)<=int(domain.location.start)<int(domain.location.end)<=int(gene.location.end)<=len(record)
        xrows.append(row)
    assert len(xrows)==14 and len(hits)==46
    args.output.joinpath('x-domains').mkdir(parents=True, exist_ok=True)
    write(args.output/'x-domains/Supplementary_Table_X_domains.csv',xrows)
    print('Wrote',len(hits),'VanHAX rows and',len(xrows),'region rows')

if __name__=='__main__':
    main()
