#!/usr/bin/env python3
import csv, sys

sample      = sys.argv[1]
isescan_tsv = sys.argv[2]
gff_file    = sys.argv[3]
gff_contig  = sys.argv[4]
out_file    = sys.argv[5]

cds = []
with open(gff_file) as f:
    for line in f:
        if line.startswith('#'): continue
        parts = line.strip().split('\t')
        if len(parts) < 9: continue
        if parts[0] == gff_contig and parts[2] == 'CDS':
            attr = {}
            for a in parts[8].split(';'):
                if a.startswith('ID='):        attr['id']      = a[3:]
                if a.startswith('product='):   attr['product'] = a[8:].replace('%20',' ')
                if a.startswith('locus_tag='): attr['locus']   = a[9:]
            cds.append({
                'start':   int(parts[3]),
                'end':     int(parts[4]),
                'id':      attr.get('id','NA'),
                'product': attr.get('product','NA'),
                'locus':   attr.get('locus','NA')
            })
cds.sort(key=lambda x: x['start'])

def get_flanking(is_begin, is_end):
    voor = None
    for c in cds:
        if c['end'] < is_begin:
            voor = c
        elif c['start'] >= is_begin:
            break
    na = None
    for c in cds:
        if c['start'] > is_end:
            na = c
            break
    v = f"{voor['id']}\t{voor['product']}\t{voor['locus']}\t{is_begin - voor['end']}" \
        if voor else "NA\tNA\tNA\t0"
    n = f"{na['id']}\t{na['product']}\t{na['locus']}\t{na['start'] - is_end}" \
        if na else "NA\tNA\tNA\t0"
    return v, n

species = sample.split('-')[0]
header  = [
    'isolaat','species','IS_familie','IS_cluster','IS_alias','contig',
    'isBegin','isEnd','isLen','strand','type','score','evalue','ncopy',
    'orfBegin','orfEnd','tir',
    'id_voor','product_voor','locus_voor','afstand_voor',
    'id_na','product_na','locus_na','afstand_na'
]

with open(isescan_tsv) as fin, open(out_file, 'w') as fout:
    fout.write('\t'.join(header) + '\n')
    reader = csv.DictReader(fin, delimiter='\t')
    for row in reader:
        is_begin = int(row['isBegin'])
        is_end   = int(row['isEnd'])
        strand   = row['strand'] if row['strand'].strip() else '?'
        voor, na = get_flanking(is_begin, is_end)
        cols = [
            sample, species,
            row['family'], row['cluster'], 'PENDING',
            row['seqID'],
            str(is_begin), str(is_end), row['isLen'],
            strand, row['type'], row['score'],
            row['E-value'], row['ncopy4is'],
            row['orfBegin'], row['orfEnd'], row['tir'],
        ] + voor.split('\t') + na.split('\t')
        fout.write('\t'.join(cols) + '\n')

print(f"[01_parse_IS] Geschreven: {out_file}")
