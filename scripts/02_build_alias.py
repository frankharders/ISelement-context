#!/usr/bin/env python3
import csv, sys

blast_file  = sys.argv[1]
isescan_tsv = sys.argv[2]
output_file = sys.argv[3]

MIN_PIDENT         = 90.0
MIN_QCOVS_COMPLETE = 80.0
MIN_QCOVS_PARTIAL  = 50.0

blast_hits = []
with open(blast_file) as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) < 7: continue
        qseqid = parts[0]
        sseqid = parts[1]
        pident = float(parts[2])
        qcovs  = float(parts[4])
        q = qseqid.split('_')
        if len(q) < 3: continue
        try:
            b_start = int(q[1])
            b_end   = int(q[2])
        except ValueError:
            continue
        alias = sseqid.split('_')[0]
        blast_hits.append({
            'start':  min(b_start, b_end),
            'end':    max(b_start, b_end),
            'alias':  alias,
            'pident': pident,
            'qcovs':  qcovs
        })

def find_alias(is_begin, is_end, is_type):
    min_cov = MIN_QCOVS_PARTIAL if is_type == 'p' else MIN_QCOVS_COMPLETE
    best = None
    best_score = 0
    for hit in blast_hits:
        overlap_start = max(is_begin, hit['start'])
        overlap_end   = min(is_end,   hit['end'])
        if overlap_end <= overlap_start: continue
        overlap_len = overlap_end - overlap_start
        is_len      = is_end - is_begin
        overlap_pct = overlap_len / is_len * 100 if is_len > 0 else 0
        if hit['pident'] < MIN_PIDENT: continue
        if hit['qcovs']  < min_cov:    continue
        score = hit['pident'] * overlap_pct
        if score > best_score:
            best_score = score
            best = hit['alias']
    return best or ''

with open(isescan_tsv) as fin, open(output_file, 'w', newline='') as fout:
    reader = csv.DictReader(fin, delimiter='\t')
    writer = csv.DictWriter(fout, fieldnames=reader.fieldnames, delimiter='\t')
    writer.writeheader()
    for row in reader:
        try:
            is_begin = int(row['isBegin'])
            is_end   = int(row['isEnd'])
            is_type  = row['type']
            alias    = find_alias(is_begin, is_end, is_type)
            row['IS_alias'] = alias
        except (ValueError, KeyError):
            pass
        writer.writerow(row)

print(f"[02_build_alias] Geschreven: {output_file}")
