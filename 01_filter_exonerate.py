#!/usr/bin/env python3
import re
from Bio import SeqIO
from collections import defaultdict

def parse_braker_gff(gff_file):
    """Parses the BRAKER GFF file and returns a hierarchical dictionary per contig"""
    gene_data = defaultdict(dict)
    
    with open(gff_file, 'r') as f:
        current_gene = None
        for line in f:
            if line.startswith('#'):
                continue
                
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
                
            seqname, source, feature, start, end, score, strand, frame, attributes = parts
            
            if feature == 'gene':
                gene_id = None
                for attr in attributes.split(';'):
                    if attr.startswith('ID='):
                        gene_id = attr[3:]
                        break
                
                if gene_id:
                    current_gene = gene_id
                    gene_data[seqname][gene_id] = {
                        'start': int(start),
                        'end': int(end),
                        'strand': strand,
                        'source': source,
                        'features': []
                    }
            elif current_gene and feature in ['mRNA', 'exon', 'CDS', 'intron']:
                gene_data[seqname][current_gene]['features'].append({
                    'type': feature,
                    'start': int(start),
                    'end': int(end),
                    'strand': strand
                })
    
    return gene_data

def find_best_gene_match(gene_data, target_seq, hit_start, hit_end, tolerance=200):
    """Finds the best annotated gene corresponding to the Exonerate hit"""
    if target_seq not in gene_data:
        return None
    
    best_match = None
    best_overlap = 0
    
    exon_start = min(hit_start, hit_end)
    exon_end = max(hit_start, hit_end)
    
    for gene_id, gene_info in gene_data[target_seq].items():
        gene_start = gene_info['start']
        gene_end = gene_info['end']
        
        overlap_start = max(exon_start - tolerance, gene_start)
        overlap_end = min(exon_end + tolerance, gene_end)
        
        if overlap_start <= overlap_end:
            overlap_length = overlap_end - overlap_start
            if overlap_length > best_overlap:
                best_overlap = overlap_length
                best_match = {
                    'gene_id': gene_id,
                    'start': gene_start,
                    'end': gene_end,
                    'strand': gene_info['strand'],
                    'source': gene_info['source'],
                    'overlap': overlap_length,
                    'features': gene_info['features']
                }
    
    return best_match

def parse_exonerate_output(exonerate_file, query_fasta, braker_gff, output_file, tolerance=200):
    # Loads the query lengths
    query_lengths = {seq.id: len(seq.seq) for seq in SeqIO.parse(query_fasta, "fasta")}
    
    # Parses the BRAKER GFF
    gene_data = parse_braker_gff(braker_gff)
    
    # Dictionary to store ALL valid hits
    query_hits = defaultdict(list)
    
    current_query = None
    current_data = {}
    in_alignment = False
    
    with open(exonerate_file, 'r') as f:
        for line in f:
            if line.startswith('C4 Alignment:'):
                in_alignment = True
                current_data = {}
                continue
            
            if not in_alignment:
                continue
            
            if line.strip().startswith('Query:'):
                current_query = line.split()[1].strip()
                current_data['query'] = current_query
            elif line.strip().startswith('Target:'):
                target = line.split()[1].strip()
                current_data['target'] = target.rstrip(' [revcomp]')
            elif line.strip().startswith('Raw score:'):
                current_data['raw_score'] = int(line.split()[2].strip())
            elif line.strip().startswith('Query range:'):
                parts = line.split(':')[1].strip().split('->')
                current_data['query_start'] = int(parts[0].strip())
                current_data['query_end'] = int(parts[1].strip())
                current_data['aligned_length'] = abs(current_data['query_end'] - current_data['query_start']) + 1
            elif line.strip().startswith('Target range:'):
                parts = line.split(':')[1].strip().split('->')
                current_data['target_start'] = int(parts[0].strip())
                current_data['target_end'] = int(parts[1].strip())
            
            elif line.strip().startswith('ast_') and 'similarity' in line:
                parts = line.strip().split('\t')
                attributes = parts[8].split(';')
                for attr in attributes:
                    if 'identity' in attr:
                        current_data['identity'] = float(attr.split()[-1])
            
            elif line.strip().startswith('ast_') and current_query in line:
                parts = line.strip().split('\t')
                current_data['query_length_in_file'] = int(parts[5])
                
                if all(k in current_data for k in ['query', 'target', 'raw_score', 'identity', 'aligned_length']):
                    query_len = query_lengths.get(current_query, current_data['query_length_in_file'])
                    alignment_percent = (current_data['aligned_length'] / query_len) * 100
                    
                    # Applying the filters (score >= 50, identity >= 70%, alignment >= 80%)
                    if (current_data['raw_score'] >= 50 and 
                        current_data['identity'] >= 70 and 
                        alignment_percent >= 80):
                        
                        current_data['alignment_percent'] = alignment_percent
                        
                        # Correlating with BRAKER GFF
                        best_gene = find_best_gene_match(
                            gene_data,
                            current_data['target'],
                            current_data['target_start'],
                            current_data['target_end'],
                            tolerance
                        )
                        
                        if best_gene:
                            current_data['annotated_gene'] = best_gene
                        
                        # Add hit to list (Unlimited access of hits)
                        query_hits[current_query].append(current_data.copy())
                
                in_alignment = False
    
    # Writes ALL valid hits to the output file
    with open(output_file, 'w') as out:
        out.write("Query\tTarget\tRaw_Score\tIdentity(%)\tAligned_Length\tQuery_Length\t")
        out.write("Alignment_Percent(%)\tTarget_Start\tTarget_End\tGene_ID\tGene_Start\tGene_End\t")
        out.write("Gene_Strand\tAnnotation_Source\tOverlap_Length\tGene_Features\n")
        
        for query, hits in query_hits.items():
            for hit in hits:
                gene_info = hit.get('annotated_gene', {})
                
                out.write(f"{hit['query']}\t{hit['target']}\t{hit['raw_score']}\t{hit['identity']:.2f}\t")
                out.write(f"{hit['aligned_length']}\t{query_lengths.get(query, hit['query_length_in_file'])}\t")
                out.write(f"{hit['alignment_percent']:.2f}\t{hit['target_start']}\t{hit['target_end']}\t")
                
                if gene_info:
                    features_str = ";".join([
                        f"{f['type']}:{f['start']}-{f['end']}({f['strand']})" 
                        for f in gene_info.get('features', [])
                    ])
                    
                    out.write(f"{gene_info.get('gene_id', 'NA')}\t")
                    out.write(f"{gene_info.get('start', 'NA')}\t")
                    out.write(f"{gene_info.get('end', 'NA')}\t")
                    out.write(f"{gene_info.get('strand', 'NA')}\t")
                    out.write(f"{gene_info.get('source', 'NA')}\t")
                    out.write(f"{gene_info.get('overlap', 'NA')}\t")
                    out.write(f"{features_str}\n")
                else:
                    out.write("NA\tNA\tNA\tNA\tNA\tNA\tNA\n")

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description='Filter Exonerate results and correlate with BRAKER annotations.')
    parser.add_argument('exonerate_file', help='Exonerate output file')
    parser.add_argument('query_fasta', help='FASTA file with query sequences')
    parser.add_argument('braker_gff', help='BRAKER GFF file with gene annotations')
    parser.add_argument('output_file', help='Output file with filtered results')
    parser.add_argument('--tolerance', type=int, default=200,
                       help='Tolerance for position mismatch (default: 200 bp)')
    
    args = parser.parse_args()
    
    parse_exonerate_output(args.exonerate_file, args.query_fasta, args.braker_gff, 
                          args.output_file, args.tolerance)
    print(f"Analysis complete. Results saved to {args.output_file}")