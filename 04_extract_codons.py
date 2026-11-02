#!/usr/bin/env python3
import re
from Bio import SeqIO
from Bio.Seq import Seq

def reverse_complement(dna_seq):
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N',
                  'a': 't', 't': 'a', 'c': 'g', 'g': 'c', 'n': 'n'}
    return ''.join([complement.get(base, 'N') for base in dna_seq[::-1]])

def parse_sw_file(sw_file):
    alignments = {}
    with open(sw_file) as f:
        current_query, current_subject = None, None
        for line in f:
            line = line.strip()
            if line.startswith('#'):
                try:
                    current_query, current_subject = line[1:].split()
                    alignments[(current_query, current_subject)] = []
                except ValueError:
                    print(f"Ignoring malformed header line: {line}")
                    continue
            elif line.startswith('>') and current_query:
                parts = line[1:].split()
                try:
                    q_coords, s_coords = parts[-1].split(':')
                    q_start, q_end = map(int, q_coords.split('-'))
                    s_start, s_end = map(int, s_coords.split('-'))
                    
                    alignments[(current_query, current_subject)].append({
                        'q_start': q_start,
                        'q_end': q_end,
                        's_start': s_start,
                        's_end': s_end,
                        'reverse': s_start > s_end,
                        'identity': float(parts[5]),
                        'evalue': float(parts[3])
                    })
                except (ValueError, IndexError) as e:
                    print(f"Ignoring malformed alignment line: {line} - Error: {e}")
    return alignments

def extract_correct_region(dna_seq, start, end, reverse):
    """Extract genomic region with boundary handling and sanitization"""
    try:
        seq_len = len(dna_seq)
        start_pos = max(0, min(start, end) - 1)  # 0-based, inclusive
        end_pos = min(seq_len, max(start, end))  # exclusive
        
        if start_pos >= end_pos:
            print(f"Invalid coordinates: start={start}, end={end}, len={seq_len}")
            return ""
        
        region = dna_seq[start_pos:end_pos].upper()  # Force uppercase
        
        # Sanitize sequence - remove non-ATCGN characters
        region = re.sub('[^ATCGN]', '', region)
        
        if start > end:
            return reverse_complement(region)
        return region
    except Exception as e:
        print(f"Error extracting region {start}-{end} (rev={reverse}): {str(e)}")
        return ""

def adjust_sequence_length(seq):
    """Adjust sequence length to be divisible by 3 by trimming excess bases"""
    excess = len(seq) % 3
    if excess != 0:
        return seq[:-excess]
    return seq

def extract_codons(alignments, parental_fasta, pseudo_fasta, output_file):
    """Main function to process all valid pairs with enhanced logging"""
    try:
        print("Loading parental sequences...")
        parental_seqs = {rec.id: str(rec.seq) for rec in SeqIO.parse(parental_fasta, "fasta")}
        print(f"Loaded {len(parental_seqs)} parental sequences")
        
        print("Loading pseudogene sequences...")
        pseudo_seqs = {rec.id: str(rec.seq) for rec in SeqIO.parse(pseudo_fasta, "fasta")}
        print(f"Loaded {len(pseudo_seqs)} pseudogene sequences")
    except Exception as e:
        print(f"Error reading FASTA files: {str(e)}")
        return

    processed_pairs = 0
    rejected_pairs = 0
    
    with open(output_file, 'w') as out, open("alignment_stats.txt", 'w') as stats, \
         open("rejected_alignments.log", 'w') as rejected_log:
        
        stats.write("Query\tSubject\tQ_Start\tQ_End\tS_Start\tS_End\tIdentity\tE-value\tLength\n")
        rejected_log.write("Query\tSubject\tReason\n")
        
        for (query, subject), hits in alignments.items():
            try:
                if query not in parental_seqs:
                    rejected_log.write(f"{query}\t{subject}\tQuery not in parental sequences\n")
                    rejected_pairs += 1
                    continue
                    
                if subject not in pseudo_seqs:
                    rejected_log.write(f"{query}\t{subject}\tSubject not in pseudogene sequences\n")
                    rejected_pairs += 1
                    continue
                
                for hit in hits:
                    # Quality filters with logging
                    if hit['evalue'] > 1e-5:
                        rejected_log.write(f"{query}\t{subject}\tE-value too high ({hit['evalue']})\n")
                        rejected_pairs += 1
                        continue
                        
                    if hit['identity'] < 0.2:
                        rejected_log.write(f"{query}\t{subject}\tIdentity too low ({hit['identity']})\n")
                        rejected_pairs += 1
                        continue
                    
                    # Extract regions
                    q_dna = parental_seqs[query][(hit['q_start']-1)*3 : hit['q_end']*3]
                    s_dna = extract_correct_region(
                        pseudo_seqs[subject],
                        hit['s_start'],
                        hit['s_end'],
                        hit['reverse']
                    )
                    
                    # Validate extracted sequences
                    if len(q_dna) == 0 or len(s_dna) == 0:
                        rejected_log.write(f"{query}\t{subject}\tEmpty sequence after extraction\n")
                        rejected_pairs += 1
                        continue
                        
                    # Adjust lengths to be divisible by 3
                    q_dna = adjust_sequence_length(q_dna)
                    s_dna = adjust_sequence_length(s_dna)
                        
                    if len(q_dna) < 30 or len(s_dna) < 30:
                        rejected_log.write(f"{query}\t{subject}\tSequence too short after adjustment (Q:{len(q_dna)}, S:{len(s_dna)})\n")
                        rejected_pairs += 1
                        continue
                    
                    # If we got here, the pair is valid
                    out.write(f'>{query}_{hit["q_start"]}-{hit["q_end"]}\n{q_dna}\n')
                    out.write(f'>{subject}_{hit["s_start"]}-{hit["s_end"]}\n{s_dna}\n\n')
                    
                    # Log statistics
                    stats.write(f"{query}\t{subject}\t{hit['q_start']}\t{hit['q_end']}\t")
                    stats.write(f"{hit['s_start']}\t{hit['s_end']}\t{hit['identity']:.3f}\t")
                    stats.write(f"{hit['evalue']:.1e}\t{len(q_dna)}\n")
                    
                    processed_pairs += 1
            
            except Exception as e:
                print(f"Error processing {query} vs {subject}: {str(e)}")
                rejected_log.write(f"{query}\t{subject}\tProcessing error: {str(e)}\n")
                rejected_pairs += 1
    
    print(f"\nProcessing complete!")
    print(f"Successfully processed pairs: {processed_pairs}")
    print(f"Rejected pairs: {rejected_pairs}")
    print(f"See 'rejected_alignments.log' for details on rejected pairs")

if __name__ == "__main__":
    import sys
    if len(sys.argv) != 5:
        print(f"Usage: {sys.argv[0]} <pairs.sw.raw> <parental_cds.fasta> <pseudogene.fasta> <output.fasta>")
        sys.exit(1)
    
    try:
        print("Parsing alignment file...")
        alignments = parse_sw_file(sys.argv[1])
        print(f"Found {len(alignments)} alignment pairs")
        
        print("Extracting codons...")
        extract_codons(alignments, sys.argv[2], sys.argv[3], sys.argv[4])
    except Exception as e:
        print(f"Fatal error: {str(e)}")
        sys.exit(1)