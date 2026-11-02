import pandas as pd

# Load files
genes = pd.read_csv("/mnt/c/Users/deivi/OneDrive/Documentos/Doutorado/dataset/resultados/costus_genomes/flowering_candidate_genes/c_zingiberoides_filtered_results_braker_annot_all_hits_80_cover_FINAL.tsv", sep="\t")
pseudogenes = pd.read_csv("/mnt/c/Users/deivi/OneDrive/Documentos/Doutorado/dataset/resultados/Pseudogenes/results_all/final.pg_zingiberoides.xls", sep="\t")

# FIX: Explicitly convert critical columns to string
pseudogenes['pgChr'] = pseudogenes['pgChr'].astype(str)
pseudogenes['pId'] = pseudogenes['pId'].astype(str)

# Genome windows (10 kb)
window = 10000
results = []

for _, gene in genes.iterrows():
    chrom_gene = gene['Target'].split('_')[1]  # Extract '5165' of 'lima_5165'
    start = gene['Gene_Start']
    end = gene['Gene_End']
    gene_id = gene['Gene_ID']  # Ex.: 'g20412'
    query = gene['Query']  # Ex.: 'KJ433373.1_Musa_acuminata_AGAMOUS'
    
    # --- 1. PROXIMAL pseudogenes (same chromosome + 10 kb window) ---
    nearby_pg = pseudogenes[
        (pseudogenes['pgChr'].str.endswith(chrom_gene)) &
        (pseudogenes['pgStart'] >= start - window) &
        (pseudogenes['pgEnd'] <= end + window)
    ].copy()
    
    for _, pg in nearby_pg.iterrows():
        pg_id = pg['pId']
        # CORRECTION: Python's native string methods
        pg_base_id = pg_id.split('_')[-1].split('.')[0]
        is_matching = (pg_base_id == gene_id)
        
        results.append({
            'Query': query,
            'Gene_ID': gene_id,
            'Gene_Chromosome': gene['Target'],
            'Gene_Start': start,
            'Gene_End': end,
            'Pseudogene_ID': pg_id,
            'Pseudogene_Chromosome': pg['pgChr'],
            'Pseudogene_Start': pg['pgStart'],
            'Pseudogene_End': pg['pgEnd'],
            'Distance_to_Gene': pg['pgStart'] - start,
            'Is_Matching': 'Yes' if is_matching else 'No',
            'Pseudogene_Strand': pg['pgStrand'],
            'DupType': pg['DupType'],
            'Location_Type': 'Nearby'
        })
    
    # --- 2. Pseudogenes with ID match (regardless of location) ---
    # CORRECTION: Use apply with explicit conversion
    matching_pg = pseudogenes[
        pseudogenes['pId'].apply(lambda x: str(x).split('_')[-1].split('.')[0]) == gene_id
    ].copy()
    
    for _, pg in matching_pg.iterrows():
        pg_id = pg['pId']
        
        # Avoids duplicating pseudogenes already captured in the "Nearby" step.
        if not nearby_pg['pId'].isin([pg_id]).any():
            results.append({
                'Query': query,
                'Gene_ID': gene_id,
                'Gene_Chromosome': gene['Target'],
                'Gene_Start': start,
                'Gene_End': end,
                'Pseudogene_ID': pg_id,
                'Pseudogene_Chromosome': pg['pgChr'],
                'Pseudogene_Start': pg['pgStart'],
                'Pseudogene_End': pg['pgEnd'],
                'Distance_to_Gene': 'Different chromosome' if str(pg['pgChr']) != gene['Target'] else pg['pgStart'] - start,
                'Is_Matching': 'Yes',
                'Pseudogene_Strand': pg['pgStrand'],
                'DupType': pg['DupType'],
                'Location_Type': 'ID_Match'
            })

# Save as TSV
pd.DataFrame(results).to_csv("pseudogenes_florais_zingiberoides.tsv", sep="\t", index=False)