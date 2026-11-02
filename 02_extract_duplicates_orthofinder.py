import pandas as pd

# === Load files ===
counts_df = pd.read_csv("Orthogroups.GeneCount.tsv", sep="\t", index_col=0)
orthogroups_df = pd.read_csv("Orthogroups.tsv", sep="\t", index_col=0)

# === Start ===
duplicated_counts = {}
duplicated_ids = {}

for species in counts_df.columns:
    duplic_ids = []

    for og in counts_df.index:
        count = counts_df.at[og, species]
        if count > 1:
            if species in orthogroups_df.columns:
                genes = orthogroups_df.at[og, species]
                if pd.notna(genes):
                    genes_list = genes.split(", ")
                    # Takes only the extras (duplicates beyond the first one)
                    extras = genes_list[1:] if len(genes_list) > 1 else []
                    duplic_ids.extend(extras)

    # Store results
    duplicated_counts[species] = len(duplic_ids)
    duplicated_ids[species] = duplic_ids

# === Save results ===

# Count duplicate genes
with open("duplicated_gene_counts.tsv", "w") as f:
    f.write("Species\tDuplicated_Genes\n")
    for sp, count in duplicated_counts.items():
        f.write(f"{sp}\t{count}\n")

# Duplicata gene IDs 
with open("duplicated_gene_ids.tsv", "w") as f:
    f.write("Species\tGene_IDs\n")
    for sp, ids in duplicated_ids.items():
        id_list = ",".join(ids)
        f.write(f"{sp}\t{id_list}\n")

print("✅ Files generated: 'duplicated_gene_counts.tsv' e 'duplicated_gene_ids.tsv'")


