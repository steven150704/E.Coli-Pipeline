from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import csv
import time
import os


#===================================================================================================================


#define paths to i/o files
gbk_path = "results/prokka/SRR1030394_fixed.gbk"
output_csv = "results/blast_validation/gene_validation_results.csv"


# genes to validate and names in prokka output
gene_map = {
    "AmpC beta-lactamase": "ampC",
    "TEM beta-lactamase": "beta-lactamase tem",
    "Hemolysin E": "hlyE",
    "MazF toxin": "mazF",
    "ISNCY transposase": "ISNCY family transposase",
}

# create delay between BLAST sumbissions to avoid NCBI rate-limiting
blast_delay = 10


#===================================================================================================================


# for reach coding region check if the product containts one of the target gene names
def extract_target_sequences(gbk_path, gene_map):
    target_sequences = {}
    for record in SeqIO.parse(gbk_path, "genbank"): #open file and parse it in genbank format
        for feature in record.features: # feature represents a genomic feature such as a gene or CDS
            if feature.type == "CDS": # filter for coding sequences only
                product = feature.qualifiers.get("product", [""])[0]  # get product qualifier
                gene_field = feature.qualifiers.get("gene", [""])[0]  # also check gene qualifier
                searchable_text = f"{product} {gene_field}".lower()   # lowercase for case-insensitive match
                translation = feature.qualifiers.get("translation", [None])[0] # get protien sequence

                if translation is None: # skip features with no protein sequence
                    continue  
                for gene_name, prokka_name in gene_map.items():
                    # don't overwrite an already-found match
                    if gene_name in target_sequences:
                        continue  
                    if prokka_name.lower() in searchable_text:
                        target_sequences[gene_name] = {              # keep locus_tag/product too
                            "locus_tag": feature.qualifiers.get("locus_tag", ["unknown"])[0],
                            "product": product,
                            "sequence": translation,
                        }

    missing = set(gene_map) - set(target_sequences) # check if any genes were not found by comparing keys of what was found to the original gene_map
    if missing:
        print(f"Warning: could not find matches for: {missing}") #missing is what was not found
    return target_sequences # return the dict of found genes with their sequences and other info



def main():
    pass
if __name__ == "__main__":
    main()