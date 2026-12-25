from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import csv
import time
import os
import sys


#===================================================================================================================


#define paths to i/o files

if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <SRA_ACCESSION> [GBK_PATH] [OUTPUT_CSV]")
    sys.exit(1)

gbk_path = sys.argv[2] if len(sys.argv) > 2 else f"results/bash/prokka/{sys.argv[1]}.gbk"
output_csv = sys.argv[3] if len(sys.argv) > 3 else "results/bash/blast_validation/gene_validation_results.csv"


# genes to validate and names in prokka output

gene_map = {
    "AmpC beta-lactamase": "ampC",
    "TEM beta-lactamase": "beta-lactamase tem",
    "Hemolysin E": "hlyE",
    "MazF toxin": "mazf",
    "ISNCY transposase": "ISNCY family transposase",
}

# create delay between BLAST submissions to avoid NCBI rate-limiting

blast_delay = 10


#===================================================================================================================


# for each coding region check if the product contains one of the target gene names

def extract_target_sequences(gbk_path, gene_map):

    target_sequences = {}

    for record in SeqIO.parse(gbk_path, "genbank"): # open file and parse it in genbank format

        for feature in record.features: # feature represents a genomic feature such as a gene or CDS

            if feature.type == "CDS": # filter for coding sequences only

                product = feature.qualifiers.get("product", [""])[0]  # get product qualifier
                gene_field = feature.qualifiers.get("gene", [""])[0]  # also check gene qualifier
                searchable_text = f"{product} {gene_field}".lower()   # lowercase for case-insensitive match
                translation = feature.qualifiers.get("translation", [None])[0] # get protein sequence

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
        print(f"Warning: could not find matches for: {missing}") # missing is what was not found

    return target_sequences # return the dict of found genes with their sequences and other info


# run a BLAST search for the given protein sequence against the NCBI nr database

def run_blast(sequence):

    result_handle = None

    try:

        result_handle = NCBIWWW.qblast("blastp", "nr", sequence)

        blast_record = NCBIXML.read(result_handle) # parse the BLAST results

        if not blast_record.alignments:  # check if there are any alignments
            return None  # no hits found

        top_hit = blast_record.alignments[0]  # get the top hit
        top_hsp = top_hit.hsps[0] # get top hsp

        percent_identity = (top_hsp.identities / top_hsp.align_length) * 100  # calculate percent identity

        query_coverage = ((top_hsp.query_end - top_hsp.query_start + 1) / len(sequence)) * 100

        # return a dictionary with relevant information about the top hit

        return {
            "hit_description": top_hit.title,
            "accession": top_hit.accession,
            "percent_identity": percent_identity,
            "query_coverage": query_coverage,
            "e_value": top_hsp.expect,
        }

    except Exception as e:

        print(f"Error running BLAST for sequence: {e}", flush=True)
        return None  # return None if there was an error

    finally:

        if result_handle is not None:
            result_handle.close()


#===================================================================================================================


def main():

    if not os.path.exists(gbk_path):
        raise FileNotFoundError(f"{gbk_path} not found. Check the accession and that Prokka finished.")

    # Make sure the output folder exists before we try to write to it

    os.makedirs(os.path.dirname(output_csv) or ".", exist_ok=True)

    # extract target sequences using the function defined above

    target_seq = extract_target_sequences(gbk_path, gene_map)

    print(f"Found {len(target_seq)} target sequences of {len(gene_map)} genes of interest.", flush=True)

    rows = []

    # Run BLAST searches sequentially, one gene at a time

    for i, (name, info) in enumerate(target_seq.items()):

        print(f"Submitting BLAST search for {name} ({i + 1}/{len(target_seq)})...", flush=True)

        blast_result = run_blast(info["sequence"])

        if blast_result is None:
            print(f"No BLAST results for {name}.", flush=True)

        else:

            # Append the results to the rows list for later writing to CSV

            rows.append({

                "gene_name": name,
                "locus_tag": info["locus_tag"],
                "product": info["product"],
                "hit_description": blast_result["hit_description"],
                "accession": blast_result["accession"],
                "percent_identity": round(blast_result["percent_identity"], 1),
                "query_coverage": round(blast_result["query_coverage"], 1),
                "e_value": blast_result["e_value"],

            })

            print(f"Top hit for {name}: {blast_result['hit_description']} "
                  f"({blast_result['percent_identity']:.1f}% identity, "
                  f"{blast_result['query_coverage']:.1f}% coverage)\n", flush=True)

        # Wait before submitting the next BLAST search

        if i < len(target_seq) - 1:
            print(f"Waiting {blast_delay} seconds before the next BLAST submission...", flush=True)
            time.sleep(blast_delay)

    # Write the results to a CSV file

    if rows: # only write if there are results to write

        with open(output_csv, "w", newline="") as f:

            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

        print(f"Results written to {output_csv}", flush=True)

    else:

        print("No results to write to CSV. Check the gene_map and gbk_path for correctness.", flush=True)


if __name__ == "__main__":

    main() # run the main function if this script is executed directly

