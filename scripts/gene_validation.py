from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import csv
import time
import os
import sys
import signal


#===================================================================================================================


#define paths to i/o files
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <SRA_ACCESSION>")
    sys.exit(1)
gbk_path = sys.argv[2] if len(sys.argv) > 2 else f"results/bash/prokka/{sys.argv[1]}.gbk"

output_csv = sys.argv[3] if len(sys.argv) > 3 else "results/bash/blast_validation/gene_validation_results.csv"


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

# give up on a stuck BLAST search after this many seconds, then retry up to blast_retries times
blast_timeout = 1800
blast_retries = 2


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



# raised when a BLAST attempt runs longer than blast_timeout
class BlastTimeout(Exception):
    pass


def _on_timeout(signum, frame):
    raise BlastTimeout()


# run a BLAST search for the given protein sequence against the NCBI nr database
def run_blast(sequence):
    signal.signal(signal.SIGALRM, _on_timeout)
    for attempt in range(1, blast_retries + 1):
        signal.alarm(blast_timeout)  # abandon this attempt if it takes too long
        try:
            result_handle = NCBIWWW.qblast("blastp", "nr", sequence)
            blast_record = NCBIXML.read(result_handle) # parse the BLAST results
            result_handle.close() # close the handle to free resources
            signal.alarm(0)  # finished in time, cancel the timer

            if not blast_record.alignments:  # check if there are any alignments
                return None  # no hits found

            top_hit = blast_record.alignments[0]  # get the top hit
            top_hsp = top_hit.hsps[0] # get top hsp

            percent_identity = (top_hsp.identities / top_hsp.align_length) * 100  # calculate percent identity
            query_coverage = ((top_hsp.query_end - top_hsp.query_start + 1) / len(sequence)) * 100

            # return a dictionary with relevant information about the top hit
            return {
                "hit_description" : top_hit.title,
                "accession" : top_hit.accession,
                "percent_identity" : percent_identity,
                "query_coverage" : query_coverage,
                "e_value" : top_hsp.expect,
            }

        except BlastTimeout:
            print(f"BLAST attempt {attempt}/{blast_retries} timed out after {blast_timeout} s")
        except Exception as e:
            signal.alarm(0)
            print(f"Error running BLAST for sequence (attempt {attempt}/{blast_retries}): {e}")

        if attempt < blast_retries:
            time.sleep(blast_delay)  # short pause before trying again

    return None  # return None if every attempt failed


#===================================================================================================================


def main():
    if not os.path.exists(gbk_path):
        raise FileNotFoundError(f"{gbk_path} not found. Check the accession and that Prokka finished.")

    # Make sure the output folder exists before we try to write to it
    os.makedirs(os.path.dirname(output_csv), exist_ok=True)

    # extract target seuqences using the function defined above
    target_seq = extract_target_sequences(gbk_path, gene_map)
    print(f"Found {len(target_seq)} target sequences of {len(gene_map)} genes of interest.")

    rows = []
    # Loop through each target sequence, run BLAST, and collect results
    for i, (name, info) in enumerate(target_seq.items(), start=1):
        if i > 1:
            time.sleep(blast_delay)
        print(f"Running BLAST for {name} ({i}/{len(target_seq)})") # give progress feedback to the user
        blast_result = run_blast(info["sequence"])

        # If no BLAST results were returned, print a warning and skip to the next gene
        if blast_result is None:
            print(f"No BLAST results for {name}.")
            continue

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
              f"{blast_result['query_coverage']:.1f}% coverage)\n")

    # Write the results to a CSV file
    if rows: # only write if there are results to write
        with open(output_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        print(f"Results written to {output_csv}")
    else:
        print("No results to write to CSV. Check the gene_map and gbk_path for correctness.")
    
  
if __name__ == "__main__":
    main()