#!/bin/python
"""
Map SILVA 16S rRNA OTU sequences to BugBase reference phenotype annotations.

Inputs
------
../data/feces_seq_16S_silva.fasta   Query 16S sequences (SILVA OTUs).
../data/vsearch.out                 vsearch global alignment output in
                                    blast6out format (12 columns).
Bugbase_database.txt                BugBase trait table indexed by reference ID.

Procedure
---------
1. Record full lengths of query 16S sequences from the FASTA file.
2. Keep full-length, exact vsearch matches (q.start == 1, coverage == 1,
   and identity == 100%).
3. Transfer BugBase traits from matched reference IDs onto query OTU IDs.

Output
------
traits_predict_Bugbase.txt          Tab-separated BugBase trait table indexed
                                    by query OTU ID.
"""
import pandas as pd
import numpy as np
import re

from Bio import SeqIO

def get_sequence_lengths(fasta_file):
    seq_lengths = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq_lengths[record.id] = len(record.seq) 
    return seq_lengths

fasta_path = "../data/feces_seq_16S_silva.fasta"
length_dict = get_sequence_lengths(fasta_path)

colnames = ["query_id", "refer_id", "identity", "alignment_length", "mismatches", "gap_openings", "q.start",
            "q.end", "s.start", "s.end", "e-value", "bit_score"]
vsearch_out = pd.read_csv("../data/vsearch.out", sep="\t", header=None)
vsearch_out.columns = colnames
vsearch_out.loc[:, "length"] = [length_dict[i] for i in vsearch_out.query_id.values]
vsearch_out.loc[:, "coverage"] = vsearch_out.alignment_length.values / vsearch_out.length.values
vsearch_out = vsearch_out.loc[vsearch_out["q.start"] == 1]
vsearch_out = vsearch_out.loc[vsearch_out["coverage"] == 1]
vsearch_out = vsearch_out.loc[vsearch_out.identity == 100]

fid = vsearch_out.refer_id.values
file_path = "Bugbase_database.txt"
bugbase_data = pd.read_csv(file_path, sep = "\t", index_col = 0)
bugbase_data = bugbase_data.loc[fid]
bugbase_data.index = vsearch_out.query_id.values
bugbase_data.to_csv("traits_predict_Bugbase.txt", sep="\t")
