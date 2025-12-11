

import scipy.io
import matplotlib.pyplot as plt
import numpy as np
import os
import sys
import gzip
import csv
import argparse 
import pandas as pd
import scrublet as scr

parser=argparse.ArgumentParser()

parser.add_argument('-s', '--samplesheet')   
args = parser.parse_args()
sample_dir = args.samplesheet

df = pd.read_csv(sample_dir)
print(df.head())

samples = df['cr_folder'].tolist()
x10_drs = [s+'/filtered_feature_bc_matrix/' for s in samples]



for x10_dr in x10_drs: 
    print("Parsing 10x scRNA data from: " + x10_dr)



    # import cells
    cells=[]
    f = gzip.open(x10_dr + "barcodes.tsv.gz", 'rt')
    for line in f.readlines():
        cells.append(line.strip())
    f.close()

    var_names = []
    f = gzip.open(x10_dr + "features.tsv.gz", 'rt')
    for line in f.readlines():
        var_names.append(line.strip().split('\t')[2])
        if var_names[-1] != 'Gene Expression':
            break
            
    f.close()

    # Import counts and run scrublet
    counts_matrix = scipy.io.mmread(x10_dr + 'matrix.mtx.gz').T.tocsc()
    print(counts_matrix.shape)
    counts_matrix = counts_matrix[:, np.where(np.array(var_names) == 'Gene Expression')[0]]


    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.1)
    doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=2, 
                                                              min_cells=3, 
                                                              min_gene_variability_pctl=85, 
                                                              n_prin_comps=30)
    rows = zip(cells, doublet_scores, predicted_doublets)

    out_file_path = x10_dr + "scrub.tsv"
    with open(out_file_path, "w") as f:
        writer = csv.writer(f)
        writer.writerow(["barcode", "score", "called"])

        for row in rows:
            writer.writerow(row)
    
    del counts_matrix
    del var_names
    del cells
    del rows
    