#currentlyfinding N ie #n for estimates of target size porperly scaled for math theory
import pandas as pd
import sys
import numpy as np
import csv
import glob
from pathlib import Path


  # Output filepath (need to add file)
sig  = sys.argv[1] #contaitning only sigs i want to an,lyse

#species_list1 = ["homo_sapiens", "pan_troglodytes","balaenoptera_musculus", "equus_caballus" ,"loxodonta_africana" ,"gorilla_gorilla"]
#species_list2 = ["homo_sapiens", "mus_musculus", "panthera_leo", "oryctolagus_cuniculus", "rattus_norvegicus", "canis_lupus_familiaris"]
#species_list3 = ["homo_sapiens", "procavia_capensis", "capra_hircus", "phascolarctos_cinereus", "ursus_maritimus", "panthera_tigris_altaica", "ovis_aries"]
species_list=["homo_sapiens", "gallus_gallus", "sus_scrofa", "panthera_pardus", "dasypus_novemcinctus", "taeniopygia_guttata", "callithrix_jacchus"]

signatures_no_TSB = ["SBS10d","SBS22a","SBS22b","SBS23","SBS40a","SBS40b","SBS40c","SBS42",
                    "SBS86","SBS87","SBS88","SBS89","SBS90","SBS91","SBS92","SBS93","SBS94","SBS96",
                    "SBS97","SBS98","SBS99"]
#folder directory/ with matrices of possible subs


#signature_file = f'/home/maria/target_size_mammals_gene_orthogs/signatures/COSMIC_sigs_uncollapsed/{sig}'
if sig in signatures_no_TSB:
    signature_file = f'/home/maria/target_size_mammals_gene_orthogs/signatures/COSMIC_sigs_uncollapsed_sum1/{sig}'
else:
    signature_file = f'/home/maria/target_size_mammals_gene_orthogs/signatures/TSB_signatures_scaled/{sig}'

def find_target_sizes_of_gene(gene_df, sig_df, N):
    target_df = gene_df.mul(sig_df,1) #multiplying each entry
    l_n =  np.sum(target_df.values)
    n = np.sum(gene_df.values) 
    N += n
    if n != 0: 
        x = l_n / n
    else:
        x = 0
    return x, N

# Load data
sig_df = pd.read_csv(signature_file, index_col=0)
for species in species_list:
    output_directory = f'/home/maria/target_size_mammals_gene_orthogs/output_TSB/{species}'
    gene_file_list = glob.glob(f"/home/maria/target_size_mammals_gene_orthogs/auxillary4_chicken/{species}/non_syn_target/*")

    genes = []
    target_sizes = []
    N=0
    for gene_file in gene_file_list:
        gene = gene_file[gene_file.rindex('/')+1:]
        #gene = gene_file[127:] #CHANGE
        gene_df = pd.read_csv(gene_file, index_col=0)
        target_size, N = find_target_sizes_of_gene(gene_df, sig_df, N)
        
        genes.append(gene)
        target_sizes.append(target_size)

    data = {'gene':genes, 'l_n':target_sizes}
    df = pd.DataFrame(data)
    Path(output_directory).mkdir(parents=True, exist_ok=True)
    df.to_csv(f'{output_directory}/l_{sig}', index=False, header=False)

    with open(f"{output_directory}/M_n_non_syn_muts", "w") as f:
        f.write(str(N))