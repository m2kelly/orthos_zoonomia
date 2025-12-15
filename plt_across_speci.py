#notebook was crashing 
import pandas as pd
import glob

#function defintions:
def extract_avg_l_per_sig_all_from_gene_list(file_path, species, gene_list):
    #looking at current human 
    files_list = glob.glob(f'{file_path}*')
    unnamed_file = f'{file_path}l_Unnamed: 0'
    if unnamed_file in files_list:
        files_list.remove(f'{file_path}l_Unnamed: 0')
    files_list.remove(f'{file_path}M_n_non_syn_muts')

    l = []
    signature = []

    for l_file in files_list:
        
        l_df = pd.read_csv(l_file, sep=',', names=['gene','l'])
        l_df['gene_id'] = l_df['gene'].apply(lambda x: x.split('.')[0])
        intersect_l_df = l_df[l_df['gene_id'].isin(gene_list)]
        
        mean_l = intersect_l_df['l'].mean()
        l.append(mean_l)

        signature_name = l_file[l_file.rindex('_')+1:]
        signature.append(signature_name)
         

    #per signature, should only consider the driver cancer genes where signature is present? 
    #dict = {'signature': signature, 'l_c':l_c, 'l_nc': l_nc}
    dict = {'signature': signature, f'l_{species}':l}
    results = pd.DataFrame(dict)
    results.sort_values(f'l_{species}', ascending=False, inplace=True)
    return results



#load table with scientific and common names
zoonomia_data='/home/maria/orthos/data/overview.table.tsv'
cancer_prevalance_file = '/home/maria/orthos/data/mammalia-cancer-prevalence-data.csv'

zoonomia_df = pd.read_csv(zoonomia_data,sep='\t')
zoo_speci = set(zoonomia_df['Species'])
mammal_meta_df = pd.read_csv(cancer_prevalance_file)
mammal_meta_df=mammal_meta_df[mammal_meta_df['Class']=='Mammalia']
canc_speci = set(mammal_meta_df['Species'])


filtered_speci= zoonomia_df[zoonomia_df['Species'].isin(canc_speci)]
filtered_speci['filepath'] = filtered_speci['Assembly name'].apply(lambda x :f'/home/maria/orthos/output/{x}/' )


# Extract the dataframes for each species
species_genes_dfs = {}
for idx,row in filtered_speci.iterrows():
    try:
        l_df = pd.read_csv(f"{row['filepath']}l_SBS1", sep=',', header=None, index_col = 0  )
        genes = l_df.index.to_list()
        genes_filt = [gene.split('.')[0] for gene in genes]
        species_genes_dfs[row['Species']] = genes_filt
    except:
        continue
    

# Get the intersection of all gene lists
common_genes = set.intersection(*map(set, species_genes_dfs.values()))

#strip numbers from end of genes 
# Convert back to a list (optional)
common_genes = list(common_genes)
print(f'number of common genes = {len(common_genes)}')
print(common_genes)

#extract species df, using same genes for all species
species_dfs = {}
for idx,row in filtered_speci.iterrows():
    species_dfs[row['Species']] = extract_avg_l_per_sig_all_from_gene_list(row['filepath'], row['Species'],common_genes).set_index('signature')
    
merged_df = pd.concat(species_dfs.values(),axis=1)

print(merged_df)