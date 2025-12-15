import pandas as pd
zoonomia_data='/home/maria/orthos/data/overview.table.tsv'
cancer_prevalance_file = '/home/maria/orthos/data/mammalia-cancer-prevalence-data.csv'

zoonomia_df = pd.read_csv(zoonomia_data,sep='\t')
zoo_speci = set(zoonomia_df['Species'])
mammal_meta_df = pd.read_csv(cancer_prevalance_file)
mammal_meta_df=mammal_meta_df[mammal_meta_df['Class']=='Mammalia']
canc_speci = set(mammal_meta_df['Species'])


filtered_speci= zoonomia_df[zoonomia_df['Species'].isin(canc_speci)]
assemblies_extract = set(filtered_speci['Assembly name'])
print(filtered_speci['Assembly name'].to_list())
#will start with these 88 species and run comparisons, later can alter + study more