import pandas as pd
from TargetSizeCodon import TargetSizeCodon
import glob
from concurrent.futures import ProcessPoolExecutor

input_dir = '/home/maria/orthos/data/MultipleCodonAlignments'
gene_files= glob.glob(f'{input_dir}/*')

gene_files.remove('/home/maria/orthos/data/MultipleCodonAlignments/Michael')

zoonomia_data='/home/maria/orthos/data/overview.table.tsv'
zoonomia_df = pd.read_csv(zoonomia_data,sep='\t')


#first calculating for species with cancer data 
'''
cancer_prevalance_file = '/home/maria/orthos/data/mammalia-cancer-prevalence-data.csv'

zoo_speci = set(zoonomia_df['Species'])
mammal_meta_df = pd.read_csv(cancer_prevalance_file)
mammal_meta_df=mammal_meta_df[mammal_meta_df['Class']=='Mammalia']
canc_speci = set(mammal_meta_df['Species'])

filtered_speci= zoonomia_df[zoonomia_df['Species'].isin(canc_speci)]
extract = filtered_speci['Assembly name'].to_list()
'''



#second run, want to add species with no cancer, but soma data
#black and white colobus,cow,horse,rat,ring tailed lemur,tiger
extract_names = ['Bos taurus','Equus caballus','Panthera tigris','Lemur catta','Colobus guereza','Rattus norvegicus']
extract = zoonomia_df[zoonomia_df['Species'].isin(extract_names)]['Assembly name'].to_list()

def process_gene(gene_file):
    output_dir='/home/maria/orthos/targets'
    strand='+'
    target=TargetSizeCodon(gene_file, output_dir, strand,species_list=extract)
    target.run()

if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=15) as executor:
        executor.map(process_gene, gene_files)
        