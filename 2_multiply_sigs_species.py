from MultiplyTargets import MultiplyTargets 

from concurrent.futures import ProcessPoolExecutor 

from pathlib import Path 
import pandas as pd

import shutil 

  

''' 

have calculated target for all species 

-only want to calculculate the target size initally vor asubset of relevant species+ 

want to be careful about 1 to many copys  

choose species output lisr- use table to get name 

then multiply and save 

hvae ran for approx 15000 human genes-should compare with within human results 

  

#non reference species names are saved in a weird fromat, so not saving/globbing correctly 

''' 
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

#table '/home/maria/orthos/overview.table.tsv' 
#grep gorilla, elephant in table then grep scientific name in ls /home/maria/orthos/targets 

species_output = extract


def process_one_signature(args) -> str: 

    sig,speci = args 

    calc = MultiplyTargets(signature=sig, 

                            input_glob= f'/home/maria/orthos/targets/{speci}', 

                            output_dir=f'/home/maria/orthos/output/{speci}') 

                            #gene_strand_file='/home/maria/filter_transcripts/output/exon_merged_ids_strands') 

    calc.calc_for_sim() 

    return  

  

DEFAULT_SIGNATURE_LIST = [ 

    "SBS1","SBS2","SBS3","SBS4","SBS5","SBS6","SBS7a","SBS7b","SBS7c","SBS7d", 

    "SBS8","SBS9","SBS10a","SBS10b","SBS10c","SBS10d","SBS11","SBS12","SBS13","SBS14", 

    "SBS15","SBS16","SBS17a","SBS17b","SBS18","SBS19","SBS20","SBS21","SBS22a","SBS22b", 

    "SBS23","SBS24","SBS25","SBS26","SBS28","SBS29","SBS30","SBS31","SBS32","SBS33", 

    "SBS34","SBS35","SBS36","SBS37","SBS38","SBS39","SBS40a","SBS40b","SBS40c","SBS41", 

    "SBS42","SBS44","SBS84","SBS85","SBS86","SBS87","SBS88","SBS89","SBS90","SBS91", 

    "SBS92","SBS93","SBS94","SBS96","SBS97","SBS98","SBS99" 

] 

if __name__ == "__main__": 

    for speci in species_output: 

         

        print(f'mutiplying targets for {speci}') 

        args_list = [(sig, speci) for sig in DEFAULT_SIGNATURE_LIST] 

        with ProcessPoolExecutor(max_workers=15) as executor: 

            executor.map(process_one_signature, args_list) 

        #p=Path(target_dir) 

        #if p.exists() and p.is_dir(): 

            #shutil.rmtree(p) 

  