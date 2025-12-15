from Bio import Phylo
from io import StringIO
import itertools
import pandas as pd
pd.set_option("display.precision", 30)
#use http://www.timetree.org/ to get nerwick files
# Newick tree string
newick_tree = "((((Panthera_leo:74.25000000,Equus_caballus:74.25000000)'14':1.75000000,Balaenoptera_musculus:76.00000000)'13':18.00000000,((Oryctolagus_cuniculus:78.97061000,(Rattus_norvegicus:11.64917000,Mus_musculus:11.64917000)'25':67.32144000)'37':8.22939000,(Gorilla_gorilla:8.60000000,(Homo_sapiens:6.40000000,Pan_troglodytes:6.36964667)'36':2.20000000)'35':78.60000000)'34':6.80000000)'43':5.18870000,Loxodonta_africana:99.18870000);"
newick_tree_germline = "((Capra_hircus:94.00000000,(Mus_musculus:87.20000000,(Homo_sapiens:6.40000000,Pan_troglodytes:6.36964667)'14':80.80000000)'13':6.80000000)'25':5.18870000,Procavia_capensis:99.18870000);"
# Parse the Newick tree
tree = Phylo.read(StringIO(newick_tree), "newick")
print(tree)
#Phylo.draw(tree)

# Get list of species (terminal nodes)
species = [term.name for term in tree.get_terminals()]



distance = []
for specie in species:
    dist = tree.distance(specie, 'Homo_sapiens')
    distance.append(dist)
print(distance)
dict = {'species':species,'distance_to_human':distance}
df = pd.DataFrame(dict)
df=df.set_index('species')



sceintific_dict = {'Homo_sapiens':'human',
                   'Mus_musculus':'mouse',
                    'Panthera_leo':'lion',
                    'Oryctolagus_cuniculus':'rabbit',
                    'Rattus_norvegicus':'brown_rat',
                    'Canis_lupus_familiaris':'dog', 
                    'Pan_troglodytes':'chimp',
                    'Equus_caballus':'horse',
                    'Loxodonta_africana':'elephant', 
                    'Gorilla_gorilla':'gorilla',
                    'Balaenoptera_musculus':'blue_whale',
                    'Procavia_capensis':'hyrax',
                    'Capra_hircus': 'goat',
                    'Panthera_tigris_altaica':'tiger',
                    'Ursus_maritimus':'polar bear',
                    'Ovis_aries':'sheep',
                    'Phascolarctos_cinereus':'koala'}
#animal_df = df.rename(columns = sceintific_dict)
animal_df = df.rename(sceintific_dict)
animal_df.to_csv('/home/maria/target_size_mammals_gene_orthogs/output/evolutionary_dist_from_human')

#need to modulate by the germline yearly mutation rate calculated in 
#evolution of the germline mutation rate across vertebrates




germline_rate_file = '/home/maria/target_size_mammals_gene_orthogs/data_general/mut_rate_vertebrates.csv'
germline_rate_raw_df = pd.read_csv(germline_rate_file, delimiter='\t', skiprows=1, index_col=0)
germline_rate_df = germline_rate_raw_df[germline_rate_raw_df.index.isin(sceintific_dict.keys())]

newick_tree_germline = "((Capra_hircus:94.00000000,(Mus_musculus:87.20000000,(Homo_sapiens:6.40000000,Pan_troglodytes:6.36964667)'14':80.80000000)'13':6.80000000)'25':5.18870000,Procavia_capensis:99.18870000);"
# Parse the Newick tree
tree_germline = Phylo.read(StringIO(newick_tree_germline), "newick")
print(tree_germline)
#Phylo.draw(tree)

# Get list of species (terminal nodes)
species_germline = [term.name for term in tree_germline.get_terminals()]


distance = []
for specie in species_germline:
    
    dist = tree_germline.distance(specie, 'Homo_sapiens')
    distance.append(dist)
print(distance)
dict = {'species':species_germline,'distance_to_human':distance}
germline_df = pd.DataFrame(dict)
germline_df=germline_df.set_index('species')

merged_df = germline_df.join(germline_rate_df['Modeled rate per year (m_yearly_modeled)'])
scaled_distance= merged_df['distance_to_human']*merged_df['Modeled rate per year (m_yearly_modeled)']
merged_df['scaled_distance'] = scaled_distance
scaled_df = merged_df.rename(sceintific_dict)

print(scaled_df['scaled_distance'])
scaled_df.to_csv('/home/maria/target_size_mammals_gene_orthogs/output/scaled_evolutionary_dist_from_human')
