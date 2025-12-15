import subprocess
import os


import pandas as pd

species_table_file='/home/maria/orthos/overview.table.tsv'
species_df = pd.read_csv(species_table_file,sep='\t')
print(set(species_df['Species']))
print(species_df[species_df['Species']=='Acinonyx jubatus'].values)
print(species_df.columns)
BASE_URL = "https://genome.senckenberg.de/download/TOGA/human_hg38_reference"


#extract from speci table
#to run for different inputted speci names (in scientific form eg Gorilla gorilla)
def make_toga_url(row):
    base = "https://genome.senckenberg.de/download/TOGA/human_hg38_reference"

    # Extract values
    species = row["Species"].replace(" ", "_")
    common = row["Common name"].replace(" ", "_")
    assembly = row["Assembly name"]

    # Build species directory
    species_dir = f"{species}__{common}__{assembly}"

    # Determine higher taxon (e.g., "Primates") from lineage
    tax_lineage = row["Taxonomic Lineage"]
    order = tax_lineage.split(";")[5].strip()   # Mammalia; Theria; Eutheria; Boreoeutheria; Euarchontoglires; Primates
    
    # Build full URL
    url = f"{base}/{order}/{species_dir}/codonAlignments.fa.gz"
    return url


species_df['urls']= species_df.apply(lambda row: make_toga_url(row),axis=1)
print(species_df['urls'])
'''
species_paths = [
    "Primates/Gorilla_gorilla__western_gorilla__HLgorGor7",
    "Lagomorpha/Lepus_timidus__Mountain_hare__HLlepTim1",
    # add more species here...
]

output_dir = "toga_downloads"
os.makedirs(output_dir, exist_ok=True)

for sp in species_paths:
    url = f"{BASE_URL}/{sp}/codonAlignments.fa.gz"
    outfile = os.path.join(output_dir, sp.replace("/", "_") + "_codonAlignments.fa.gz")

    print(f"Downloading {url}...")
    cmd = ["wget", "--no-check-certificate", "-O", outfile, url]
    #subprocess.run(cmd)
'''