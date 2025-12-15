#generating all possible subs for df
#input file, dictionary with {gene:[exonseq1, exonseq2, exonse3, ..], ...}
#output: df with gene:mut_matrix(as list of lists)
from pathlib import Path
import pandas as pd
from collections import Counter
import multiprocessing as mp
import sys

species = sys.argv[1]
#usage, input is gene, geneid, strand , seq, with all exons on untranscribed/coding strand
# remove TEST LATER
exon_file = f'/home/maria/target_size_mammals_gene_orthogs/data4_chicken/{species}_exons_with_sequences.bed'

#output
output_path = f'/home/maria/target_size_mammals_gene_orthogs/auxillary4_chicken/{species}/'

#
#functions required for finding subs
bases = ['A', 'C', 'G', 'T']
trinucleotides = [a + b + c for a in bases for b in bases for c in bases]
complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
collapsed_trinuc = [a + b + c for a in bases for b in ['C','T'] for c in bases]

total_counts = Counter({tri: 0 for tri in trinucleotides})
empty_mut_matrix = pd.DataFrame(0, index=trinucleotides, columns=bases)


#define the codon-to-amino acid mapping
codon_table = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_',
    'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W'
}

#function to check what type of mutation has occured
def find_mutation_type(original_codon, mutated_codon):
    # Translate both codons using the codon table
    if (original_codon in codon_table) and (mutated_codon in codon_table):
        original_aa = codon_table.get(original_codon)
        mutated_aa = codon_table.get(mutated_codon)
        if original_aa == mutated_aa:
            type = 0  #mutatoin is syn
        else:
            type = 1 #mutation is non-syn
            '''
        elif mutated_aa == '_':
            type = 2 #2 is a nonsense mutation here
        else:
            type = 3 #3 is a missense mutation 
    '''
            
    else:
        type = "not a valid codon"
    return type


#editted to extract missense mutations only
#function caling the subsitutins for one row of exons, assuming have flanks
def generate_mutations(seq, mut_matrix):
    k = len(seq)
    non_syn_sites = 0
    #the exon sequences extracted include the flanking regions from introns, 
    # we do not allow mutations in these flanking regions, and do not start codons here  
    # start of first codon comes from the annotated start position
    for i in range(1,k):
        mod =  (i) % 3  #gives 0, 1, or 2: to give position of base in codon
        codon_start = i - mod  # Starting index of the codon
        ref_codon = seq[codon_start:codon_start+3]
        ref_trinucleotide = seq[i-1:i+2] 
        
        if (ref_codon in trinucleotides) and (ref_trinucleotide in trinucleotides):
            
            og_nuc = seq[i]
            
            possible_muts = ['A', 'C', 'G', 'T']
            possible_muts.remove(og_nuc) 
            site_count = 0 
            for alt in possible_muts:
                
                # find mutation type
                if mod == 0:
                    alt_codon =  alt + ref_codon[1] + ref_codon[2]
                elif mod == 1:
                    alt_codon = ref_codon[0] + alt + ref_codon[2]
                elif mod == 2:
                    alt_codon = ref_codon[0] + ref_codon[1] + alt

                type = find_mutation_type(ref_codon, alt_codon)
                
                if type == 1: #mut is non-syn
                    mut_matrix[alt].loc[ref_trinucleotide] += 1
                    site_count +=1
            if site_count != 0: #atleast one of the muts at this site is non_syn
                non_syn_sites +=1


    return mut_matrix, non_syn_sites

def process_species(species_df, total_counts):
    L=0
    for gene, row in species_df.iterrows():
        sequence = row['seq']
        gene_matrix = empty_mut_matrix.copy()
        gene_matrix, non_syn_sites = generate_mutations(sequence, gene_matrix)
        L =+ non_syn_sites
        #also finding the 3 mer count of target
        counts = Counter(tri for i in range(len(sequence) - 2) if (tri := sequence[i:i+3]) in trinucleotides)
    
        # Accumulate counts across all chromosomes
        total_counts.update(counts)
        matrix_directory = f'{output_path}non_syn_target'
        Path(matrix_directory).mkdir(parents=True, exist_ok=True)
        gene_matrix.to_csv(f'{output_path}non_syn_target/{gene}')
    counts_df = pd.DataFrame.from_dict(total_counts, orient='index', columns=['count'])
    counts_df.index.name = 'trinucleotide'
    
    counts_df.to_csv(f'{output_path}3_mer_counts_collapsed')
    with open(f"{output_path}L_non_syn_sites", "w") as f:
        f.write(str(L))
    return 



#or could input system arguments of gene file for each gene then export to speed up the porcess dramtically 
species_df = pd.read_csv(exon_file, sep='\t', index_col = 'gene', header=None, names=['gene', 'id', 'strand', 'seq'])

process_species(species_df, total_counts)
