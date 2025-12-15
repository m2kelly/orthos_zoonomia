import pandas as pd
import pandas as pd
from pathlib import Path
from itertools import chain
import gzip
'''
class which inputs codon alignement file
plus list of species to save targets for (or all)
saves under each speci the target size for the gene
need to check extracting muts correctly 
'''
class TargetSizeCodon:
    def __init__(self,input_file, output_dir, strand, species_list=False):
        self.strand=strand
        self.input_line=input_file
        self.species_list = species_list
        self.output_dir = output_dir
        self.bases = ['A', 'C', 'G', 'T']
        self.complement = {'A':'T', 'C':'G', 'G':'C', 'T':'A'}
        self.trinucleotides = [a + b + c for a in self.bases for b in self.bases for c in self.bases]
        self.empty_mut_matrix = pd.DataFrame(0, index=self.trinucleotides, columns=self.bases)
        self.codon_table = {
            'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
            'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
            'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
            'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
            'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V', 'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
            'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E', 'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
            'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
            'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', 'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W'
        }

    def find_mutation_type(self, ref, alt):
        if ref in self.codon_table and alt in self.codon_table:
            return 0 if self.codon_table[ref] == self.codon_table[alt] else 1
        return -1

    def reverse_complement(self, seq):
        bases = list(seq)
        comp_bases=[]
        for base in bases:
            if base in self.complement.keys():
                comp_base = self.complement[base]
            else:
                comp_base = base
            comp_bases.append(comp_base)
        comp_seq = ''.join(comp_bases)
        return comp_seq[::-1]
    
    def apply_reverse_complement_to_exons(self, df):
        df['seq'] = df.apply(
    lambda row: 
        self.reverse_complement(row['seq']) if row['strand'] == '-' else row['seq'],
    axis=1)
        return df
    
    def generate_mutations(self, seq, trinucs, type):
        matrix = self.empty_mut_matrix.copy()
        for i in range(0, len(seq) - 2, 3): #up to and including last codon [len-3:len)
            codon = seq[i:i+3]
            if codon not in self.codon_table:
                continue
            for m in range(3):
                seq_pos = i + m
                if seq_pos==0:
                    continue
                if seq_pos >= len(seq)-1:
                    #cut off last pos as no trinuc
                    continue
                ref_base = seq[seq_pos]
                for alt in self.bases:
                    if alt == ref_base:
                        continue
                    alt_codon = list(codon)
                    alt_codon[m] = alt
                    alt_codon = ''.join(alt_codon)
                    mut_type = self.find_mutation_type(codon, alt_codon)
                    if mut_type == type:
                        context_index = trinucs[seq_pos-1] #as no trinuc for first base-so indexes off by one
                        if context_index != -1:
                            context = self.trinucleotides[context_index]
                            matrix.at[context, alt] += 1
        return matrix


    def list_trinucs_of_seq(self, seq):
        return [
            self.trinucleotides.index(seq[i-1:i+2]) if seq[i-1:i+2] in self.trinucleotides else -1
            for i in range(1, len(seq)-1)
        ]
    def make_dirs(self):
        for speci in self.species_list:
            path = Path(f'{self.output_dir}/{speci}')
            path.mkdir(parents=True, exist_ok=True)

    def run(self):
        self.make_dirs()
        with gzip.open(self.input_line, 'rt') as f_in:
            for line in f_in:
                if line[0] == '>':
                    speci = line[1:].strip()
                    
                    
                    if speci.startswith('REFERENCE'):
                        speci='REFERENCE'
                        #form /home/maria/orthos/data/MultipleCodonAlignments/ENST00000000233.ARF5.fasta.gz
                        #gene_id, gene_name =self.input_line.split("/")[-1].split(".")[:2]
                        #gene = f'{gene_id}.{gene_name}'  
                        gene=self.input_line.split("/")[-1][:-9] #remoe fasta.gz                                      
                        
                    else:
                        gene=line.split('\t')[1].strip()
                        
                        speci = speci.split('_')[1].split('\t')[0]
                        if speci not in self.species_list:
                            continue
                    path = Path(f'{self.output_dir}/{speci}')
                    path.mkdir(parents=True, exist_ok=True)
                    seq_line = next(f_in).strip()  # may raise StopIteration if file ends unexpectedly
                    seq = seq_line
                    trinucs=self.list_trinucs_of_seq(seq)
                    mut_matrix= self.generate_mutations(seq, trinucs, 1)
                    mut_matrix.to_csv(f'{self.output_dir}/{speci}/{gene}')

    def run_all_species(self):
        with gzip.open(self.input_line, 'rt') as f_in:
            for line in f_in:
                if line[0] == '>':
                    speci = line[1:]
                    
                    if speci.startswith('REFERENCE'):
                        speci='REFERENCE'
                        #form /home/maria/orthos/data/MultipleCodonAlignments/ENST00000000233.ARF5.fasta.gz
                        #gene_id, gene_name =self.input_line.split("/")[-1][:-10] #remoe fasta.gz
                        #gene = f'{gene_id}.{gene_name}'                                        
                        gene=self.input_line.split("/")[-1][:-9] #remoe fasta.gz
                    else:
                        gene=line.split('\t')[1].strip()
                        speci = speci.split('_')[1].split('\t')[0]
                    path = Path(f'{self.output_dir}/{speci}')
                    path.mkdir(parents=True, exist_ok=True)
                    seq_line = next(f_in).strip()  # may raise StopIteration if file ends unexpectedly
                    seq = seq_line
                    trinucs=self.list_trinucs_of_seq(seq)
                    mut_matrix= self.generate_mutations(seq, trinucs, 1)
                    mut_matrix.to_csv(f'{self.output_dir}/{speci}/{gene}')


#test

input_file='/home/maria/orthos/data/MultipleCodonAlignments/ENST00000000412.M6PR.fasta.gz'
output_dir='/home/maria/orthos/targets'
strand='+'
species_list=['REFERENCE','triMan1','HLaciJub2']
target=TargetSizeCodon(input_file, output_dir, strand, species_list)
target.run()


