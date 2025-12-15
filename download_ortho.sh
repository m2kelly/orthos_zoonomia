#codon alignments to be downloaded from zoonmia TOGA
#for each speci contains fasta files with entries for
REFERENCE and speci considering
eg
wget --no-check-certificate https://genome.senckenberg.de/download/TOGA/README.download.txt 
wget --no-check-certificate https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Primates/Gorilla_gorilla__western_gorilla__HLgorGor7/codonAlignments.fa.gz
wget --no-check-certificate https://genome.senckenberg.de/download/TOGA/human_hg38_reference/overview.table.tsv
#or other speci
#form so input speci plus group 
https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Lagomorpha/Lepus_timidus__Mountain_hare__HLlepTim1/codonAlignments.fa.gz

# to donwload one alignement
wget --no-check-certificate https://genome.senckenberg.de/download/TOGA/human_hg38_reference/MultipleCodonAlignments/ENST00000417339.CENPVL3.fasta.gz
#contains 
#can download per gene all ortho species, the speci name can is hten extracted from overview_table.tsv
#easiest to do this per gene and have file that per gene calculates all target sizes and compares across species

wget --recursive -np -nH --cut-dirs=3 \
     --no-check-certificate \
     -R "index.html*" \
     https://genome.senckenberg.de/download/TOGA/human_hg38_reference/MultipleCodonAlignments/


-r – recursive

-np – no parent (don’t go above MultipleCodonAlignments/)

-nH – don’t create a genome.senckenberg.de directory

--cut-dirs=3 – strip the leading download/TOGA/human_hg38_reference from the local path (adjust as you like)

-R "index.html*" – don’t keep the directory listing pages

#THEN LIST OF GENES IS
# /home/maria/orthos/data/MultipleCodonAlignments/Michael/list