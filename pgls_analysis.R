#install libraries once on command line
#install.packages("caper")
#install.packages("ape") 
#load libraries
library(caper)
library(ape)

# Load the phylogenetic tree
phylo_tree <- read.tree("phylogeny_tree.nwk")

# Load species data
species_data <- read.csv("species_data.csv")

# Ensure species names match between data and tree
phylo_tree$tip.label <- gsub("_", " ", phylo_tree$tip.label)  # Convert underscores if necessary
species_data$Species <- gsub("_", " ", species_data$Species)

# Convert species column to row names (required for PGLS)
rownames(species_data) <- species_data$Species

# Remove species not present in the tree
species_data <- species_data[rownames(species_data) %in% phylo_tree$tip.label, ]
phylo_tree <- drop.tip(phylo_tree, setdiff(phylo_tree$tip.label, rownames(species_data)))

# Ensure species order matches
species_data <- species_data[match(phylo_tree$tip.label, rownames(species_data)), ]


#run the pgls analysis
# Create a comparative data object for PGLS
comp_data <- comparative.data(phylo_tree, species_data, "Species")

# Run PGLS model: Does Mutational Target Size Predict Neoplasia Prevalence?
pgls_model <- pgls(NeoplasiaPrevalence ~ MutationalTargetSize, comp_data)

# Display Results
summary(pgls_model)

#check strength of phylogenetic signal
pgls_model$param["lambda"]
