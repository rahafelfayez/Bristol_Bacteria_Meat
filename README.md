Project Overview 
This project investigates bacterial sequences obtained from eight suspected food outlets in Bristol. The bacterial diversity within the samples was analyzed. Bacterial sequences were identified, and their evolutionary relationships were investigated. 
The project involved sequence processing, genetic distance calculations, k-means clustering, ORF extraction, protein identification, and phylogenetic tree construction. 

Software and Dependencies 
Bash: used for initial sequence file preparation and organization. 

Python
Biopython: used for DNA sequence processing, translation, and ORF identification. 
SeqIO: Used to read and process FASTA files. 

R
ape: Used for phylogenetic analysis and genetic distance calculations.
DECIPHER: Used for multiple sequence alignment
Biostrings: Used for biological sequence handling. 
ggplot2: Used for data visualisation. 
cluster: Used for cluster and silhouette analyses. 
phangorn: Used to construct phylogenetic tree with bootstrap analysis. 

Other tools: 
MAFFT (online tool): Used for multiple sequence alignment (MSA)
BLASTP: Used to identify the representative protein sequences. 

Parameters used: 
1. JC69 model: Used for calculating DNA genetic distances with more accuracy.
2. Number of clusters: 2-10 clusters were tested to explore different possible groupings of the sequences
3. WAG model: Used for protein-based phylogenetic analyses.
4. Bootstrap replicates: 500 replicates were used to assess branch support
   
How to Run the Analysis
1. Sequence preparation (prepare_seq_data.sh)
   The raw FASTA files from the eight outlets were organised and prepared in Bash.

2. Genetic distance analysis and clustering (bacterial_sequence_clustering.Rmd)
   Pairwise genetic distances were calculated, followed by Principal Coordinates Analysis (PCoA) to visualise sequence similarities. K-means clustering was used to group similar sequences, and silhouette analysis was used to determine the optimal number of clusters. Representative sequences were then selected and extracted from each cluster.
 
3. ORF extraction (ORF_extraction.py)
   The representative DNA sequences were processed using Biopython to identify open reading frames (ORFs) and translate them into protein sequences.

5. Bacterial sequence identification via BLASTP
   The extracted protein sequences were compared against a protein database using BLASTP to identify their likely bacterial identities.
   
7. Pyhlogenetic tree construction (phylo_tree_construction.Rmd)
   The representative protein sequences were aligned using MAFFT. A phylogenetic tree was constructed using the WAG substitution model and rooted using an outgroup. Bootstrap analysis with 500 replicates was performed to assess branch support. The final tree was visualised with tip colours representing bacterial phyla.
   





