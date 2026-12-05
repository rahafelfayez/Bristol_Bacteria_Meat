#!/bin/bash

# Make working directory 

mkdir -p Bacteria_Meat_Seq

# Copy FASTA sequence files from outlet directories into one folder

cp Outlet_files/outlet*/*.fasta Bacteria_Meat_Seq/

# Add the outlet names to FASTA seq headers

for outlet in Outlet_files/outlet*; do
   for file in "$outlet"/*.fasta; do
      filename=$(basename "$file")
      outlet_name=$(basename "$outlet")

      sed "s/^>/>${outlet_name}_/" "$file"> "Bacteria_Meat_Seq/$filename"
      done
done 

# Combine all individual FASTA files into one file for R analysis
cat Bacteria_Meat_Seq/outlet*.fasta > Bacteria_Meat_Seq/all_sequences.fasta


