#!/bin/bash

# Copy FASTA sequence files from outlet directories into one folder (titled: Bacteria_Meat_Seq)

cp Outlet_files/outlet*/*.fasta Bacteria_Meat_Seq/


# Add the outlet names to FASTA seq headers

for outlet in Outlet_files/outlet*; do
   for file in "$outlet"/*.fasta; do
      filename=$(basename "$file")
      outlet_name=$(basename "$outlet")

      sed "s/^>/>${outlet_name}_/" "$file"> "Bacteria_Meat_Seq/$filename"
   done
done 

