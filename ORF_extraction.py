from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import SeqIO

# Load the DNA sequences from the FASTA file

sequences = list(SeqIO.parse(
    r"C:\Users\rahaf\OneDrive\Desktop\MysteryMeat\representative_sequences_rawDNA.fasta",
    "fasta"
))

# Print number of sequences and their lengths

print("Number of sequences:", len(sequences))

lengths = [len(i.seq) for i in sequences]

for seq in sequences:
    print(seq.id, len(seq.seq))

print(lengths)

# Analyze all six reading frames for each sequence and report the longest uninterrupted amino acid region

aa_sequences = []

for record in sequences:

    dna_seq = record.seq

    best_orf = ""
    best_frame = None

    print("\nSequence:", record.id)

    # Translate both DNA strands
    for strand, dna in [("+", dna_seq),
                        ("-", dna_seq.reverse_complement())]:

        # Check all three reading frames
        for frame in range(3):

            # Start translation at the selected reading frame
            frame_dna = dna[frame:]

            # Remove incomplete codons
            frame_dna = frame_dna[:len(frame_dna) // 3 * 3]

            # Translate DNA into amino acids
            protein = frame_dna.translate(table=11)

            # Split the protein at stop codons
            fragments = str(protein).split("*")

            # Find the longest uninterrupted region
            longest_in_frame = max(fragments, key=len)

            print(
                f"Frame {strand}{frame + 1}:",
                len(longest_in_frame), "amino acids"
            )

            # Compare with the longest region found so far
            if len(longest_in_frame) > len(best_orf):
                best_orf = longest_in_frame
                best_frame = f"{strand}{frame + 1}"

    # Convert the selected amino acid sequence into a Seq object
    best_protein = Seq(best_orf)

    # Create a SeqRecord
    aa_record = SeqRecord(
        best_protein,
        id=record.id,
        name=record.id,
        description=f"Longest region, frame {best_frame}"
    )

    # Add the record to the output list
    aa_sequences.append(aa_record)

# Write the translated sequences to a FASTA file
SeqIO.write(aa_sequences, "translated.fas", "fasta")

print("aa_sequences:", len(aa_sequences))

# Determine start codons
for record in sequences:
    start_codon = record.seq[:3]
    print(f"Sequence {record.id} starts with codon: {start_codon}")

# Validate complete coding sequences using bacterial genetic code table 11

from Bio.Data import CodonTable

for record in sequences:
    dna = record.seq

    start_codon = dna[:3]

    protein = str(dna.translate(table=11))
    stop_position = protein.find("*")

    print("\nSequence:", record.id)
    print("Start codon:", start_codon)
    print("Stop codon position:", stop_position)

    cds_protein = dna.translate(table=11, cds=True)
    print("CDS protein length:", len(cds_protein))

# Extract ORF's for BLAST analysis

protein_sequences = []

for record in sequences:
    dna = record.seq

    start_codon = dna[:3]
    protein = dna.translate(table=11)
    stop_position = protein.find("*")

    # Extract the ORF for BLAST analysis
    if stop_position != -1:
        orf = dna[:(stop_position + 1) * 3]
    else:
        orf = dna

    protein_sequence = orf.translate(table=11, cds=True)

    protein_record = SeqRecord(
        protein_sequence,
        id=record.id,
        description=""
    )

    protein_sequences.append(protein_record)

SeqIO.write(protein_sequences, "blast_input.fas", "fasta")

print("Number of records in list:", len(protein_sequences))
print([record.id for record in protein_sequences])