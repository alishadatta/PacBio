#!/usr/bin/env python3
from Bio import SeqIO
from Bio.Seq import Seq

def invert_region_reverse_complement(sequence, start, end):
    """
    Invert and reverse complement the segment of the sequence between start and end positions (1-based).

    Parameters:
      sequence (str): The full sequence.
      start (int): The start position (1-based) of the region to be inverted.
      end (int): The end position (1-based) of the region to be inverted.

    Returns:
      new_sequence (str): The sequence with the specified region replaced by its reverse complement.
    """
    # Convert start position to 0-based index.
    start_idx = start - 1

    # Extract the segment to be inverted.
    segment = sequence[start_idx:end]

    # Obtain the reverse complement of the segment.
    inverted_segment = str(Seq(segment).reverse_complement())

    # Reassemble the sequence.
    new_sequence = sequence[:start_idx] + inverted_segment + sequence[end:]
    return new_sequence

def main():
    # File paths (update these paths as needed)
    input_file = "/Users/alessandrovalisi/Desktop/SV_Calling/Col-CEN/Col-CEN_Chr4_1st_step.fasta"
    output_file = "/Users/alessandrovalisi/Desktop/SV_Calling/Col-CEN/Col-CEN_Chr4_2nd_step.fasta"

    # Specify the target chromosome to modify (adjust the identifier to match your FASTA header)
    target_chromosome_id = "Chr4"  # Replace "Chr2" with the desired chromosome identifier

    # Provided inversion points (using 1-based coordinates)
    inversion_point1 = 4205029  # Replace "20479095" with the desired nucleotide position
    inversion_point2 = 10713097  # Replace "26287524" with the desired nucleotide position

    # Determine the left (smaller) and right (larger) borders
    inversion_start = min(inversion_point1, inversion_point2)
    inversion_end = max(inversion_point1, inversion_point2)

    # List to hold all (modified and unmodified) records.
    modified_records = []

    # Process each record in the multi-FASTA file.
    for record in SeqIO.parse(input_file, "fasta"):
        if record.id == target_chromosome_id:
            print(f"Modifying chromosome: {record.id}")
            original_seq = str(record.seq)
            # Apply inversion with reverse complement on the specified region.
            modified_seq = invert_region_reverse_complement(original_seq, inversion_start, inversion_end)
            record.seq = Seq(modified_seq)
        # Append each record to the list.
        modified_records.append(record)

    # Write all records (with the target chromosome modified) to the output FASTA file.
    with open(output_file, "w") as out_handle:
        SeqIO.write(modified_records, out_handle, "fasta")

    print(f"Inversion complete. Modified FASTA saved to {output_file}")

if __name__ == '__main__':
    main()
