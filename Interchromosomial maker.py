#!/usr/bin/env python3
import os
from Bio import SeqIO
from Bio.Seq import Seq

def get_user_input():
    print("\n=== Chromosome Rearrangement Simulator ===")
    print("Available modification types:\n1. Interchromosomal translocation")
    choice = input("Which kind of chromosome modification? (Enter number): ")

    if choice.strip() == "1":
        mod_type = "interchromosomal"

        donor_chr = input("Which chromosome is the donor? (e.g., Chr1): ").strip()
        donor_start = int(input("Start position on donor chromosome: "))
        donor_end = int(input("End position on donor chromosome: "))

        receiver_chr = input("Which chromosome is the receiver? (e.g., Chr3): ").strip()
        receiver_start = int(input("Start position on receiver chromosome: "))
        receiver_end = int(input("End position on receiver chromosome: "))

        return {
            "type": mod_type,
            "donor": (donor_chr, donor_start, donor_end),
            "receiver": (receiver_chr, receiver_start, receiver_end)
        }
    else:
        raise NotImplementedError("Only interchromosomal translocations are implemented.")

def perform_interchromosomal_translocation(records_dict, donor_info, receiver_info):
    donor_chr, d_start, d_end = donor_info
    receiver_chr, r_start, r_end = receiver_info

    donor_seq = records_dict[donor_chr].seq
    receiver_seq = records_dict[receiver_chr].seq

    d_start0, d_end0 = d_start - 1, d_end
    r_start0, r_end0 = r_start - 1, r_end

    donor_fragment = donor_seq[d_start0:d_end0]
    receiver_fragment = receiver_seq[r_start0:r_end0]

    new_donor_seq = donor_seq[:d_start0] + receiver_fragment + donor_seq[d_end0:]
    new_receiver_seq = receiver_seq[:r_start0] + donor_fragment + receiver_seq[r_end0:]

    records_dict[donor_chr].seq = new_donor_seq
    records_dict[receiver_chr].seq = new_receiver_seq

def main():
    input_fasta = input("Path to input FASTA file: ").strip()

    # Auto-generate output filename
    base, ext = os.path.splitext(input_fasta)
    output_fasta = f"{base}_output1{ext}"

    records_dict = {rec.id: rec for rec in SeqIO.parse(input_fasta, "fasta")}
    rearrangement = get_user_input()

    if rearrangement["type"] == "interchromosomal":
        perform_interchromosomal_translocation(
            records_dict,
            rearrangement["donor"],
            rearrangement["receiver"]
        )

    with open(output_fasta, "w") as out_fh:
        SeqIO.write(records_dict.values(), out_fh, "fasta")

    print(f"\n✅ Rearranged genome written to: {output_fasta}")

if __name__ == "__main__":
    main()
