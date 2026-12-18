#!/usr/bin/env python3
"""
Simple standalone version of bofasa's extract_og_sequences.py (standard library only).

Prints the sequences of one ortholog group from bofasa results to the screen as FASTA:
  - protein ortholog groups (e.g. OG000123): proteins, or nucleotide CDSs with -n
  - domain ortholog groups (e.g. OG0000101_0): domain / inter-domain chunks

Usage:
  extract_og_sequences_simple.py -i Bofasa_Run_Results/ -p Bofasa_Prep_Results/ -g OG000123 [-n]
"""

import argparse
import os
import sys

COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def read_fasta(path, wanted=None):
    """Return {id: sequence} for the records of path (only IDs in wanted, if given)."""
    seqs, name, chunks = {}, None, []
    if not os.path.isfile(path):
        return seqs
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if name is not None and (wanted is None or name in wanted):
        seqs[name] = "".join(chunks)
    return seqs


def find_og_members(og_file, og):
    """Return [(sample, sequence ID), ...] for og, or None if og is not in the table."""
    if not os.path.isfile(og_file):
        return None
    with open(og_file) as handle:
        samples = handle.readline().rstrip("\n").split("\t")[1:]
        for line in handle:
            if line.startswith(og + "\t"):
                cells = line.rstrip("\n").split("\t")[1:]
                return [(s, x.strip()) for s, cell in zip(samples, cells) for x in cell.split(",") if x.strip()]
    return None


def mge_parents(prep_dir):
    """Extracted MGE genome -> parent genome, from Sample_MGE_Metadata.txt (if present)."""
    parents = {}
    path = os.path.join(prep_dir, "Sample_MGE_Metadata.txt")
    if os.path.isfile(path):
        with open(path) as handle:
            for i, line in enumerate(handle):
                ls = line.rstrip("\n").split("\t")
                if i > 0 and len(ls) >= 4 and ls[1] == "True" and ls[3] != "NA":
                    parents[ls[0]] = ls[3]
    return parents


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--results-dir", required=True, help="bofasa run results directory")
    parser.add_argument("-p", "--prep-dir", required=True, help="bofasa prep results directory")
    parser.add_argument("-g", "--og", required=True, help="ortholog group name")
    parser.add_argument("-n", "--nucleotide", action="store_true",
                        help="print nucleotide coding sequences (protein ortholog groups only)")
    args = parser.parse_args()

    final_dir = os.path.join(args.results_dir, "Final_Results")
    gp_dir = os.path.join(args.prep_dir, "Genome_Processing")

    og_type = "protein"
    members = find_og_members(os.path.join(final_dir, "Protein_Ortholog_Groups.tsv"), args.og)
    if members is None:
        og_type = "domain"
        members = find_og_members(os.path.join(final_dir, "Domain_Ortholog_Groups.tsv"), args.og)
    if members is None:
        sys.exit(f"Error: ortholog group {args.og} not found in {final_dir}")
    if og_type == "domain" and args.nucleotide:
        sys.exit("Error: -n is only supported for protein ortholog groups.")

    # Group the wanted sequence IDs by the file that holds them
    by_sample = {}
    for sample, seq_id in members:
        key = seq_id.split("|")[0] if og_type == "domain" else sample
        by_sample.setdefault(key, set()).add(seq_id)

    seqs = {}  # sequence ID -> sequence
    parents = mge_parents(args.prep_dir) if args.nucleotide else {}
    for sample, ids in by_sample.items():
        if og_type == "domain":
            seqs.update(read_fasta(os.path.join(args.prep_dir, "Domain_and_Interdomain_FASTAs", f"{sample}.ccds.faa"), ids))
        elif not args.nucleotide:
            seqs.update(read_fasta(os.path.join(gp_dir, "Proteomes", f"{sample}.faa"), ids))
        else:
            # BED coordinates are 1-based and inclusive; extracted MGE genomes keep the
            # coordinates of their parent genome, so use the parent's sequence for them
            genome = read_fasta(os.path.join(gp_dir, "Genomes", f"{parents.get(sample, sample)}.fna"))
            bed = os.path.join(gp_dir, "BEDs", f"{sample}.bed")
            if not os.path.isfile(bed):
                continue
            with open(bed) as handle:
                for line in handle:
                    ls = line.rstrip("\n").split("\t")
                    if len(ls) >= 4 and ls[3] in ids and ls[0] in genome:
                        nt = genome[ls[0]][int(ls[1]) - 1:int(ls[2])]
                        if len(ls) > 5 and ls[5] == "-":
                            nt = nt.translate(COMPLEMENT)[::-1]
                        seqs[ls[3]] = nt

    found = 0
    for sample, seq_id in members:
        if seq_id in seqs:
            name = seq_id if og_type == "domain" else f"{sample}|{seq_id}"
            print(f">{name}\n{seqs[seq_id]}")
            found += 1
    sys.stderr.write(f"{found} of {len(members)} sequence(s) of {og_type} ortholog group {args.og} found\n")


if __name__ == "__main__":
    main()

