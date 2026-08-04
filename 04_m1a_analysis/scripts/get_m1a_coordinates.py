import re, sys, os, pysam


def parse_singleseq_fasta(path: str) -> str:
    """
    Returns the sequence from a fasta file that contains only 
    a single sequence.
    """
    fa = pysam.FastaFile(path)
    seq_name = fa.references[0] # Only a single seq in the fasta
    seq = fa.fetch(seq_name).replace("U", "T")
    return seq


def parse_bed(path: str) -> dict[str, (int, int)]:
    """
    Parses the start and end coordinates for the 
    COX1, COX2 and COX3 genes on chrM into a dict. 
    """
    d = {}
    with open(path, "r") as f:
        for line in f:
            line = line.strip().split("\t")
            gene = line[3]
            start = int(line[1])
            end = int(line[2])

            d[gene] = (start, end)
    return d


def m1a_from_oligo_seq(
    oligo_seq: str
) -> int:
    """
    Extracts m1A coordinate from a provided oligo sequence,
    considering that the center base corresponds to the m1A site.

    Returns the **1-based** coordinate on the oligo sequence.
    """
    if len(oligo_seq) % 2 == 0:
        raise Exception("Expected a sequence with a clear center base. Found an even number of bases.")
    
    center_idx = len(oligo_seq) // 2
    center_base = oligo_seq[center_idx]
    
    if center_base.upper() != "A":
        raise Exception(f"Expected A at center base, but found {center_base}.")
    
    return center_idx + 1 # Adjust to 1-based (SAM-style) coordinate


def m1a_from_chrm_seq(
    chrm_seq: str,
    chrm_cox_gene_start: int,
    chrm_cox_gene_end: int,
    oligo_seq: str,
    oligo_m1a_site: int
) -> int:
    """
    Extracts the m1A coordinate from the chrM sequence.

    Identifies the m1A coordinate based on the 6mer around the
    m1A site in the oligo. It searches the chrM sequence inside
    the given Cox gene coordinates for this 7mer to identify the
    context used in the oligos. 

    Returns the **1-based** coordinate on chrM.
    """
    oligo_m1a_site -= 1 # Readjust to 0-based index
    target_7mer = oligo_seq[oligo_m1a_site-3 : oligo_m1a_site+4]

    occurences = [m.start() for m in re.finditer(target_7mer, chrm_seq) if m.start() > chrm_cox_gene_start and m.start() <= chrm_cox_gene_end]

    if len(occurences) == 0:
        raise Exception(f"7mer {target_7mer} does not occur in gene sequence.")
    if len(occurences) > 1:
        raise Exception(f"7mer {target_7mer} occurs more than once in the gene.")
    
    occurence_start = occurences[0]
    center_idx = occurence_start + 3

    if chrm_seq[center_idx].upper() != "A":
        raise Exception(f"Identified m1A site at 0-based index {center_idx} is not an A site, but {chrm_seq[center_idx]}.")

    return center_idx + 1 # Adjust to 1-based (SAM-style) coordinate


def find_shared_sequence_len(
    chrm_seq: str,
    chrm_m1a_site: int,
    oligo_mod_seq: str,
    oligo_mod_m1a_site: int,
    oligo_unmod_seq: str,
    oligo_unmod_m1a_site: int,
) -> int:
    """
    Returns the symmetrical half-window size around the m1A site where the sequence is the same
    around the m1A site on chrM, the unmodified oligo and the modified oligo. 
    """
    # Readjust to 0-based index
    chrm_m1a_site -= 1
    oligo_mod_m1a_site -= 1
    oligo_unmod_m1a_site -= 1

    current_distance = 1

    while True:
        # Check if the sequences are the same on the left
        base_chrm = chrm_seq[chrm_m1a_site - current_distance]
        base_oligo_mod = oligo_mod_seq[oligo_mod_m1a_site - current_distance]
        base_oligo_unmod = oligo_unmod_seq[oligo_unmod_m1a_site - current_distance]
        
        if not (base_chrm == base_oligo_mod == base_oligo_unmod):
            return current_distance - 1
        
        # Check if the sequences are the same on the right
        base_chrm = chrm_seq[chrm_m1a_site + current_distance]
        base_oligo_mod = oligo_mod_seq[oligo_mod_m1a_site + current_distance]
        base_oligo_unmod = oligo_unmod_seq[oligo_unmod_m1a_site + current_distance]
        
        if not (base_chrm == base_oligo_mod == base_oligo_unmod):
            return current_distance - 1

        current_distance += 1


def main():
    CHRM_REF_DIR = sys.argv[1]
    OLIGO_REF_DIR = sys.argv[2]
    OUT_FILE = sys.argv[3]
    BUFFER_SIZE = int(sys.argv[4])


    # Fasta containing only chrM sequence
    chrm_seq = parse_singleseq_fasta(os.path.join(CHRM_REF_DIR, "GRCh38_chrM.fa"))
    # Bed containing only the Cox1, Cox2 and Cox3 coordinates on chrM
    chrm_annot = parse_bed(os.path.join(CHRM_REF_DIR, "GRCh38_annot.bed"))


    cox1_oligo_mod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "mod_cox1_ref.fa"))
    cox1_oligo_mod_m1a = m1a_from_oligo_seq(cox1_oligo_mod_seq)
    cox1_oligo_unmod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "unmod_cox1_ref.fa"))
    cox1_oligo_unmod_m1a = m1a_from_oligo_seq(cox1_oligo_unmod_seq)

    cox2_oligo_mod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "mod_cox2_ref.fa"))
    cox2_oligo_mod_m1a = m1a_from_oligo_seq(cox2_oligo_mod_seq)
    cox2_oligo_unmod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "unmod_cox2_ref.fa"))
    cox2_oligo_unmod_m1a = m1a_from_oligo_seq(cox2_oligo_unmod_seq)

    cox3_oligo_mod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "mod_cox3_ref.fa"))
    cox3_oligo_mod_m1a = m1a_from_oligo_seq(cox3_oligo_mod_seq)
    cox3_oligo_unmod_seq = parse_singleseq_fasta(os.path.join(OLIGO_REF_DIR, "unmod_cox3_ref.fa"))
    cox3_oligo_unmod_m1a = m1a_from_oligo_seq(cox3_oligo_unmod_seq)


    if not (cox1_oligo_mod_m1a == cox2_oligo_mod_m1a == cox3_oligo_mod_m1a):
        raise Exception("m1A site differs between the modified oligos.")
    oligo_mod_m1a = cox1_oligo_mod_m1a

    if not (cox1_oligo_unmod_m1a == cox2_oligo_unmod_m1a == cox3_oligo_unmod_m1a):
        raise Exception("m1A site differs between the unmodified oligos.")
    oligo_unmod_m1a = cox1_oligo_unmod_m1a


    cox1_chrm_m1a = m1a_from_chrm_seq(
        chrm_seq,
        chrm_annot["COX1"][0],
        chrm_annot["COX1"][1],
        cox1_oligo_mod_seq,
        cox1_oligo_mod_m1a
    )

    cox2_chrm_m1a = m1a_from_chrm_seq(
        chrm_seq,
        chrm_annot["COX2"][0],
        chrm_annot["COX2"][1],
        cox2_oligo_mod_seq,
        cox2_oligo_mod_m1a
    )

    cox3_chrm_m1a = m1a_from_chrm_seq(
        chrm_seq,
        chrm_annot["COX3"][0],
        chrm_annot["COX3"][1],
        cox3_oligo_mod_seq,
        cox3_oligo_mod_m1a
    )

    cox1_half_size = find_shared_sequence_len(
        chrm_seq,
        cox1_chrm_m1a,
        cox1_oligo_mod_seq,
        cox1_oligo_mod_m1a,
        cox1_oligo_unmod_seq,
        cox1_oligo_unmod_m1a,
    )

    cox2_half_size = find_shared_sequence_len(
        chrm_seq,
        cox2_chrm_m1a,
        cox2_oligo_mod_seq,
        cox2_oligo_mod_m1a,
        cox2_oligo_unmod_seq,
        cox2_oligo_unmod_m1a,
    )

    cox3_half_size = find_shared_sequence_len(
        chrm_seq,
        cox3_chrm_m1a,
        cox3_oligo_mod_seq,
        cox3_oligo_mod_m1a,
        cox3_oligo_unmod_seq,
        cox3_oligo_unmod_m1a,
    )

    with open(OUT_FILE, "w") as f:
        lines = [
            f"cox1_chrM_site={cox1_chrm_m1a}",
            f"cox2_chrM_site={cox2_chrm_m1a}",
            f"cox3_chrM_site={cox3_chrm_m1a}",
            f"oligo_mod_site={oligo_mod_m1a}",
            f"oligo_unmod_site={oligo_unmod_m1a}",
        ]
        f.write("\n".join(lines))


if __name__=="__main__":
    main()