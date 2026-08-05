import sys
import pysam
from tqdm import tqdm

READID_IDX = 3
START_IDX = 13
END_IDX = 14

def main():
    in_path = sys.argv[1]
    out_path = sys.argv[2]    
    alignment_type = sys.argv[3]

    print(f"Processing: {in_path}, writing to: {out_path}")

    if alignment_type == "query":
        process_query(in_path, out_path)
    elif alignment_type == "reference":
        bam_path = sys.argv[4]
        process_reference(in_path, out_path, bam_path)
    else:
        raise Exception(f"Alignment type must be 'query' or 'reference', found '{alignment_type}'")



def process_query(in_path, out_path):
    with open(in_path, "r") as in_file, open(out_path, "w") as out_file:
        next(in_file)
        
        line = next(in_file).strip().split("\t")
        current_read = line[READID_IDX]
        alignment = [line[START_IDX], line[END_IDX]]

        progress = tqdm()

        for line in in_file:
            line = line.strip().split("\t")
            if line[READID_IDX] == current_read:
                alignment.append(line[END_IDX])
            else:
                out_file.write(
                    f"{current_read}\t{",".join(alignment)}\n"
                )
                progress.update()

                current_read = line[READID_IDX]
                alignment = [line[START_IDX], line[END_IDX]]

        progress.close()


def process_reference(in_path, out_path, bam_path: str):
    bam_file = pysam.AlignmentFile(bam_path)
    read_reverse_index = {}
    for read in bam_file:
        read_reverse_index[read.query_name] = read.is_reverse

    with open(in_path, "r") as in_file, open(out_path, "w") as out_file:
        next(in_file)
        
        line = next(in_file).strip().split("\t")
        current_read = line[READID_IDX]
        is_reversed = read_reverse_index[current_read]
        alignment = [line[START_IDX], line[END_IDX]]

        # If mapped to forward strand, the start position comes in the first row of the read
        if not is_reversed:
            current_ref_name, current_ref_start = line[0], line[1]

        progress = tqdm()

        for line in in_file:
            line = line.strip().split("\t")
            if line[READID_IDX] == current_read:
                alignment.append(line[END_IDX])
                ref_name = line[0]
                ref_start = line[1]
            else:
                # If mapped to reverse strand, the start position comes in the last row of the read
                if is_reversed:
                    current_ref_name, current_ref_start = ref_name, ref_start

                ref_start = str(int(ref_start)+1) # Convert to 1-based coordinate
                out_file.write(
                    f"{current_read}\t{",".join(alignment)}\t{current_ref_name}\t{current_ref_start}\n"
                )
                progress.update()

                current_read = line[READID_IDX]
                is_reversed = read_reverse_index[current_read]
                alignment = [line[START_IDX], line[END_IDX]]

        progress.close()



if __name__=="__main__":
    main()