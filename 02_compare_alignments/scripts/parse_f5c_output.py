import sys
import pysam
from tqdm import tqdm

READID_IDX_QUERY = 0
START_IDX_QUERY = 2
END_IDX_QUERY = 3

READID_IDX_REF = 3
START_IDX_REF = 13
END_IDX_REF = 14

def main():
    in_path = sys.argv[1]
    out_path = sys.argv[2]
    alignment_type = sys.argv[3]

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
        current_read = line[READID_IDX_QUERY]
        alignment = [line[START_IDX_QUERY], line[END_IDX_QUERY]]

        progress = tqdm()

        for line in in_file:
            line = line.strip().split("\t")
            if line[READID_IDX_QUERY] == current_read:
                alignment.append(line[END_IDX_QUERY])
            else:
                out_file.write(
                    f"{current_read}\t{",".join(alignment)}\n"
                )
                progress.update()

                current_read = line[READID_IDX_QUERY]
                alignment = [line[START_IDX_QUERY], line[END_IDX_QUERY]]

        progress.close()


def process_reference(in_path, out_path, bam_path: str):
    bam_file = pysam.AlignmentFile(bam_path)
    read_reverse_index = {}
    for read in bam_file:
        read_reverse_index[read.query_name] = read.is_reverse

    with open(in_path, "r") as in_file, open(out_path, "w") as out_file:
        next(in_file)

        line = next(in_file).strip().split("\t")
        current_read = line[READID_IDX_REF]
        ref_seq, ref_start = line[0], line[1]
        is_reverse = read_reverse_index[current_read]

        if is_reverse:
            alignment = [line[END_IDX_REF], line[START_IDX_REF]]
        else:
            alignment = [line[START_IDX_REF], line[END_IDX_REF]]

        progress = tqdm()

        for line in in_file:
            line = line.strip().split("\t")
            if line[READID_IDX_REF] == current_read:
                if is_reverse:
                    alignment.append(line[START_IDX_REF])
                else:
                    alignment.append(line[END_IDX_REF])
            else:
                if read_reverse_index[current_read]:
                    alignment = alignment[::-1]

                ref_start = str(int(ref_start)+1) # Convert to 1-based coordinate
                out_file.write(
                    f"{current_read}\t{",".join(alignment)}\t{ref_seq}\t{ref_start}\n"
                )
                progress.update()

                current_read = line[READID_IDX_REF]
                ref_seq, ref_start = line[0], line[1]
                is_reverse = read_reverse_index[current_read]

                if is_reverse:
                    alignment = [line[END_IDX_REF], line[START_IDX_REF]]
                else:
                    alignment = [line[START_IDX_REF], line[END_IDX_REF]]

        progress.close()


if __name__=="__main__":
    main()