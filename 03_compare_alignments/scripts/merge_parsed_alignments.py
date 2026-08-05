import pandas as pd
import numpy as np
import sys, os, pysam

def parse_alignment(alignment_str):
    try:
        algn = np.array([int(x) if x != "." else np.nan for x in alignment_str.split(',')])
        return algn
    except Exception:
        return pd.NA

def main():
    fishnet_path = sys.argv[1]
    remora_path = sys.argv[2]
    f5c_path = sys.argv[3]
    uncalled4_path = sys.argv[4]
    out_dir = sys.argv[5]
    alignment_type = sys.argv[6]
    if alignment_type == "reference":
        bam_path = sys.argv[7]

    is_query_alignment = alignment_type == "query"
    out_path = os.path.join(out_dir, f"{alignment_type}_alignments.parquet")


    print("Loading fishnet data...")
    if is_query_alignment:
        cols = [
            "read_id",
            "query_to_signal"
        ]
    else:
        cols = [
            "read_id",
            "ref_to_signal",
            "ref_name",
            "ref_start"
        ]
    data_fishnet = pd.read_parquet(fishnet_path)[cols]
    data_fishnet = data_fishnet.rename(columns={
        "ref_to_signal": "alignment_fishnet",
        "query_to_signal": "alignment_fishnet",
        "ref_name": "ref_name_fishnet",
        "ref_start": "ref_start_fishnet",
    })

    print("Writing fishnet read ids to file...")
    with open(os.path.join(out_dir, f"{alignment_type}_fishnet_read_ids.txt"), "w") as f:
        read_ids = data_fishnet["read_id"].tolist()
        f.write("\n".join(read_ids))


    print("Loading remora data...")
    data_remora = pd.read_csv(
        remora_path, 
        sep="\t", 
        header=None, 
        names=["read_id", "alignment_remora"] if is_query_alignment else ["read_id", "alignment_remora", "ref_name_remora", "ref_start_remora"],
        converters={"alignment_remora": parse_alignment}
    )
    data_remora = data_remora.dropna(axis=0)

    print("Writing remora read ids to file...")
    with open(os.path.join(out_dir, f"{alignment_type}_remora_read_ids.txt"), "w") as f:
        read_ids = data_remora["read_id"].tolist()
        f.write("\n".join(read_ids))

    print("Merging fishnet and remora data...")
    merged = pd.merge(data_fishnet, data_remora, how="inner", on="read_id")
    del(data_fishnet)
    del(data_remora)


    print("Loading f5c data...")
    data_f5c = pd.read_csv(
        f5c_path,
        sep="\t",
        header=None,
        names=["read_id", "alignment_f5c"] if is_query_alignment else ["read_id", "alignment_f5c", "ref_name_f5c", "ref_start_f5c"],
        converters={"alignment_f5c": parse_alignment}
    )
    data_f5c = data_f5c.dropna(axis=0)

    print("Writing f5c read ids to file...")
    with open(os.path.join(out_dir, f"{alignment_type}_f5c_read_ids.txt"), "w") as f:
        read_ids = data_f5c["read_id"].tolist()
        f.write("\n".join(read_ids))

    print("Merging f5c data...")
    merged = pd.merge(merged, data_f5c, how="inner", on="read_id")
    del(data_f5c)


    print("Loading uncalled4 data...")
    data_uncalled4 = pd.read_csv(
        uncalled4_path,
        sep="\t",
        header=None,
        names=["read_id", "alignment_uncalled4"] if is_query_alignment else ["read_id", "alignment_uncalled4", "ref_name_uncalled4", "ref_start_uncalled4"],
        converters={"alignment_uncalled4": parse_alignment}
    )
    data_uncalled4 = data_uncalled4.dropna(axis=0)

    print("Writing uncalled4 read ids to file...")
    with open(os.path.join(out_dir, f"{alignment_type}_uncalled4_read_ids.txt"), "w") as f:
        read_ids = data_uncalled4["read_id"].tolist()
        f.write("\n".join(read_ids))
    print("Merging uncalled4 data...")

    merged = pd.merge(merged, data_uncalled4, how="inner", on="read_id")
    del(data_uncalled4)


    if not is_query_alignment:
        print("Loading BAM information...")
        bam_file = pysam.AlignmentFile(bam_path)
        bam_reads = {}
        for read in bam_file:
            read_id = read.query_name
            ref_name = read.reference_name
            ref_start = read.reference_start + 1
            ref_len = read.reference_length
            strand = "+" if read.is_forward else "-"

            bam_reads[read_id] = (ref_name, ref_start, ref_len, strand)

        bam_info = pd.DataFrame(bam_reads).T.reset_index()
        bam_info.columns = ["read_id", "ref_name", "ref_start", "ref_len", "ref_strand"]

        print("Merging bam info with alignments")
        merged = bam_info.merge(merged, how="inner", on="read_id")


    print("Sorting merged data...")
    merged = merged.sort_values("read_id").reset_index(drop=True)

    print(f"Writing the merged data to: {out_path}")
    merged.to_parquet(out_path)

if __name__=="__main__":
    main()