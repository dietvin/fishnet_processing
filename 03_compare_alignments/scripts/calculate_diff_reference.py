import sys
import pandas as pd
import numpy as np
from tqdm import tqdm


class ComparisonFailed(Exception):
    def __init__(self, tool: str, message: str) -> None:
        self.message = message
        self.tool = tool
        super().__init__(self.message)


def calculate_nmd(a: np.ndarray, b: np.ndarray) -> float:
    total_signal_span = max(a[-1], b[-1]) - min(a[0], b[0])
    boundary_diffs = []
    for i in range(len(a)):
        diff = np.abs(a[i] - b[i])
        boundary_diffs.append(diff)

    return np.nanmean(boundary_diffs) / total_signal_span


def compare_alignments(
    a_name: str,
    a_alignment: np.ndarray,
    a_ref_start: int,
    b_name: str,
    b_alignment: np.ndarray,
    b_ref_start: int,
    expected_len: int,
    expected_ref_start: int,
    max_deviation: float = 0.05,
) -> float:
    min_len = int(expected_len * (1 - max_deviation))
    max_start_diff = int(expected_len * max_deviation)

    # Check if the length of both alignments is at least 95% of the expected length
    if a_alignment.size < min_len:
        raise ComparisonFailed(a_name, f"Alignment too short (expected alignment length {expected_len}; got {a_alignment.size}; threshold for passing: >={min_len})")
    if b_alignment.size < min_len:
        raise ComparisonFailed(b_name, f"Alignment too short (expected alignment length {expected_len}; got {b_alignment.size}; threshold for passing: >={min_len})")
    
    # Check if the alignments start roughly at the expected coordinate
    if abs(a_ref_start - expected_ref_start) >= max_start_diff:
        raise ComparisonFailed(a_name, f"Alignment start deviates too much (expected start coordinate {expected_ref_start}; got {a_ref_start}; threshold for passing: <{max_start_diff})")
    if abs(b_ref_start - expected_ref_start) >= max_start_diff:
        raise ComparisonFailed(b_name, f"Alignment start deviates too much (expected start coordinate {expected_ref_start}; got {b_ref_start}; threshold for passing: <{max_start_diff})")

    # Adjust the offset of the start on the reference sequence so the same reference positions get compared
    if a_ref_start == b_ref_start:
        offset = 0
    elif a_ref_start < b_ref_start:
        offset = b_ref_start - a_ref_start
        a_alignment = a_alignment[offset:]
    else:
        offset = a_ref_start - b_ref_start
        b_alignment = b_alignment[offset:]

    # Trim the end of the longer alignment to match the shorter one
    target_len = min(a_alignment.size, b_alignment.size)
    a_alignment = a_alignment[:target_len]
    b_alignment = b_alignment[:target_len]

    if a_alignment.size == 0:
        raise ComparisonFailed(a_name, "Trimmed alignment is empty")
    if b_alignment.size == 0:
        raise ComparisonFailed(b_name, "Trimmed alignment is empty")

    if a_alignment.size != b_alignment.size:
        raise ComparisonFailed(f"{a_name}_and_{b_name}", "Alignment length mismatch")

    nmd = calculate_nmd(a_alignment, b_alignment)
    return nmd


def main():
    in_parquet = sys.argv[1]
    success_out_parquet = sys.argv[2]
    fail_out_parquet = sys.argv[3]
    overview_out_tsv = sys.argv[4]

    data = pd.read_parquet(in_parquet)

    comps = [
        ("fishnet", "remora"),
        ("fishnet", "uncalled4"),
        ("fishnet", "f5c"),
        ("remora", "uncalled4"),
        ("remora", "f5c"),
        ("uncalled4", "f5c"),
    ]

    success = []
    fail = []
    overview = []

    for tool1, tool2 in comps:
        print(f"Starting {tool1}-{tool2}")

        n_success = 0
        n_fail = 0

        subset = data[[
            "read_id",
            "ref_start",
            "ref_len",
            f"alignment_{tool1}",
            f"ref_start_{tool1}",
            f"alignment_{tool2}",
            f"ref_start_{tool2}",
        ]]

        for row in tqdm(subset.itertuples()):
            try:
                read_id = row[1]
                a_name, a_alignment, a_ref_start = tool1, row[4], row[5]
                b_name, b_alignment, b_ref_start = tool2, row[6], row[7]
                expected_len = row[3]
                expected_ref_start = row[2]

                nmd = compare_alignments(
                    a_name, a_alignment, a_ref_start,
                    b_name, b_alignment, b_ref_start,
                    expected_len, expected_ref_start
                )
                success.append([read_id, tool1, tool2, nmd])
                n_success += 1

            except ComparisonFailed as e:
                fail.append([read_id, tool1, tool2, e.tool, e.message])
                n_fail += 1

        overview.append((tool1, tool2, n_success, n_fail))

    success = pd.DataFrame(success, columns=[
        "read_id", "tool1", "tool2", "nmd"
    ])

    fail = pd.DataFrame(fail, columns=[
        "read_id", "tool1", "tool2", "bad_alignment_by", "message"
    ])

    overview = pd.DataFrame(overview, columns=["tool1", "tool2", "n_success", "n_fail"])

    success.to_parquet(success_out_parquet)
    fail.to_parquet(fail_out_parquet)
    overview.to_csv(overview_out_tsv, sep="\t")


if __name__=="__main__":
    main()

