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
    b_name: str,
    b_alignment: np.ndarray,
) -> float:
    if a_alignment.size != b_alignment.size:
        raise ComparisonFailed(read_id, f"{a_name}_and_{b_name}", "Alignment length mismatch")

    return calculate_nmd(a_alignment, b_alignment)


def main():
    in_parquet = sys.argv[1]
    success_out_parquet = sys.argv[2]
    fail_out_parquet = sys.argv[3]
    overview_out_tsv = sys.argv[4]

    data = pd.read_parquet(in_parquet)
    data["alignment_fishnet"] = data["alignment_fishnet"].apply(lambda x: x[4:-4])
    data["alignment_remora"] = data["alignment_remora"].apply(lambda x: x[4:-4])
    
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
            f"alignment_{tool1}",
            f"alignment_{tool2}",
        ]]

        for row in tqdm(subset.itertuples()):
            try:
                read_id = row[1]
                a_alignment = row[2]
                b_alignment = row[3]

                nmd = compare_alignments(
                    tool1,
                    a_alignment,
                    tool2,
                    b_alignment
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

