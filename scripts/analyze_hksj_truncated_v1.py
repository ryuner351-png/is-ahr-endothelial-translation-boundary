#!/usr/bin/env python3
"""Compute modified HKSJ intervals with variance scaling truncated at q >= 1."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd
import scipy.stats as st


PROJECT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT / "results/statistical_sensitivity_v1/HKSJ_descriptive_meta_sensitivity.csv"
OUT = PROJECT / "results/statistical_sensitivity_v1"


def main() -> None:
    data = pd.read_csv(SOURCE)
    rows = []
    for _, row in data.iterrows():
        q_untruncated = float(row["Q"])
        q_truncated = max(1.0, q_untruncated)
        se_unadjusted = float(row["HKSJ_se"]) / math.sqrt(q_untruncated)
        se_truncated = se_unadjusted * math.sqrt(q_truncated)
        d = float(row["HKSJ_d"])
        df = 1.0
        tcrit = float(st.t.ppf(0.975, df))
        tstat = d / se_truncated
        rows.append(
            {
                "outcome": row["outcome"],
                "k": int(row["k"]),
                "hksj_d": d,
                "q_untruncated": q_untruncated,
                "q_truncated": q_truncated,
                "se_truncated": se_truncated,
                "ci95_low": d - tcrit * se_truncated,
                "ci95_high": d + tcrit * se_truncated,
                "t_critical_df1": tcrit,
                "p_two_sided": float(2 * st.t.sf(abs(tstat), df)),
                "note": "Modified HKSJ variance scaling max(1,q); k=2 makes intervals highly model-dependent.",
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "HKSJ_truncated_sensitivity_v1.csv", index=False)
    (OUT / "HKSJ_truncated_sensitivity_v1.json").write_text(
        json.dumps(
            {
                "analysis_id": "HKSJ_TRUNCATED_SENSITIVITY_v1",
                "source": str(SOURCE.relative_to(PROJECT)),
                "results": rows,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
