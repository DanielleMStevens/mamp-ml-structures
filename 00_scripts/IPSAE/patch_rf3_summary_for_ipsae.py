#!/usr/bin/env python3
"""Patch RF3 summary_confidences.json so DunbrackLab IPSAE's AF3 parser can run.

RF3 summaries expose overall iptm but not chain_pair_iptm. IPSAE only uses that
matrix for ipTM_af columns; the plotted metric is ipSAE from the PAE matrix.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(f"Usage: {sys.argv[0]} <src_summary.json> <dest_summary.json>")
    src = Path(sys.argv[1])
    dest = Path(sys.argv[2])
    data = json.loads(src.read_text())
    iptm = float(data.get("iptm") or 0.0)
    data["chain_pair_iptm"] = [[0.0, iptm], [iptm, 0.0]]
    dest.write_text(json.dumps(data))


if __name__ == "__main__":
    main()
