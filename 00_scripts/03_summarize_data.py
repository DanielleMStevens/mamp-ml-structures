#!/usr/bin/env python3
"""
Summarize top-ranked confidence metrics from one structural-model output folder.

Reads uncompressed prediction directories only (extract .tar.gz archives first).
Writes one TSV of scalar summary metrics to 10_model_plots/model_stats/.

Supported layouts (auto-detected from files under --input):
  Boltz-1 / Boltz-2   confidence_*_model_*.json
  ColabFold AF2       *_scores_rank_001_*.json
  RoseTTAFold3        <pair>_summary_confidences.json  (with overall_plddt)
  AlphaFold3          <pair>_summary_confidences.json  (with fraction_disordered)

Only the top-ranked prediction is kept:
  Boltz      model_0, else the highest confidence_score
  ColabFold  rank_001
  RF3 / AF3  the pair-level summary_confidences.json (not seed-* samples)

Usage (from the repo root):
    python 00_scripts/03_summarize_data.py 08_output_fold_primary_only/boltz1
    python 00_scripts/03_summarize_data.py 09_output_fold_complex/alphafold3

The output name is inferred from the input path, e.g.
    boltz1_primary.tsv
    alphafold3_complex.tsv
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_OUT_DIR = REPO_ROOT / "10_model_plots" / "model_stats"

KNOWN_MODELS = ("boltz1", "boltz2", "rf3", "colabfold_af2", "alphafold3")
ID_COLUMNS = ("pair_id", "row_id", "source_file")
# Structure QC fields that appear in some Boltz-2 confidence JSONs.
SKIP_SCALARS = {
    "bonds_checked",
    "bonds_out_of_range",
    "chiral_centers_checked",
    "chiral_centers_flattened",
    "chiral_centers_inverted",
    "structure_checks_passed",
}

# Preferred column order per model. Extra top-level scalars are appended.
METRIC_ORDER = {
    "boltz": [
        "confidence_score",
        "ptm",
        "iptm",
        "ligand_iptm",
        "protein_iptm",
        "complex_plddt",
        "complex_iplddt",
        "complex_pde",
        "complex_ipde",
        "complex_pae",
        "complex_ipae",
        "complex_pae_unweighted",
        "complex_ipae_unweighted",
    ],
    "colabfold": ["ptm", "iptm", "max_pae", "mean_plddt"],
    "rf3": [
        "ptm",
        "iptm",
        "overall_plddt",
        "overall_pae",
        "overall_pde",
        "ranking_score",
        "has_clash",
    ],
    "alphafold3": [
        "ptm",
        "iptm",
        "ranking_score",
        "fraction_disordered",
        "has_clash",
    ],
}


def log(msg: str = "") -> None:
    print(msg, flush=True)


def resolve_path(path: str | Path) -> Path:
    p = Path(path).expanduser()
    return p if p.is_absolute() else (REPO_ROOT / p).resolve()


def iter_files(root: Path, suffix: str) -> list[Path]:
    hits: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")]
        for name in filenames:
            if name.startswith(".") or name.startswith("._"):
                continue
            if name.endswith(suffix):
                hits.append(Path(dirpath) / name)
    return sorted(hits)


def load_json(path: Path) -> dict:
    with path.open() as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"expected a JSON object in {path}")
    return data


def pair_id_from_path(path: Path, input_root: Path) -> str:
    """Prefer an r#####_* directory or filename stem as the prediction ID."""
    for part in [path.parent.name, path.stem, *path.relative_to(input_root).parts]:
        if re.match(r"^r\d+_", part):
            return part
    stem = path.stem
    for suffix in (
        "_summary_confidences",
        "_confidences",
    ):
        if stem.endswith(suffix):
            return stem[: -len(suffix)]
    m = re.match(r"^confidence_(.+)_model_\d+$", stem)
    if m:
        return m.group(1)
    m = re.match(r"^(.+)_scores_rank_\d+", stem)
    if m:
        return m.group(1)
    return path.parent.name if path.parent != input_root else stem


def row_id_from_pair(pair_id: str) -> str:
    m = re.match(r"^r0*(\d+)_", pair_id)
    return m.group(1) if m else ""


def scalar_fields(data: dict) -> dict[str, object]:
    """Keep top-level int/float/bool/None values; skip nested arrays and dicts."""
    out: dict[str, object] = {}
    for key, value in data.items():
        if key in SKIP_SCALARS:
            continue
        if isinstance(value, bool) or value is None:
            out[key] = value
        elif isinstance(value, (int, float)):
            out[key] = value
    return out


def detect_kind(input_dir: Path) -> str:
    boltz = [
        p
        for p in iter_files(input_dir, ".json")
        if p.name.startswith("confidence_")
    ]
    colab = [
        p
        for p in iter_files(input_dir, ".json")
        if "_scores_rank_001_" in p.name
    ]
    summaries = [
        p
        for p in iter_files(input_dir, ".json")
        if p.name.endswith("_summary_confidences.json")
        and "seed-" not in str(p.parent.name)
        and "seed-" not in p.name
    ]

    kinds = []
    if boltz:
        kinds.append("boltz")
    if colab:
        kinds.append("colabfold")
    if summaries:
        sample = load_json(summaries[0])
        if "overall_plddt" in sample or "overall_pae" in sample:
            kinds.append("rf3")
        else:
            kinds.append("alphafold3")

    if not kinds:
        archives = list(input_dir.rglob("*.tar.gz"))
        if archives:
            raise SystemExit(
                f"No uncompressed confidence files found under {input_dir}. "
                f"Found {len(archives)} .tar.gz archives; extract them first."
            )
        raise SystemExit(
            f"Could not detect a supported model layout under {input_dir}. "
            "Expected Boltz confidence_*.json, ColabFold *_scores_rank_001_*.json, "
            "or RF3/AF3 *_summary_confidences.json."
        )
    if len(set(kinds)) > 1:
        raise SystemExit(
            f"Multiple model layouts detected under {input_dir}: {sorted(set(kinds))}. "
            "Pass a folder for one model at a time."
        )
    return kinds[0]


def collect_boltz(input_dir: Path) -> list[tuple[Path, dict]]:
    files = [
        p
        for p in iter_files(input_dir, ".json")
        if p.name.startswith("confidence_")
    ]
    by_pair: dict[str, list[Path]] = {}
    for path in files:
        pair_id = pair_id_from_path(path, input_dir)
        by_pair.setdefault(pair_id, []).append(path)

    chosen: list[tuple[Path, dict]] = []
    for pair_id, paths in sorted(by_pair.items()):
        model0 = [p for p in paths if re.search(r"_model_0\.json$", p.name)]
        if model0:
            path = sorted(model0)[0]
            chosen.append((path, load_json(path)))
            continue
        scored = []
        for path in paths:
            data = load_json(path)
            score = data.get("confidence_score")
            scored.append((float(score) if score is not None else float("-inf"), path, data))
        scored.sort(key=lambda x: x[0], reverse=True)
        _, path, data = scored[0]
        chosen.append((path, data))
    return chosen


def collect_colabfold(input_dir: Path) -> list[tuple[Path, dict]]:
    files = [
        p
        for p in iter_files(input_dir, ".json")
        if "_scores_rank_001_" in p.name
    ]
    by_pair: dict[str, Path] = {}
    for path in files:
        pair_id = pair_id_from_path(path, input_dir)
        by_pair.setdefault(pair_id, path)
    rows = []
    for pair_id, path in sorted(by_pair.items()):
        data = load_json(path)
        plddt = data.get("plddt")
        if isinstance(plddt, list) and plddt:
            data = dict(data)
            data["mean_plddt"] = sum(float(x) for x in plddt) / len(plddt)
        rows.append((path, data))
    return rows


def collect_summary(input_dir: Path) -> list[tuple[Path, dict]]:
    files = [
        p
        for p in iter_files(input_dir, ".json")
        if p.name.endswith("_summary_confidences.json")
        and "seed-" not in p.parent.name
        and "seed-" not in p.name
    ]
    by_pair: dict[str, Path] = {}
    for path in files:
        pair_id = pair_id_from_path(path, input_dir)
        by_pair.setdefault(pair_id, path)
    return [(path, load_json(path)) for _, path in sorted(by_pair.items())]


def infer_output_name(input_dir: Path, kind: str) -> str:
    parts = [p.lower() for p in input_dir.resolve().parts]
    joined = "/".join(parts)

    model = next((name for name in KNOWN_MODELS if name in parts), None)
    if model is None:
        if kind == "boltz":
            model = "boltz"
        elif kind == "colabfold":
            model = "colabfold_af2"
        elif kind == "rf3":
            model = "rf3"
        else:
            model = "alphafold3"

    if "08_output_fold_primary_only" in joined or joined.endswith("primary") or "_primary" in joined:
        mode = "primary"
    elif "09_output_fold_complex" in joined or joined.endswith("complex") or "_complex" in joined:
        mode = "complex"
    else:
        mode = None

    return f"{model}_{mode}.tsv" if mode else f"{model}.tsv"


def metric_columns(kind: str, rows: list[dict]) -> list[str]:
    preferred = METRIC_ORDER[kind]
    seen = set()
    extra: list[str] = []
    for row in rows:
        for key in row:
            if key in ID_COLUMNS or key in seen:
                continue
            seen.add(key)
            if key not in preferred:
                extra.append(key)
    present_preferred = [k for k in preferred if k in seen]
    extra_sorted = sorted(extra)
    return present_preferred + extra_sorted


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if row.get(k) is None else row.get(k, "") for k in columns})


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Summarize top-ranked confidence metrics from one structural model."
    )
    ap.add_argument(
        "input",
        help="Uncompressed output folder for one model "
             "(e.g. 08_output_fold_primary_only/boltz1)",
    )
    ap.add_argument(
        "--out-dir",
        default=str(DEFAULT_OUT_DIR),
        help=f"Directory for the summary TSV (default: {DEFAULT_OUT_DIR.relative_to(REPO_ROOT)})",
    )
    ap.add_argument(
        "--out-name",
        default=None,
        help="Optional TSV filename; default is inferred from the input path",
    )
    args = ap.parse_args()

    input_dir = resolve_path(args.input)
    if not input_dir.is_dir():
        raise SystemExit(f"input folder not found: {input_dir}")

    out_dir = resolve_path(args.out_dir)
    kind = detect_kind(input_dir)
    log(f"Detected model layout: {kind}")
    log(f"Input: {input_dir}")

    if kind == "boltz":
        collected = collect_boltz(input_dir)
    elif kind == "colabfold":
        collected = collect_colabfold(input_dir)
    else:
        collected = collect_summary(input_dir)

    if not collected:
        raise SystemExit(f"No top-ranked confidence files found under {input_dir}")

    rows = []
    for path, data in collected:
        pair_id = pair_id_from_path(path, input_dir)
        try:
            source = str(path.relative_to(input_dir))
        except ValueError:
            source = str(path)
        rec = {
            "pair_id": pair_id,
            "row_id": row_id_from_pair(pair_id),
            "source_file": source,
        }
        rec.update(scalar_fields(data))
        if kind == "colabfold" and "mean_plddt" in data:
            rec["mean_plddt"] = round(float(data["mean_plddt"]), 4)
        rows.append(rec)

    columns = list(ID_COLUMNS) + metric_columns(kind, rows)
    out_name = args.out_name or infer_output_name(input_dir, kind)
    if not out_name.endswith(".tsv"):
        out_name += ".tsv"
    out_path = out_dir / out_name
    write_tsv(out_path, rows, columns)

    log(f"Wrote {len(rows)} predictions to {out_path}")
    log(f"Columns: {', '.join(columns)}")


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        sys.exit(0)
