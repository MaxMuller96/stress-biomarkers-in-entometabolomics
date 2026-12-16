#!/usr/bin/env python3
"""
Robustness analysis for Stressbiomarkers_insects.py

Runs the extraction script repeatedly with different tokenization/fuzzy parameters,
compares predictions against a gold-standard file, and writes ROC points + summary.

Expected gold CSV columns:
- pdf
- metabolite

Optional gold CSV columns:
- compound_name (preferred display name in per-PDF FN output)

Matching is done case-insensitively and uses the first InChIKey block (up to the
first hyphen, max 14 chars) when available in predictions, otherwise metabolite name.
"""

import argparse
import itertools
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Set, Tuple

import pandas as pd
from Stressbiomarkers_insects import (
    PDF_DIR as DEFAULT_PDF_DIR,
    HMDB_PATH as DEFAULT_HMDB_PATH,
    TAXON_PATH as DEFAULT_TAXON_PATH,
)


@dataclass(frozen=True)
class RunConfig:
    max_n: int
    token_min_len: int
    fuzzy_threshold: int
    fuzzy_len_diff_ratio: float
    fuzzy_min_len: int
    fuzzy_max_len: int
    fuzzy_k: int
    fuzzy_m: int


def parse_int_list(s: str) -> List[int]:
    return [int(x.strip()) for x in s.split(",") if x.strip()]


def parse_float_list(s: str) -> List[float]:
    return [float(x.strip()) for x in s.split(",") if x.strip()]


def read_gold_table(path: Path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix.lower() in ('.xlsx', '.xls'):
        return pd.read_excel(path, dtype=str)
    return pd.read_csv(path, sep=';', encoding='utf-8-sig')


def load_gold(gold_csv: Path) -> Dict[str, Set[str]]:
    df = read_gold_table(gold_csv)
    required = {"pdf", "metabolite"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Gold CSV is missing required columns: {sorted(missing)}")

    gold: Dict[str, Set[str]] = {}
    for _, row in df.iterrows():
        pdf = str(row["pdf"]).strip()
        met = normalize_gold_match_value(row["metabolite"])
        if not pdf or not met:
            continue
        gold.setdefault(pdf, set()).add(met)
    return gold


def load_gold_details(gold_csv: Path) -> Dict[str, Dict[str, Set[str]]]:
    df = read_gold_table(gold_csv)
    required = {"pdf", "metabolite"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Gold CSV is missing required columns: {sorted(missing)}")

    details: Dict[str, Dict[str, Set[str]]] = {}
    for _, row in df.iterrows():
        pdf = str(row["pdf"]).strip()
        raw_met = str(row["metabolite"]).strip()
        compound_name = str(row.get("compound_name", "")).strip()
        display_name = compound_name or raw_met
        key = normalize_gold_match_value(row["metabolite"])

        if not pdf or not key or not display_name:
            continue

        if pdf not in details:
            details[pdf] = {}
        details[pdf].setdefault(key, set()).add(display_name)

    return details


def normalize_prediction_value(v: object) -> str:
    if v is None:
        return ""
    s = str(v).strip()
    if not s or s.lower() == "nan":
        return ""
    return s.lower()


def normalize_inchikey_first_block(v: object) -> str:
    s = normalize_prediction_value(v)
    if not s:
        return ""
    return s.split("-", 1)[0][:14]


def is_inchikey_like(v: object) -> bool:
    s = normalize_prediction_value(v)
    if not s:
        return False
    compact = s.replace("-", "")
    return compact.isalpha() and len(compact) in {14, 25}


def normalize_gold_match_value(v: object) -> str:
    s = normalize_prediction_value(v)
    if not s:
        return ""
    if is_inchikey_like(s):
        return normalize_inchikey_first_block(s)
    return s


def load_predictions(output_xlsx: Path) -> Dict[str, Set[str]]:
    df = pd.read_excel(output_xlsx)
    required_any = [("InChIKey", "Metabolite name")]
    if not all(any(c in df.columns for c in group) for group in required_any):
        raise ValueError(
            "Prediction output must contain at least one of InChIKey or Metabolite name columns."
        )
    if "DOI references" not in df.columns:
        raise ValueError(
            "Prediction output is missing 'DOI references'. Please update Stressbiomarkers_insects.py to include it in results."
        )

    preds: Dict[str, Set[str]] = {}
    for _, row in df.iterrows():
        pdf = str(row.get("DOI references", "")).strip()
        if not pdf:
            continue

        inchikey = normalize_inchikey_first_block(row.get("InChIKey", ""))
        name = normalize_prediction_value(row.get("Metabolite name", ""))
        key = inchikey or name
        if not key:
            continue

        preds.setdefault(pdf, set()).add(key)
    return preds   


def load_prediction_details(output_xlsx: Path) -> Dict[str, Dict[str, Set[str]]]:
    df = pd.read_excel(output_xlsx)
    required_any = [("InChIKey", "Metabolite name")]
    if not all(any(c in df.columns for c in group) for group in required_any):
        raise ValueError(
            "Prediction output must contain at least one of InChIKey or Metabolite name columns."
        )
    if "DOI references" not in df.columns:
        raise ValueError(
            "Prediction output is missing 'DOI references'. Please update Stressbiomarkers_insects.py to include it in results."
        )

    details: Dict[str, Dict[str, Set[str]]] = {}

    def split_identifiers(raw_value: object) -> List[str]:
        text = str(raw_value or "").strip()
        if not text:
            return []
        parts = [p.strip() for p in text.replace("\r", "\n").split("\n")]
        return [p for p in parts if p]

    for _, row in df.iterrows():
        pdf = str(row.get("DOI references", "")).strip()
        if not pdf:
            continue

        inchikey = normalize_inchikey_first_block(row.get("InChIKey", ""))
        db_name = str(row.get("Metabolite name", "")).strip()
        name_key = normalize_prediction_value(row.get("Metabolite name", ""))
        key = inchikey or name_key
        if not key:
            continue

        matched_identifier_parts = split_identifiers(row.get("Fuzzy query", ""))
        if not matched_identifier_parts:
            matched_identifier_parts = split_identifiers(row.get("Matched name/synonym", ""))
        if not matched_identifier_parts and db_name:
            matched_identifier_parts = [db_name]
        if not matched_identifier_parts:
            matched_identifier_parts = [key]

        if pdf not in details:
            details[pdf] = {}
        details[pdf].setdefault(key, set()).update(matched_identifier_parts)

    return details


def build_per_pdf_screening_rows(
    gold_details: Dict[str, Dict[str, Set[str]]],
    pred_details: Dict[str, Dict[str, Set[str]]],
) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []

    all_pdfs = sorted(set(gold_details.keys()) | set(pred_details.keys()))
    for pdf in all_pdfs:
        g_map = gold_details.get(pdf, {})
        p_map = pred_details.get(pdf, {})

        g_keys = set(g_map.keys())
        p_keys = set(p_map.keys())

        tp_keys = p_keys & g_keys
        fp_keys = p_keys - g_keys
        fn_keys = g_keys - p_keys

        fp_names: List[str] = []
        for key in sorted(fp_keys):
            fp_names.extend(sorted(x for x in p_map.get(key, set()) if str(x).strip()))

        fn_names: List[str] = []
        for key in sorted(fn_keys):
            fn_names.extend(sorted(x for x in g_map.get(key, set()) if str(x).strip()))

        rows.append(
            {
                "DOI references": pdf,
                "tp": len(tp_keys),
                "fp": len(fp_keys),
                "fn": len(fn_keys),
                "fp_metabolites_exact_matches": "; ".join(dict.fromkeys(fp_names)),
                "fn_metabolites_pdf_names": "; ".join(dict.fromkeys(fn_names)),
            }
        )

    return rows


def compute_metrics(
    gold: Dict[str, Set[str]],
    preds: Dict[str, Set[str]],
    ) -> Dict[str, float]:
    tp = fp = fn = 0

    all_pdfs = set(gold.keys()) | set(preds.keys())
    for pdf in all_pdfs:
        g = gold.get(pdf, set())
        p = preds.get(pdf, set())

        tp_set = p & g
        fp_set = p - g
        fn_set = g - p

        tp += len(tp_set)
        fp += len(fp_set)
        fn += len(fn_set)

    tpr = tp / (tp + fn) if (tp + fn) else 0.0
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tpr
    Fscore = (2 * precision * recall)/(precision + recall) if (precision + recall) else 0.0

    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "Fscore": Fscore
    }


def run_once(
    script_path: Path,
    pdf_dir: Path,
    hmdb_path: Path,
    taxon_path: Path,
    output_xlsx: Path,
    cfg: RunConfig,
    timeout_sec: int,
) -> Tuple[int, str, str]:
    cmd = [
        sys.executable,
        str(script_path),
        "--pdf-dir",
        str(pdf_dir),
        "--hmdb-path",
        str(hmdb_path),
        "--taxon-path",
        str(taxon_path),
        "--output-xlsx",
        str(output_xlsx),
        "--max-n",
        str(cfg.max_n),
        "--token-min-len",
        str(cfg.token_min_len),
        "--fuzzy-threshold",
        str(cfg.fuzzy_threshold),
        "--fuzzy-len-diff-ratio",
        str(cfg.fuzzy_len_diff_ratio),
        "--fuzzy-min-len",
        str(cfg.fuzzy_min_len),
        "--fuzzy-max-len",
        str(cfg.fuzzy_max_len),
        "--fuzzy-k",
        str(cfg.fuzzy_k),
        "--fuzzy-m",
        str(cfg.fuzzy_m),
    ]

    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout_sec,
    )
    return proc.returncode, proc.stdout, proc.stderr


def main() -> None:
    ap = argparse.ArgumentParser(description="Run tokenization robustness grid and compute ROC points")
    ap.add_argument("--script-path", default="Stressbiomarkers_insects.py")
    ap.add_argument("--pdf-dir", default=DEFAULT_PDF_DIR)
    ap.add_argument("--hmdb-path", default=DEFAULT_HMDB_PATH)
    ap.add_argument("--taxon-path", default=DEFAULT_TAXON_PATH)
    ap.add_argument(
        "--gold-csv",
        default=str(Path(__file__).resolve().parent / "Gold2.xlsx"),
        help="CSV with columns: pdf, metabolite",
    )
    ap.add_argument("--work-dir", default="robustness_runs")
    ap.add_argument("--timeout-sec", type=int, default=14000)

    # Sweep ranges
    ap.add_argument("--max-n-values", default="2")
    ap.add_argument("--token-min-len-values", default="4")
    ap.add_argument("--fuzzy-threshold-values", default="90")
    ap.add_argument("--fuzzy-len-diff-ratio-values", default="0.2")
    ap.add_argument("--fuzzy-min-len-values", default="15")
    ap.add_argument("--fuzzy-max-len-values", default="30")
    ap.add_argument("--fuzzy-k-values", default="2000")
    ap.add_argument("--fuzzy-m-values", default="30")

    args = ap.parse_args()

    script_path = Path(args.script_path).resolve()
    pdf_dir = Path(args.pdf_dir).resolve()
    hmdb_path = Path(args.hmdb_path).resolve()
    taxon_path = Path(args.taxon_path).resolve()
    gold_csv = Path(args.gold_csv).resolve()
    work_dir = Path(args.work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    if not script_path.exists():
        raise FileNotFoundError(f"Script not found: {script_path}")

    max_n_vals = parse_int_list(args.max_n_values)
    token_min_len_vals = parse_int_list(args.token_min_len_values)
    fuzzy_threshold_vals = parse_int_list(args.fuzzy_threshold_values)
    fuzzy_len_diff_ratio_vals = parse_float_list(args.fuzzy_len_diff_ratio_values)
    fuzzy_min_len_vals = parse_int_list(args.fuzzy_min_len_values)
    fuzzy_max_len_vals = parse_int_list(args.fuzzy_max_len_values)
    fuzzy_k_vals = parse_int_list(args.fuzzy_k_values)
    fuzzy_m_vals = parse_int_list(args.fuzzy_m_values)

    grid = [
        RunConfig(*vals)
        for vals in itertools.product(
            max_n_vals,
            token_min_len_vals,
            fuzzy_threshold_vals,
            fuzzy_len_diff_ratio_vals,
            fuzzy_min_len_vals,
            fuzzy_max_len_vals,
            fuzzy_k_vals,
            fuzzy_m_vals,
        )
    ]

    summary_rows = []

    for i, cfg in enumerate(grid, start=1):
        run_name = (
            f"run_{i:04d}"
            f"_n{cfg.max_n}"
            f"_tml{cfg.token_min_len}"
            f"_ft{cfg.fuzzy_threshold}"
            f"_ldr{cfg.fuzzy_len_diff_ratio}"
            f"_fmin{cfg.fuzzy_min_len}"
            f"_fmax{cfg.fuzzy_max_len}"
            f"_k{cfg.fuzzy_k}"
            f"_m{cfg.fuzzy_m}"
        )
        run_dir = work_dir / run_name
        if run_dir.exists():
            print(f"Skipping {run_name}: already completed")
            continue
        run_dir.mkdir(parents=True, exist_ok=True)

        output_xlsx = run_dir / "metabolite_results.xlsx"
        rc, out, err = run_once(
            script_path=script_path,
            pdf_dir=pdf_dir,
            hmdb_path=hmdb_path,
            taxon_path=taxon_path,
            output_xlsx=output_xlsx,
            cfg=cfg,
            timeout_sec=args.timeout_sec,
        )

        (run_dir / "stdout.txt").write_text(out or "", encoding="utf-8")
        (run_dir / "stderr.txt").write_text(err or "", encoding="utf-8")

        row = {
            "run": run_name,
            "return_code": rc,
            **cfg.__dict__,
        }

        if rc != 0 or not output_xlsx.exists():
            row.update(
                {
                    "tp": None,
                    "fp": None,
                    "fn": None,
                    "precision": None,
                    "recall": None,
                    "Fscore": None,
                    "error": "script_failed_or_no_output",
                }
            )
            summary_rows.append(row)
            continue

        try:
            preds = load_predictions(output_xlsx)
            gold = load_gold(gold_csv)
            pred_details = load_prediction_details(output_xlsx)
            gold_details = load_gold_details(gold_csv)
            
            metrics = compute_metrics(gold, preds)
            row.update(metrics)
            row["error"] = ""

            per_pdf_rows = build_per_pdf_screening_rows(gold_details, pred_details)
            per_pdf_df = pd.DataFrame(per_pdf_rows)
            per_pdf_csv = run_dir / "per_pdf_screening.csv"
            per_pdf_df.to_csv(per_pdf_csv, index=False, encoding="utf-8-sig")
            per_pdf_xlsx = run_dir / "per_pdf_screening.xlsx"
            per_pdf_df.to_excel(per_pdf_xlsx, index=False, sheet_name="per_pdf_screening")
        except Exception as ex:
            row.update(
                {
                    "tp": None,
                    "fp": None,
                    "fn": None,
                    "tn": None,
                    "precision": None,
                    "recall": None,
                    "Fscore": None,
                    "error": f"metrics_error: {ex}",
                }
            )

        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    summary_csv = work_dir / "robustness_summary.csv"
    summary_df.to_csv(summary_csv, index=False)

    print(f"Done. Wrote: {summary_csv}")


if __name__ == "__main__":
    main()
