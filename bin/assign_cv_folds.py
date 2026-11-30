#!/usr/bin/env python3
"""Derive pre-CV sex labels from 5 kb .ccnv profiles and assign stratified CV splits."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Final

import numpy as np
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit

from ccnv.features.sex import par_xtr_mask
from ccnv.io.parquet import read_sample_buffers
from ccnv.models import is_autosome_name, normalize_chr, reconstruct_sample_grid

_TRUE_TOKENS: Final[frozenset[str]] = frozenset({"1", "true", "yes"})
_VALID_SEX: Final[dict[str, str]] = {
    "female": "female",
    "f": "female",
    "male": "male",
    "m": "male",
}


def _is_quarantined(raw: str | None) -> bool:
    if raw is None:
        return False
    return raw.strip().lower() in _TRUE_TOKENS


def _normalize_manifest_sex(raw: str | None) -> str | None:
    if raw is None:
        return None
    token = raw.strip().lower()
    if not token:
        return None
    if token not in _VALID_SEX:
        raise ValueError(f"Unsupported inferred_cv_sex token: {raw!r}")
    return _VALID_SEX[token]


def _compute_y_auto_ratio(
    ccnv_path: Path,
    expected_order: tuple[str, ...] | None,
    expected_lengths: dict[str, int] | None,
) -> tuple[float, tuple[str, ...], dict[str, int]]:
    buffers = read_sample_buffers(ccnv_path)
    meta = buffers.meta
    if meta.bin_size <= 0 or 5000 % meta.bin_size != 0:
        raise ValueError(
            f"Expected .ccnv bin_size dividing 5000 bp (e.g. 5000 bp) in {ccnv_path}, got bin_size={meta.bin_size}"
        )
    if expected_order is not None and meta.contig_order != expected_order:
        raise ValueError(
            f"Contig order mismatch in {ccnv_path}: expected {expected_order[:5]}..., got {meta.contig_order[:5]}..."
        )
    if expected_lengths is not None and meta.contig_lengths != expected_lengths:
        raise ValueError(f"Contig lengths mismatch in {ccnv_path}")

    contig_codes, contig_names, starts, ends = reconstruct_sample_grid(meta)
    auto_codes = {
        idx for idx, name in enumerate(contig_names) if is_autosome_name(name)
    }
    if not auto_codes:
        raise ValueError(f"No canonical autosomes found in {ccnv_path}")
    y_indices = [
        idx for idx, name in enumerate(contig_names) if normalize_chr(name) == "Y"
    ]
    if len(y_indices) != 1:
        raise ValueError(f"Expected single chrY contig in {ccnv_path}, found {y_indices}")
    y_idx = y_indices[0]
    y_name = contig_names[y_idx]

    counts = buffers.count
    auto_mask = np.isin(contig_codes, list(auto_codes))
    on_y = contig_codes == y_idx
    y_mask = par_xtr_mask(
        on_y,
        starts,
        ends,
        meta.contig_lengths[y_name],
        contig_name=y_name,
    )
    mean_auto = float(np.mean(counts[auto_mask]))
    if mean_auto <= 0.0:
        raise ValueError(f"Non-positive mean autosomal count in {ccnv_path}: {mean_auto}")
    mean_y = float(np.mean(counts[y_mask]))
    return mean_y / mean_auto, meta.contig_order, meta.contig_lengths


def _infer_missing_sexes(
    ratios: np.ndarray,
    manifest_sex: list[str | None],
) -> tuple[list[str], list[str]]:
    if all(sex is not None for sex in manifest_sex):
        resolved = [sex for sex in manifest_sex if sex is not None]
        sources = ["manifest" for _ in resolved]
        return resolved, sources

    if len(ratios) < 2:
        raise ValueError(
            "Cannot infer cohort sex cutoff from fewer than 2 clean control samples."
        )

    sorted_vals = np.sort(ratios)
    gaps = np.diff(sorted_vals)
    cut_idx = int(np.argmax(gaps))
    max_gap = float(gaps[cut_idx])
    if max_gap <= 0.0:
        raise ValueError("Unable to separate XX/XY chrY/autosome ratios (zero gap).")
    cutoff = 0.5 * float(sorted_vals[cut_idx] + sorted_vals[cut_idx + 1])

    female_vals = ratios[ratios < cutoff]
    male_vals = ratios[ratios >= cutoff]
    if len(female_vals) == 0 or len(male_vals) == 0:
        raise ValueError(
            "chrY/autosome ratio split left one sex group empty during sex inference."
        )
    if cutoff <= 0.05 or float(np.median(male_vals)) < 3.0 * max(
        float(np.median(female_vals)), 1e-6
    ):
        raise ValueError(
            f"Weak bimodal separation for pre-CV chrY sex inference (cutoff={cutoff:.4f})."
        )

    resolved: list[str] = []
    sources: list[str] = []
    for ratio, given in zip(ratios, manifest_sex, strict=True):
        if given is not None:
            resolved.append(given)
            sources.append("manifest")
        else:
            inferred = "male" if ratio >= cutoff else "female"
            resolved.append(inferred)
            sources.append("chrY_auto_ratio")
    return resolved, sources


def _check_min_per_sex(
    sex_labels: list[str],
    train_indices: np.ndarray,
    split_name: str,
    min_per_sex: int,
) -> None:
    n_f = sum(1 for i in train_indices if sex_labels[int(i)] == "female")
    n_m = sum(1 for i in train_indices if sex_labels[int(i)] == "male")
    if n_f < min_per_sex or n_m < min_per_sex:
        raise ValueError(
            f"Split {split_name} has insufficient training controls per sex "
            f"(female={n_f}, male={n_m}, required>={min_per_sex})."
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Derive pre-CV sex labels and stratified CV splits for clean controls."
    )
    parser.add_argument("--controls-manifest", type=Path, required=True)
    parser.add_argument(
        "--cohort", choices=("negative_nips", "blood_swgs"), required=True
    )
    parser.add_argument("--ccnv-dir", type=Path, default=Path("."))
    parser.add_argument(
        "--cv-mode", choices=("5fold", "holdout_80_20", "none"), required=True
    )
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--min-per-sex", type=int, default=5)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    args = parser.parse_args()

    with args.controls_manifest.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        clean_rows = [
            row
            for row in reader
            if row["cohort"] == args.cohort
            and not _is_quarantined(row.get("quarantined"))
        ]

    clean_rows.sort(key=lambda row: row["control_id"])
    if len(clean_rows) < 2 * args.min_per_sex:
        raise ValueError(
            f"Cohort {args.cohort} has only {len(clean_rows)} non-quarantined controls "
            f"(minimum {2 * args.min_per_sex} required)."
        )

    expected_order: tuple[str, ...] | None = None
    expected_lengths: dict[str, int] | None = None
    ratios: list[float] = []
    manifest_sex: list[str | None] = []

    for row in clean_rows:
        cid = row["control_id"]
        raw_ccnv = (row.get("ccnv_path") or "").strip()
        ccnv_name = Path(raw_ccnv).name if raw_ccnv else f"{cid}.ccnv"
        ccnv_path = args.ccnv_dir / ccnv_name
        if not ccnv_path.is_file():
            raise FileNotFoundError(f"Missing 5 kb .ccnv file for control {cid}: {ccnv_path}")
        ratio, expected_order, expected_lengths = _compute_y_auto_ratio(
            ccnv_path, expected_order, expected_lengths
        )
        ratios.append(ratio)
        manifest_sex.append(_normalize_manifest_sex(row.get("inferred_cv_sex")))

    ratio_arr = np.asarray(ratios, dtype=np.float64)
    sex_labels, sex_sources = _infer_missing_sexes(ratio_arr, manifest_sex)

    args.outdir.mkdir(parents=True, exist_ok=True)
    sex_out = args.outdir / f"control_sex_{args.cohort}.tsv"
    with sex_out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "control_id",
                "donor_id",
                "cohort",
                "inferred_cv_sex",
                "y_auto_ratio",
                "sex_source",
            ]
        )
        for row, sex, ratio, src in zip(
            clean_rows, sex_labels, ratios, sex_sources, strict=True
        ):
            writer.writerow(
                [
                    row["control_id"],
                    row["donor_id"],
                    args.cohort,
                    sex,
                    f"{ratio:.6f}",
                    src,
                ]
            )

    folds_out = args.outdir / f"cv_folds_{args.cohort}.tsv"
    indices = np.arange(len(clean_rows))
    y_targets = np.asarray([1 if s == "male" else 0 for s in sex_labels], dtype=np.int32)

    with folds_out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["control_id", "cohort", "inferred_cv_sex", "fold", "role"]
        )
        if args.cv_mode == "5fold":
            splitter = StratifiedKFold(
                n_splits=args.folds, shuffle=True, random_state=args.seed
            )
            test_fold_by_idx: dict[int, str] = {}
            for fold_num, (train_idx, test_idx) in enumerate(
                splitter.split(indices, y_targets), start=1
            ):
                fold_name = f"fold_{fold_num}"
                _check_min_per_sex(sex_labels, train_idx, fold_name, args.min_per_sex)
                if len(test_idx) == 0:
                    raise ValueError(f"Empty test split generated for {fold_name}")
                for idx in test_idx:
                    test_fold_by_idx[int(idx)] = fold_name
            for idx, row in enumerate(clean_rows):
                writer.writerow(
                    [
                        row["control_id"],
                        args.cohort,
                        sex_labels[idx],
                        test_fold_by_idx[idx],
                        "test_fold",
                    ]
                )
        elif args.cv_mode == "holdout_80_20":
            splitter = StratifiedShuffleSplit(
                n_splits=1, test_size=0.2, random_state=args.seed
            )
            train_idx, test_idx = next(splitter.split(indices, y_targets))
            _check_min_per_sex(sex_labels, train_idx, "holdout_80_20", args.min_per_sex)
            if len(test_idx) == 0:
                raise ValueError("Empty test split generated for holdout_80_20")
            role_by_idx = {int(i): "train" for i in train_idx}
            for i in test_idx:
                role_by_idx[int(i)] = "test"
            for idx, row in enumerate(clean_rows):
                writer.writerow(
                    [
                        row["control_id"],
                        args.cohort,
                        sex_labels[idx],
                        "holdout_80_20",
                        role_by_idx[idx],
                    ]
                )


if __name__ == "__main__":
    main()
