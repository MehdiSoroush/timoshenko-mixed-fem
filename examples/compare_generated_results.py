"""Compare complete numerical output inventories, including explicit schema extensions.

Numerical comparisons use a symmetric relative tolerance and an absolute floor.
Algebraic residuals are separately assessed against the existing regression
bounds, not compared as physical errors. PNG pixel differences require visual
review; the program does not infer scientific equivalence from image hashes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from PIL import Image

RTOL = 1e-8
ATOL = 1e-12
EXPECTED = {
    "data/" + name + ".csv" for name in (
        "analytical_uniform_benchmark", "dynamic_case_summary",
        "dynamic_midspan_time_histories", "dynamic_stress_summary",
        "independent_dynamic_comparison", "independent_frequency_comparison",
        "independent_static_comparison", "natural_frequency_mesh",
        "original_case_convergence", "static_matrix_sign_audit",
        "verified_static_stress",
    )
} | {
    "figures/" + name + ".png" for name in (
        "analytical_validation_convergence", "dynamic_three_loading_cases",
        "first_frequency_mesh_convergence", "independent_fem_validation",
        "independent_frequency_verification", "modal_time_integration_verification",
        "original_case_mesh_convergence", "static_matrix_sign_audit",
        "time_integrator_comparison", "verified_stress_recovery",
    )
}
TEXT_COLUMNS = {"load_case", "integrator", "residual_definition", "shear_recovery_definition"}
RESIDUAL_LIMITS = {
    "free_residual_l2": 1e-6,
    "startup_equation_residual_inf": 1e-5,
    "step_equation_residual_inf": 1e-5,
}
EXTENSIONS = {
    "data/natural_frequency_mesh.csv": (
        ["timoshenko_reference_hz", "signed_relative_timoshenko_error"], [41, 65]),
    "data/independent_frequency_comparison.csv": (
        ["mixed_fem_hz", "mixed_relative_error"], [41]),
    "data/dynamic_case_summary.csv": (["residual_definition"], []),
    "data/dynamic_stress_summary.csv": (["shear_recovery_definition"], []),
}
SHEAR_DEFINITION = "moment-gradient recovery; rotary-inertia contribution not independently verified"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(root):
    return {p.relative_to(root).as_posix(): p for p in root.rglob("*") if p.is_file()}


def close(a, b):
    return abs(a-b) <= ATOL + RTOL * max(abs(a), abs(b))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        header = next(reader)
        if not header or len(header) != len(set(header)):
            raise ValueError(f"{path}: invalid header")
        rows = []
        for i, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"{path}:{i}: invalid row length")
            item = {}
            for key, value in zip(header, row):
                if key in TEXT_COLUMNS:
                    if not value:
                        raise ValueError(f"{path}:{i}: empty {key}")
                    item[key] = value
                else:
                    v = float(value)
                    if not math.isfinite(v):
                        raise ValueError(f"{path}:{i}: nonfinite {key}")
                    if key == "n_nodes" and (v < 3 or not v.is_integer()):
                        raise ValueError(f"{path}:{i}: invalid node count")
                    item[key] = v
            rows.append(item)
        if not rows:
            raise ValueError(f"{path}: no data rows")
        return header, rows


def compare_csv(name, old, new, allow_extensions=False):
    oh, a = read_csv(old)
    nh, b = read_csv(new)
    added_columns, added_nodes = EXTENSIONS.get(name, ([], [])) if allow_extensions else ([], [])
    if nh != oh + added_columns:
        raise ValueError(f"{name}: unexpected schema {nh}, expected {oh + added_columns}")
    if added_nodes:
        old_nodes = [r["n_nodes"] for r in a]
        new_nodes = [r["n_nodes"] for r in b]
        if len(set(new_nodes)) != len(new_nodes) or sorted(new_nodes) != sorted(old_nodes + added_nodes):
            raise ValueError(f"{name}: unexpected frequency mesh nodes")
        by_node = {r["n_nodes"]: r for r in b}
        pairs = [(r, by_node[r["n_nodes"]]) for r in a]
    else:
        if len(a) != len(b):
            raise ValueError(f"{name}: row-count mismatch")
        pairs = list(zip(a, b))
    flags = []
    maxima = {}
    residual_checks = 0
    for i, (x, y) in enumerate(pairs):
        for k in oh:
            u, v = x[k], y[k]
            if k in TEXT_COLUMNS:
                if u != v:
                    flags.append({"row": i, "column": k, "old": u, "new": v})
            else:
                maxima[k] = max(maxima.get(k, 0), abs(u-v))
                if k in RESIDUAL_LIMITS:
                    residual_checks += 1
                    ok = 0 <= u <= RESIDUAL_LIMITS[k] and 0 <= v <= RESIDUAL_LIMITS[k]
                else:
                    ok = close(u, v)
                if not ok:
                    flags.append({"row": i, "column": k, "old": u, "new": v, "abs_diff": abs(u-v)})
    for r in b:
        if "timoshenko_reference_hz" in added_columns:
            ref = r["timoshenko_reference_hz"]
            f = r["first_fem_frequency_hz"]
            err = r["signed_relative_timoshenko_error"]
            if not (close(ref, 24.721389716118285) and f > 0 and close(err, (f-ref)/ref)):
                raise ValueError(f"{name}: inconsistent continuum frequency extension")
        if "mixed_fem_hz" in added_columns:
            ref = r["analytical_timoshenko_hz"]
            f = r["mixed_fem_hz"]
            if not (ref > 0 and f > 0 and close(r["mixed_relative_error"], (f-ref)/ref)):
                raise ValueError(f"{name}: inconsistent mixed frequency extension")
            if r["n_nodes"] == 41:
                if not (abs(f-24.7340902) <= 1e-6*24.7340902 and
                        abs(r["conventional_fem_hz"]-24.7404431) <= 1e-6*24.7404431):
                    raise ValueError(f"{name}: reported 41-node frequency not reproduced")
        if "residual_definition" in added_columns:
            expected = ("time-scaled recurrence equations" if r["integrator"] == "source-three-level"
                        else "unscaled semidiscrete equilibrium equations")
            if r["residual_definition"] != expected:
                raise ValueError(f"{name}: incorrect residual description")
        if "shear_recovery_definition" in added_columns and r["shear_recovery_definition"] != SHEAR_DEFINITION:
            raise ValueError(f"{name}: incorrect shear recovery description")
    return {"reference_rows": len(a), "candidate_rows": len(b),
            "added_columns": added_columns, "added_nodes": added_nodes,
            "residual_checks": residual_checks, "max_absolute_differences": maxima,
            "flag_count": len(flags), "flags": flags}


def compare_png(old, new):
    with Image.open(old) as a, Image.open(new) as b:
        x, y = np.asarray(a.convert("RGBA")), np.asarray(b.convert("RGBA"))
        result = {"reference_shape": list(x.shape), "candidate_shape": list(y.shape)}
        if x.shape == y.shape:
            changed = int(np.count_nonzero(np.any(x != y, axis=2)))
            result["changed_pixels"] = changed
            result["changed_fraction"] = changed / (x.shape[0]*x.shape[1])
            result["max_channel_difference"] = int(np.abs(x.astype(np.int16)-y.astype(np.int16)).max())
        return result


def compare(reference, candidate, allow_extensions=False):
    a, b = inventory(reference), inventory(candidate)
    missing = sorted((EXPECTED-set(a)) | (EXPECTED-set(b)))
    unexpected = sorted((set(a) | set(b))-EXPECTED)
    entries = []
    for name in sorted(EXPECTED & a.keys() & b.keys()):
        item = {"path": name, "reference_sha256": sha256(a[name]), "candidate_sha256": sha256(b[name])}
        try:
            if name.endswith(".csv"):
                detail = compare_csv(name, a[name], b[name], allow_extensions)
                item.update(detail)
                if detail["flag_count"]:
                    item["status"] = "numeric_review_required"
                elif detail["added_columns"] or detail["added_nodes"]:
                    item["status"] = "qualified_extension"
                elif item["reference_sha256"] == item["candidate_sha256"]:
                    item["status"] = "byte_identical"
                else:
                    item["status"] = "within_criteria"
            else:
                item.update(compare_png(a[name], b[name]))
                if item["reference_sha256"] == item["candidate_sha256"]:
                    item["status"] = "byte_identical"
                elif item.get("changed_pixels") == 0:
                    item["status"] = "pixel_identical"
                else:
                    item["status"] = "visual_review_required"
        except (ValueError, OSError, StopIteration, KeyError) as exc:
            item.update(status="structural_error", error=str(exc))
        entries.append(item)
    return {"expected_files": len(EXPECTED), "reference_files": len(a), "candidate_files": len(b),
            "relative_tolerance": RTOL, "absolute_tolerance": ATOL,
            "residual_limits": RESIDUAL_LIMITS, "allow_extensions": allow_extensions,
            "missing": missing, "unexpected": unexpected,
            "counts": dict(Counter(e["status"] for e in entries)), "files": entries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--allow-extensions", action="store_true")
    args = parser.parse_args()
    report = compare(args.reference, args.candidate, args.allow_extensions)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in report.items() if k != "files"}, indent=2))
    # Changed figures and numeric differences require separate qualification;
    # invalid inventory or malformed output fails the regeneration workflow.
    return int(bool(report["missing"] or report["unexpected"] or report["counts"].get("structural_error")))


if __name__ == "__main__":
    raise SystemExit(main())
