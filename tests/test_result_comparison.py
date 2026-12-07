"""Regression checks for the result-comparison qualification rules."""
import importlib.util
from pathlib import Path
import pytest

SPEC = importlib.util.spec_from_file_location(
    "compare_generated_results", Path(__file__).resolve().parents[1]/"examples/compare_generated_results.py")
compare = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(compare)


def pair(tmp_path, a, b):
    old, new = tmp_path/"old.csv", tmp_path/"new.csv"
    old.write_text(a, encoding="utf-8")
    new.write_text(b, encoding="utf-8")
    return old, new


def test_numeric_change_and_residual_threshold(tmp_path):
    a,b=pair(tmp_path,"n_nodes,value,free_residual_l2\n5,1.0,1e-12\n",
                      "n_nodes,value,free_residual_l2\n5,1.01,1e-8\n")
    r=compare.compare_csv("test.csv",a,b)
    assert r["flag_count"] == 1
    assert r["flags"][0]["column"] == "value"
    assert r["residual_checks"] == 1


def test_nonfinite_and_bad_schema_rejected(tmp_path):
    a,b=pair(tmp_path,"n_nodes,value\n5,1\n","n_nodes,value\n5,nan\n")
    with pytest.raises(ValueError,match="nonfinite"):
        compare.compare_csv("test.csv",a,b)
    b.write_text("n_nodes,wrong\n5,1\n")
    with pytest.raises(ValueError,match="schema"):
        compare.compare_csv("test.csv",a,b)


def test_declared_residual_extension(tmp_path):
    a,b=pair(tmp_path,"load_case,integrator,n_nodes\nconstant,source-three-level,21\n",
        "load_case,integrator,n_nodes,residual_definition\nconstant,source-three-level,21,time-scaled recurrence equations\n")
    r=compare.compare_csv("data/dynamic_case_summary.csv",a,b,True)
    assert r["flag_count"] == 0
    assert r["added_columns"] == ["residual_definition"]


def test_unexpected_row_count_rejected(tmp_path):
    a,b=pair(tmp_path,"n_nodes,value\n5,1\n","n_nodes,value\n5,1\n7,2\n")
    with pytest.raises(ValueError,match="row-count"):
        compare.compare_csv("test.csv",a,b)


def test_missing_inventory_detected(tmp_path):
    r=compare.compare(tmp_path,tmp_path)
    assert len(r["missing"]) == 21
