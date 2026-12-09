import json
import subprocess
import sys

import pandas as pd
import pytest

from metaquest.core.comparison import ComparisonError, run_comparison
from test_comparison import study


def cohort(root):
    sheet = study(root, count=10)
    rows = pd.read_csv(sheet, sep="\t", dtype=str)
    rows["group"] = ["control"] * 3 + ["case"] * 3 + [""] * 4
    rows["sample_role"] = ["sample"] * 6 + ["negative_control"] * 3 + ["positive_control"]
    rows["batch"] = ["01"] * 4 + ["02"] * 2 + ["01"] * 4
    rows["control_type"] = [""] * 6 + ["extraction_blank", "extraction_blank", "library_blank", "mock"]
    rows.to_csv(sheet, sep="\t", index=False)
    for number, entries in {6: "First\t1\tS\t4\nBlank only\t3\tS\t6\n",
                            7: "", 8: "Blank only\t3\tS\t25\n",
                            9: "Mock only\t4\tS\t100\n"}.items():
        directory = root / f"{number:03d}"
        (directory / "bracken_report.tsv").write_text("name\ttaxonomy_id\ttaxonomy_lvl\tnew_est_reads\n" + entries)
        path = directory / "analysis_summary.json"
        summary = json.loads(path.read_text())
        summary["taxonomy"]["species_assigned"] = sum(int(line.split("\t")[-1]) for line in entries.splitlines())
        path.write_text(json.dumps(summary))
    return sheet, rows


def test_cohort_qc_preserves_control_denominators_and_study_inference(tmp_path):
    sheet, rows = cohort(tmp_path)
    study_sheet = tmp_path / "study-only.tsv"
    rows.iloc[:6][["sample_id", "result_dir", "group"]].to_csv(study_sheet, sep="\t", index=False)
    options = dict(group_column="group", test="clr-mannwhitney", reference_group="control", pseudocount=1e-6)
    original = tmp_path / "original"
    output = tmp_path / "cohort"
    run_comparison(study_sheet, original, **options)
    result = json.loads(run_comparison(sheet, output, **options).read_text())
    for name in ("feature_values.tsv", "features.tsv", "relative_abundance.tsv", "bray_curtis.tsv", "group_tests.tsv"):
        assert (output / name).read_bytes() == (original / name).read_bytes(), name
    assert result["sample_count"] == 6
    assert len(result["source_files"]) == 10
    assert result["control_qc"]["excluded_from_study"] == ["006", "007", "008", "009"]
    qc = pd.read_csv(output / "sample_qc.tsv", sep="\t", dtype={"sample_id": str, "batch": str}).set_index("sample_id")
    assert qc.index.tolist() == rows["sample_id"].tolist()
    assert qc.loc["007", "profile_total"] == 0 and qc.loc["007", "total_input"] == 120
    assert not qc.loc["009", "included_in_study"]
    evidence = pd.read_csv(output / "control_taxa.tsv", sep="\t", dtype={"batch": str, "taxonomy_id": str})
    assert len(evidence) == 3 and set(evidence["taxonomy_id"]) == {"1", "3"}
    row, = evidence[(evidence.control_type == "extraction_blank") & (evidence.taxonomy_id == "1")].to_dict("records")
    assert row["batch"] == "01"
    assert (row["negative_controls_detected"], row["negative_controls_profiled"]) == (1, 2)
    assert (row["study_samples_detected"], row["study_samples_profiled"]) == (4, 4)
    assert row["max_negative_control_count"] == 4
    assert row["max_negative_control_fraction_all_input"] == pytest.approx(4 / 120)
    assert {row["status"] for row in result["control_qc"]["strata"]} == {"taxa_reported", "no_negative_controls"}
    html = (output / "report.html").read_text()
    assert 'href="control_taxa.tsv"' in html
    assert "Negative-control taxonomy evidence" in html
    assert "1 / 2" in html and "Blank only [3]" in html


def test_cli_reports_valid_zero_hit_blank_without_inventing_taxa(tmp_path):
    sheet, rows = cohort(tmp_path)
    rows.loc[[0, 1, 7]].drop(columns=["batch", "control_type"]).to_csv(sheet, sep="\t", index=False)
    output = tmp_path / "cli"
    cli = subprocess.run([sys.executable, "-c", "from metaquest.cli import main; main()",
                          "--no-color", "compare", "--sample-sheet", str(sheet),
                          "--group-column", "group", "--output", str(output)],
                         capture_output=True, text=True)
    assert cli.returncode == 0, cli.stderr
    summary = json.loads((output / "comparison_summary.json").read_text())
    assert summary["control_qc"]["strata"] == [{
        "batch": None, "control_type": None, "status": "no_taxa_reported",
        "study_samples_profiled": 2, "negative_controls_profiled": 1, "taxa_reported": 0,
    }]
    assert pd.read_csv(output / "control_taxa.tsv", sep="\t").empty


@pytest.mark.parametrize("change,match", [
    ("unrecognized_role", "sample_role"), ("missing_batch", "batch"),
    ("failed_control", "not completed"), ("missing_table", "Cannot read comparison table"),
    ("zero_study", "positive total"), ("incompatible_control", "Incompatible"),
    ("duplicate_control_input", "Duplicate input data"),
])
def test_roles_never_hide_invalid_or_incompatible_profiles(tmp_path, change, match):
    sheet, rows = cohort(tmp_path)
    if change == "unrecognized_role":
        rows.loc[6, "sample_role"] = "blank"
    elif change == "missing_batch":
        rows.loc[6, "batch"] = ""
    elif change == "failed_control":
        path = tmp_path / "007/analysis_metadata.json"
        payload = json.loads(path.read_text())
        payload["status"] = "failed"
        path.write_text(json.dumps(payload))
    elif change == "missing_table":
        (tmp_path / "007/bracken_report.tsv").unlink()
    elif change == "zero_study":
        rows.loc[7, "sample_role"] = "sample"
    elif change == "incompatible_control":
        path = tmp_path / "007/analysis_metadata.json"
        payload = json.loads(path.read_text())
        payload["tool_provenance"]["bracken_model_read_length"] = 100
        path.write_text(json.dumps(payload))
    elif change == "duplicate_control_input":
        path = tmp_path / "007/analysis_metadata.json"
        payload = json.loads(path.read_text())
        payload["input_files"] = json.loads((tmp_path / "000/analysis_metadata.json").read_text())["input_files"]
        path.write_text(json.dumps(payload))
    rows.to_csv(sheet, sep="\t", index=False)
    output = tmp_path / "cohort"
    with pytest.raises(ComparisonError, match=match):
        run_comparison(sheet, output)
    assert not output.exists()
