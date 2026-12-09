import csv
import json

import pytest

from metaquest.core import taxonomic_analysis
from metaquest.exceptions import ClassificationError
from metaquest.pipeline.context import PipelineContext
from metaquest.pipeline.stages.classification import run_classification_stage
from metaquest.reporting.stable_reporter import generate_stable_reports
from metaquest.settings import load_config


@pytest.fixture
def paired_context(tmp_path):
    config = load_config(db_dir=tmp_path / "db")
    config.databases.kraken_db.mkdir(parents=True)
    (config.databases.kraken_db / "database150mers.kmer_distrib").touch()
    paths = []
    for mate in (1, 2):
        path = tmp_path / f"R{mate}.fastq"
        path.write_text("".join(f"@f{i}/{mate}\n{'A' * 150}\n+\n{'I' * 150}\n" for i in range(2)))
        paths.append(path)
    return PipelineContext(config=config, input_files=paths, output_dir=tmp_path, read_mode="paired")


def report_fixture(ctx, monkeypatch, text):
    path = ctx.output_dir / "kraken_report.txt"
    path.write_text(text)
    monkeypatch.setattr(taxonomic_analysis, "run_kraken", lambda *args, **kwargs: path)
    return path


def test_fully_unclassified_pairs_complete_without_bracken_and_resume(paired_context, monkeypatch):
    ctx = paired_context
    kraken = report_fixture(ctx, monkeypatch, "100.00\t2\t2\tU\t0\tunclassified\n")
    monkeypatch.setattr(taxonomic_analysis, "run_bracken", lambda *a, **k: pytest.fail("Bracken ran with zero classified input"))
    run_classification_stage(ctx)
    generate_stable_reports(ctx)
    assert kraken.read_text() == "100.00\t2\t2\tU\t0\tunclassified\n"
    bracken = ctx.output_dir / "bracken_report.tsv"
    original = bracken.read_bytes()
    with bracken.open() as handle:
        table = csv.DictReader(handle, delimiter="\t")
        assert table.fieldnames == ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads",
                                    "added_reads", "new_est_reads", "fraction_total_reads"]
        assert list(table) == []
    summary = json.loads((ctx.output_dir / "analysis_summary.json").read_text())["taxonomy"]
    assert (summary["total_input"], summary["kraken_classified"], summary["unclassified_reads"]) == (2, 0, 2)
    assert summary["count_unit"] == "fragments" and summary["reported_taxa"] == 0
    assert summary["methods"]["bracken_status"] == "skipped_no_classified_input"
    assert summary["methods"]["denominators"] == {"fraction_all_input": 2, "fraction_bracken_profile": 0}
    assert "Skipped (no classified input)" in (ctx.output_dir / "report.html").read_text()
    ctx.resume = True
    monkeypatch.setattr(taxonomic_analysis, "run_kraken", lambda *a, **k: pytest.fail("Kraken ran on resume"))
    run_classification_stage(ctx)
    assert ctx.classification.bracken_status == "skipped_no_classified_input"
    assert bracken.read_bytes() == original


@pytest.mark.parametrize("report", [
    "100.00\t2\t1\tU\t0\tunclassified\n",
    "100.00\t2\t2\tU\t99\tunclassified\n",
    "100.00\t2\t2\tU\t0\tunclassified\nmalformed\n",
    "50.00\t1\t1\tU\t0\tunclassified\n50.00\t1\t1\tU\t0\tunclassified\n",
    "100.00\t0\t0\tU\t0\tunclassified\n",
    "100.00\t2\t2\tU\t0\tunclassified\n50.00\t1\t1\tS\t12\tUnexpected taxon\n",
    "50.00\t2\t2\tU\t0\tunclassified\n",
    "100.00\t1\t1\tU\t0\tunclassified\n",
])
def test_invalid_zero_hit_report_does_not_produce_empty_profile(paired_context, monkeypatch, report):
    ctx = paired_context
    report_fixture(ctx, monkeypatch, report)
    monkeypatch.setattr(taxonomic_analysis, "run_bracken", lambda *a, **k: pytest.fail("Invalid Kraken report reached Bracken"))
    with pytest.raises(ClassificationError, match="Kraken"):
        run_classification_stage(ctx)
    assert not (ctx.output_dir / "bracken_report.tsv").exists()


def test_bracken_failure_with_classified_input_still_fails(paired_context, monkeypatch):
    ctx = paired_context
    report_fixture(ctx, monkeypatch, "50.00\t1\t1\tU\t0\tunclassified\n50.00\t1\t1\tR\t1\troot\n")

    def fail(*args, **kwargs):
        raise ClassificationError("native Bracken error")

    monkeypatch.setattr(taxonomic_analysis, "run_bracken", fail)
    with pytest.raises(ClassificationError, match="native Bracken error"):
        run_classification_stage(ctx)
    assert not (ctx.output_dir / "bracken_report.tsv").exists()
