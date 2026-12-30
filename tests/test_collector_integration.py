import csv
import glob
import json
import logging
import os
from pathlib import Path

import pandas as pd
import pytest

from nfflu_results_collector.collector import Nfflu_Results_Collector
from nfflu_results_collector import layouts, schema
from tests.fixture_builder import build_fixture, RUN_ID, SAMPLE_IDS, SAMPLE_STANDARD, SAMPLE_CONTROL, SAMPLE_SALVAGE

GOLDEN_PATH = os.path.join(os.path.dirname(__file__), "fixtures", "golden_run_summary.csv")


def test_explicit_run_context_matches_auto_derived_output(analysis_dir, tmp_path):
    """Passing run_id/sample_ids explicitly (the auto-nfflu integration
    path) must produce the same output as letting the collector derive
    them itself (the standalone-CLI path), when both resolve to the same
    values."""
    output_path = tmp_path / "run_summary.csv"
    collector = Nfflu_Results_Collector({"auto-nfflu": False})
    collector.collect_run_summary(
        str(analysis_dir), str(output_path), run_id=RUN_ID, sample_ids=list(SAMPLE_IDS)
    )

    with open(output_path) as f:
        actual = f.read()
    with open(GOLDEN_PATH) as f:
        expected = f.read()
    assert actual == expected


def test_explicit_sample_ids_subset_only_includes_those_samples(analysis_dir, tmp_path):
    output_path = tmp_path / "run_summary.csv"
    collector = Nfflu_Results_Collector({"auto-nfflu": False})
    collector.collect_run_summary(
        str(analysis_dir), str(output_path), run_id=RUN_ID, sample_ids=[SAMPLE_STANDARD]
    )
    df = pd.read_csv(output_path)
    assert df["FastQID"].tolist() == [SAMPLE_STANDARD]


def test_auto_nfflu_mode_merges_pipeline_status_columns(analysis_dir, tmp_path, caplog):
    status_path = os.path.join(str(analysis_dir), "pipeline_status.csv")
    with open(status_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ID", "status_cutadapt-nf", "status_basic-sequence-qc", "status_nf-flu"])
        writer.writerow([SAMPLE_STANDARD, 0, 0, 0])
        writer.writerow([SAMPLE_CONTROL, 0, 1, 1])
        writer.writerow([SAMPLE_SALVAGE, 0, 0, 0])

    output_path = tmp_path / "run_summary.csv"
    collector = Nfflu_Results_Collector({"auto-nfflu": True})
    with caplog.at_level(logging.WARNING):
        collector.collect_run_summary(
            str(analysis_dir), str(output_path), run_id=RUN_ID, sample_ids=list(SAMPLE_IDS)
        )

    # status_* columns are expected in this mode, so they must not be reported
    # as unexpected on every production run.
    events = [json.loads(r.message)["event_type"] for r in caplog.records]
    assert "unexpected_columns_found" not in events

    df = pd.read_csv(output_path)
    assert "status_nf-flu" in df.columns
    row = df.set_index("FastQID").loc[SAMPLE_CONTROL]
    assert row["status_basic-sequence-qc"] == 1
    assert row["status_nf-flu"] == 1

    # the 64 declared columns still appear first, in order, ahead of
    # the dynamically-named status_* columns
    from nfflu_results_collector.schema import CANONICAL_COLUMNS
    assert list(df.columns)[: len(CANONICAL_COLUMNS)] == CANONICAL_COLUMNS


def test_auto_nfflu_mode_without_pipeline_status_file_still_succeeds(analysis_dir, tmp_path):
    """pipeline_status.csv is optional -- the collector must not crash if the
    orchestrator didn't write one (e.g. running the CLI by hand). Without it
    there are no status_* columns to report, and the orchestrator owns which
    ones exist, so none are invented here."""
    output_path = tmp_path / "run_summary.csv"
    collector = Nfflu_Results_Collector({"auto-nfflu": True})
    collector.collect_run_summary(
        str(analysis_dir), str(output_path), run_id=RUN_ID, sample_ids=list(SAMPLE_IDS)
    )
    df = pd.read_csv(output_path)
    assert len(df) == len(SAMPLE_IDS)
    assert not [c for c in df.columns if c.startswith("status_")]


def test_collect_mixture_report(analysis_dir, tmp_path):
    """Every sample gets a row, including the two with no mixture report,
    because downstream ingestion reads the file unconditionally."""
    output_path = tmp_path / "mixture_report.csv"
    collector = Nfflu_Results_Collector()
    collector.collect_mixture_report(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path)
    assert set(df["FastQID"]) == set(SAMPLE_IDS)
    indexed = df.set_index("FastQID")
    assert bool(indexed.loc[SAMPLE_STANDARD, "mixture_present"]) is True
    assert pd.isna(indexed.loc[SAMPLE_CONTROL, "mixture_present"])


@pytest.mark.parametrize("layout", ("stage", "sample"))
@pytest.mark.parametrize("auto_mode", (False, True))
def test_symlink_consensus_fastas(tmp_path, layout, auto_mode):
    analysis_dir = build_fixture(tmp_path / layout, layout=layout)
    consensus_dir = Path(layouts.output_path(
        analysis_dir, "bcftools_consensus", sample=SAMPLE_STANDARD, layout=layout,
    )).parent
    for name in (
        f"{SAMPLE_STANDARD}.Segment_1_PB2.PV060478.1.bcftools.consensus.fasta",
        "ORPHAN.consensus.fasta",
    ):
        (consensus_dir / name).write_text(">PB2\nACGT\n")

    output_dir = tmp_path / "symlinks"
    collector = Nfflu_Results_Collector({"layout": layout, "auto-nfflu": auto_mode})
    collector.symlink_consensus_fastas(str(analysis_dir), str(output_dir))

    linked = sorted(os.listdir(output_dir))
    assert linked == sorted(f"{s}.consensus.fasta" for s in SAMPLE_IDS)
    for name in linked:
        assert os.path.islink(output_dir / name)
        sample = name.removesuffix(".consensus.fasta")
        assert os.readlink(output_dir / name) == layouts.output_path(
            analysis_dir, "bcftools_consensus", sample=sample, layout=layout,
        )


def test_collect_nextclade_results_writes_tsv(analysis_dir, tmp_path):
    output_path = tmp_path / "nextclade.tsv"
    collector = Nfflu_Results_Collector()
    collector.collect_nextclade_results(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path, sep="\t")
    assert set(df["sample"]) == set(SAMPLE_IDS)
    assert list(df.columns) == schema.NEXTCLADE_RESULTS_COLUMNS
    assert set(df["nextclade_version"]) == {"3.11.0"}


def _rewrite_nextclade_tsv(analysis_dir, sample, columns):
    """Replace a sample's Nextclade TSV with a single HA row carrying `columns`."""
    tsv_path = glob.glob(os.path.join(str(analysis_dir), "nextclade", sample, "*.nextclade.tsv"))[0]
    row = {"seqName": f"{sample}_segment4_HA", "alignmentScore": 1800, **columns}
    pd.DataFrame([row]).to_csv(tsv_path, sep="\t", index=False)


def test_nextclade_results_have_one_header_whichever_datasets_won(analysis_dir, tmp_path, caplog):
    """H5 and seasonal datasets write different columns. Both land in the
    declared schema; strain-keyed columns are dropped; an undeclared column is
    kept at the end with a warning."""
    _rewrite_nextclade_tsv(analysis_dir, SAMPLE_STANDARD, {
        "clade": "2.3.4.4b",
        "cleavage_site": "HA:341:KRRKR",
        "relativeMutations['A/American_wigeon/North_Carolina/AH0182517/2022'].substitutions": "A1G",
    })
    _rewrite_nextclade_tsv(analysis_dir, SAMPLE_SALVAGE, {
        "clade": "J.2", "subclade": "J.2", "legacy-clade": "3C.2a1b.2a.2a.3a.1", "RBD": 0, "newColumn": "x",
    })
    output_path = tmp_path / "nextclade.tsv"

    with caplog.at_level(logging.WARNING):
        Nfflu_Results_Collector().collect_nextclade_results(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path, sep="\t")
    assert list(df.columns) == schema.NEXTCLADE_RESULTS_COLUMNS + ["newColumn"]
    assert "unexpected_nextclade_columns_found" in caplog.text
    df = df.set_index("sample")
    assert df.loc[SAMPLE_STANDARD, "cleavage_site"] == "HA:341:KRRKR"
    assert pd.isna(df.loc[SAMPLE_STANDARD, "RBD"])
    assert df.loc[SAMPLE_SALVAGE, "RBD"] == 0
    assert pd.isna(df.loc[SAMPLE_SALVAGE, "cleavage_site"])


def test_numeric_looking_clade_labels_pass_through_unchanged(analysis_dir, tmp_path):
    _rewrite_nextclade_tsv(analysis_dir, SAMPLE_STANDARD, {"clade": "2.10", "legacy-clade": "1"})
    output_path = tmp_path / "nextclade.tsv"

    Nfflu_Results_Collector().collect_nextclade_results(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path, sep="\t", dtype=str).set_index("sample")
    assert df.loc[SAMPLE_STANDARD, "clade"] == "2.10"
    assert df.loc[SAMPLE_STANDARD, "legacy-clade"] == "1"


def test_collect_nextclade_results_handles_empty_nextclade_without_crashing(tmp_path):
    """When nextclade produced no usable calls (empty/absent nextclade
    dir), collect_nextclade_results must not raise -- auto-nfflu calls it
    before collect_run_summary, so a crash here would block the summary."""
    analysis_dir = tmp_path / "empty_analysis"
    (analysis_dir / "nextclade").mkdir(parents=True)
    output_path = tmp_path / "nested" / "nextclade.tsv"  # parent dir does not exist yet

    collector = Nfflu_Results_Collector()
    collector.collect_nextclade_results(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path, sep="\t")
    assert df.empty
    assert list(df.columns) == schema.NEXTCLADE_RESULTS_COLUMNS


def test_a_nextclade_tsv_without_a_clade_column_is_skipped(analysis_dir, tmp_path):
    """A TSV missing the columns the collector indexes must be skipped rather
    than raise: the public entry point has no error handling above it, so a
    KeyError here would take out the whole of auto-nfflu's post-analysis."""
    tsv_path = glob.glob(os.path.join(str(analysis_dir), "nextclade", SAMPLE_CONTROL, "*.nextclade.tsv"))[0]
    with open(tsv_path, "w") as f:
        f.write("seqName\tsomethingElse\nS2_segment4_HA\t1\n")
    output_path = tmp_path / "nextclade.tsv"

    Nfflu_Results_Collector().collect_nextclade_results(str(analysis_dir), str(output_path))

    # The other three samples still come through.
    df = pd.read_csv(output_path, sep="\t")
    assert set(df["sample"]) == set(SAMPLE_IDS) - {SAMPLE_CONTROL}


@pytest.mark.parametrize("layout", ["stage", "sample"])
def test_collect_genoflu_results_writes_tsv(tmp_path, layout):
    """Samples without a readable GenoFLU file get no row, and the sample name comes from the file name."""
    analysis_dir = build_fixture(tmp_path / layout, layout=layout)
    genoflu_path = Path(layouts.output_path(analysis_dir, "genoflu", sample=SAMPLE_STANDARD, layout=layout))
    genoflu_path.write_text(genoflu_path.read_text().replace(f"\n{SAMPLE_STANDARD}\t", "\n7\t"))
    Path(layouts.output_path(analysis_dir, "genoflu", sample=SAMPLE_SALVAGE, layout=layout)).write_text("")
    output_path = tmp_path / "nested" / "genoflu.tsv"

    Nfflu_Results_Collector({"layout": layout}).collect_genoflu_results(str(analysis_dir), str(output_path))

    df = pd.read_csv(output_path, sep="\t", dtype=str)
    assert list(df.columns) == schema.GENOFLU_RESULTS_COLUMNS
    assert set(df["sample"]) == set(SAMPLE_IDS) - {SAMPLE_CONTROL, SAMPLE_SALVAGE}
    assert df.set_index("sample").loc[SAMPLE_STANDARD, "Genotype"] == "B3.6"
    assert set(df["genoflu_version"]) == {"1.8.1"}


def test_collect_genoflu_results_writes_a_header_when_there_are_none(tmp_path):
    output_path = tmp_path / "genoflu.tsv"
    Nfflu_Results_Collector().collect_genoflu_results(str(tmp_path / "empty_analysis"), str(output_path))
    assert output_path.read_text() == "\t".join(schema.GENOFLU_RESULTS_COLUMNS) + "\n"


def test_collect_run_summary_creates_missing_output_directory(analysis_dir, tmp_path):
    output_path = tmp_path / "does" / "not" / "exist" / "run_summary.csv"
    collector = Nfflu_Results_Collector()
    collector.collect_run_summary(str(analysis_dir), str(output_path))
    assert output_path.exists()


def test_both_layouts_produce_the_same_run_summary(tmp_path):
    """The per-sample layout auto-nfflu migrates to next is exercised here
    against the same fixture data, so switching config["layout"] is a
    tested change rather than an untried one."""
    outputs = {}
    for layout in ("stage", "sample"):
        analysis_dir = build_fixture(tmp_path / layout, layout=layout)
        output_path = tmp_path / f"{layout}_run_summary.csv"
        collector = Nfflu_Results_Collector({"layout": layout})
        collector.collect_run_summary(str(analysis_dir), str(output_path), run_id=RUN_ID)
        outputs[layout] = output_path.read_text()

    assert outputs["stage"] == outputs["sample"]
