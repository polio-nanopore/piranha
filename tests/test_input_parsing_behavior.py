import pytest
from pathlib import Path

from piranha.input_parsing import analysis_arg_parsing, input_qc
from piranha.input_parsing import initialising
from piranha.utils.config import (
    KEY_BARCODES,
    KEY_INCLUDE_POSITIVE_REFERENCES,
    KEY_MIN_PCENT,
    KEY_MIN_READS,
    KEY_NEGATIVE,
    KEY_POSITIVE,
    KEY_POSITIVE_REFERENCES,
    KEY_READDIR,
    KEY_REFERENCE_SEQUENCES,
    KEY_RUNID,
    KEY_SAMPLE,
    KEY_SAMPLE_COMPOSITION_TABLE_HEADER_FIELDS,
    KEY_DETAILED_SAMPLE_COMPOSITION_TABLE_HEADER_FIELDS,
    KEY_SAMPLES,
    KEY_REFERENCE_GROUP_VALUES,
    KEY_RUN_PHYLO,
    KEY_TEMPDIR,
)


def test_define_valid_wells_has_96_wells():
    wells = input_qc.define_valid_wells()
    assert len(wells) == 96
    assert "A01" in wells
    assert "H12" in wells


def test_parse_ref_group_values_extracts_annotation():
    description = "REF001 reference_group=Sabin2-related runname=test"
    assert input_qc.parse_ref_group_values(description, "reference_group") == "Sabin2-related"


def test_pattern_match_for_controls_matches_substring():
    samples = ["neg_ctrl_1", "sampleA", "pos_ctrl_2"]
    assert input_qc.pattern_match_for_controls(samples, ["ctrl"]) == (["neg_ctrl_1", "pos_ctrl_2"], [])


@pytest.mark.parametrize(
    "value,expected",
    [
        (None, []),
        ("", []),
        ("S1", ["S1"]),
        ("S1,S2", ["S1", "S2"]),
        (" S1 , S2 ,", ["S1", "S2"]),
        (["S1", "S2"], ["S1", "S2"]),
        ([" S1", "", "S2 "], ["S1", "S2"]),
    ],
)
def test_split_control_arg_handles_strings_and_lists(value, expected):
    assert input_qc.split_control_arg(value) == expected


def test_pattern_match_for_controls_matches_each_name_in_list():
    samples = ["sample01", "sample02", "sample03"]
    matched, unmatched = input_qc.pattern_match_for_controls(samples, ["sample01", "sample03"])
    assert matched == ["sample01", "sample03"]
    assert unmatched == []


def test_pattern_match_for_controls_exact_match_wins_over_substring():
    # sample0 must not also pull in sample01/sample02 when sample0 itself exists
    samples = ["sample0", "sample01", "sample02"]
    matched, unmatched = input_qc.pattern_match_for_controls(samples, ["sample0"])
    assert matched == ["sample0"]
    assert unmatched == []


def test_pattern_match_for_controls_reports_unmatched_names():
    samples = ["sample01", "sample02"]
    matched, unmatched = input_qc.pattern_match_for_controls(samples, ["sample01", "missing"])
    assert matched == ["sample01"]
    assert unmatched == ["missing"]


def test_pattern_match_for_controls_deduplicates_overlapping_patterns():
    samples = ["neg_ctrl_1", "neg_ctrl_2"]
    matched, _ = input_qc.pattern_match_for_controls(samples, ["neg_ctrl_1", "neg_ctrl"])
    assert matched == ["neg_ctrl_1", "neg_ctrl_2"]


def test_check_if_int_and_float_convert_values():
    config = {KEY_MIN_READS: "30", KEY_MIN_PCENT: "15.5"}
    analysis_arg_parsing.check_if_int(KEY_MIN_READS, config)
    analysis_arg_parsing.check_if_float(KEY_MIN_PCENT, config)

    assert config[KEY_MIN_READS] == 30
    assert config[KEY_MIN_PCENT] == 15.5


def test_check_if_int_exits_for_invalid_value():
    config = {KEY_MIN_READS: "not-an-int"}
    with pytest.raises(SystemExit):
        analysis_arg_parsing.check_if_int(KEY_MIN_READS, config)


def test_check_if_float_exits_for_invalid_value():
    config = {KEY_MIN_PCENT: "not-a-float"}
    with pytest.raises(SystemExit):
        analysis_arg_parsing.check_if_float(KEY_MIN_PCENT, config)


def test_check_samples_match_passes(tmp_path: Path):
    epi_csv = tmp_path / "epi.csv"
    epi_csv.write_text("sample,field\nS1,x\nS2,y\n")

    input_qc.check_samples_match(str(epi_csv), ["S1", "S2"])


def test_check_samples_match_exits_when_missing_sample(tmp_path: Path):
    epi_csv = tmp_path / "epi.csv"
    epi_csv.write_text("sample,field\nS1,x\n")

    with pytest.raises(SystemExit):
        input_qc.check_samples_match(str(epi_csv), ["S1", "S2"])


def test_parse_read_dir_sets_parent_and_run_id(tmp_path: Path):
    demux = tmp_path / "demultiplexed"
    barcode_dir = demux / "barcode01"
    barcode_dir.mkdir(parents=True)
    (barcode_dir / "reads_runABC_20260326.fastq").write_text("@r1\nATGC\n+\n!!!!\n")

    config = {
        KEY_BARCODES: ["barcode01"],
        KEY_READDIR: "",
    }

    input_qc.parse_read_dir(str(demux), config)
    assert config[KEY_READDIR] == str(demux)
    assert config[KEY_RUNID] == "runABC"


def test_parse_read_dir_exits_when_no_matching_barcodes(tmp_path: Path):
    demux = tmp_path / "demultiplexed"
    barcode_dir = demux / "barcode02"
    barcode_dir.mkdir(parents=True)
    (barcode_dir / "reads_runABC_20260326.fastq").write_text("@r1\nATGC\n+\n!!!!\n")

    config = {
        KEY_BARCODES: ["barcode01"],
        KEY_READDIR: "",
    }

    with pytest.raises(SystemExit):
        input_qc.parse_read_dir(str(demux), config)


def test_parse_barcodes_csv_sets_samples_and_barcodes(tmp_path: Path):
    barcode_csv = tmp_path / "barcodes.csv"
    barcode_csv.write_text("sample,barcode,EPID\nS1,barcode01,E1\nS2,barcode02,E2\n")

    config = {"cwd": str(tmp_path)}
    input_qc.parse_barcodes_csv(str(barcode_csv), config)

    assert config[KEY_BARCODES] == ["barcode01", "barcode02"]
    assert config[KEY_SAMPLES] == ["S1", "S2"]


def test_parse_barcodes_csv_exits_on_duplicate_barcode(tmp_path: Path):
    barcode_csv = tmp_path / "barcodes.csv"
    barcode_csv.write_text("sample,barcode\nS1,barcode01\nS2,barcode01\n")

    config = {"cwd": str(tmp_path)}
    with pytest.raises(SystemExit):
        input_qc.parse_barcodes_csv(str(barcode_csv), config)


def test_control_group_parsing_sets_include_positive_refs(tmp_path: Path):
    refs = tmp_path / "refs.fasta"
    refs.write_text(">RefA reference_group=Sabin2-related\nATGC\n")

    config = {
        KEY_SAMPLES: ["pos_ctrl_1", "neg_ctrl_1", "sampleA"],
        KEY_POSITIVE: "pos_ctrl",
        KEY_NEGATIVE: "neg_ctrl",
        KEY_POSITIVE_REFERENCES: "RefA",
        KEY_INCLUDE_POSITIVE_REFERENCES: False,
        KEY_REFERENCE_SEQUENCES: str(refs),
    }

    input_qc.control_group_parsing("pos_ctrl", "neg_ctrl", "RefA", config)

    assert "pos_ctrl_1" in config[KEY_POSITIVE]
    assert "neg_ctrl_1" in config[KEY_NEGATIVE]
    assert config[KEY_INCLUDE_POSITIVE_REFERENCES] is True


def test_parse_input_group_populates_reference_headers(tmp_path: Path, monkeypatch):
    barcodes = tmp_path / "barcodes.csv"
    refs = tmp_path / "refs.fasta"

    barcodes.write_text("sample,barcode\nS1,barcode01\n")
    refs.write_text(
        ">RefA reference_group=Sabin2-related\nATGC\n"
        ">RefB reference_group=WPV1\nATGC\n"
    )

    config = {
        "cwd": str(tmp_path),
        "path_to_config": str(tmp_path),
        "reference_group_field": "reference_group",
        "epi_csv": "",
    }

    monkeypatch.setattr(input_qc, "parse_read_dir", lambda readdir, cfg: cfg.update({KEY_RUNID: "run1", KEY_READDIR: str(tmp_path / "demux")}))

    input_qc.parse_input_group(
        barcodes_csv=str(barcodes),
        epi_csv="",
        readdir=str(tmp_path / "demux"),
        reference_sequences=str(refs),
        reference_group_field="reference_group",
        config=config,
    )

    assert config[KEY_REFERENCE_GROUP_VALUES] == ["Sabin2-related", "WPV1"]
    assert KEY_SAMPLE_COMPOSITION_TABLE_HEADER_FIELDS in config
    assert KEY_DETAILED_SAMPLE_COMPOSITION_TABLE_HEADER_FIELDS in config
    assert "Sabin2-related" in config[KEY_SAMPLE_COMPOSITION_TABLE_HEADER_FIELDS]


def test_phylo_group_parsing_true_validates_metadata_columns(tmp_path: Path):
    barcodes = tmp_path / "barcodes.csv"
    barcodes.write_text("sample,barcode\nS1,barcode01\n")
    tempdir = tmp_path / "temp"
    tempdir.mkdir()

    config = initialising.get_defaults()
    config[KEY_TEMPDIR] = str(tempdir)
    config["cwd"] = str(tmp_path)
    config["path_to_config"] = str(tmp_path)

    input_qc.phylo_group_parsing(
        run_phylo_arg=True,
        update_local_database=False,
        supplementary_datadir="",
        phylo_metadata_columns_arg=["sample"],
        barcodes_csv=str(barcodes),
        supplementary_metadata_columns_arg=["country"],
        supplementary_metadata_id_column_arg="name",
        local_database_threshold=10,
        config=config,
    )

    assert config[KEY_RUN_PHYLO] is True


def _control_config(tmp_path: Path, samples, positive="positive", negative="negative"):
    refs = tmp_path / "refs.fasta"
    refs.write_text(">RefA reference_group=Sabin2-related\nATGC\n")
    return {
        KEY_SAMPLES: samples,
        KEY_POSITIVE: positive,
        KEY_NEGATIVE: negative,
        KEY_POSITIVE_REFERENCES: "RefA",
        KEY_INCLUDE_POSITIVE_REFERENCES: False,
        KEY_REFERENCE_SEQUENCES: str(refs),
    }


def test_control_group_parsing_multiple_comma_separated_controls(tmp_path: Path):
    samples = ["pc1", "pc2", "nc1", "nc2", "sampleA"]
    config = _control_config(tmp_path, samples)

    input_qc.control_group_parsing("pc1,pc2", "nc1,nc2", "RefA", config)

    assert config[KEY_POSITIVE] == ["pc1", "pc2"]
    assert config[KEY_NEGATIVE] == ["nc1", "nc2"]
    assert config[KEY_INCLUDE_POSITIVE_REFERENCES] is True


def test_control_group_parsing_multiple_controls_from_config_lists(tmp_path: Path):
    # controls supplied in a config file arrive as lists, with no CLI override
    samples = ["pc1", "pc2", "nc1", "nc2", "sampleA"]
    config = _control_config(tmp_path, samples, positive=["pc1", "pc2"], negative=["nc1", "nc2"])

    input_qc.control_group_parsing(None, None, None, config)

    assert config[KEY_POSITIVE] == ["pc1", "pc2"]
    assert config[KEY_NEGATIVE] == ["nc1", "nc2"]
    assert config[KEY_INCLUDE_POSITIVE_REFERENCES] is True


def test_control_group_parsing_warns_for_missing_control(tmp_path: Path, capsys):
    samples = ["pc1", "nc1", "sampleA"]
    config = _control_config(tmp_path, samples)

    input_qc.control_group_parsing("pc1,pc_missing", "nc1", "RefA", config)

    assert config[KEY_POSITIVE] == ["pc1"]
    out = capsys.readouterr().out
    assert "cannot find positive control" in out
    assert "pc_missing" in out


def test_control_group_parsing_no_positive_found_skips_positive_refs(tmp_path: Path):
    samples = ["nc1", "sampleA"]
    config = _control_config(tmp_path, samples)

    input_qc.control_group_parsing("pc_missing", "nc1", "RefA", config)

    assert config[KEY_POSITIVE] == []
    assert config[KEY_INCLUDE_POSITIVE_REFERENCES] is False


def test_control_group_parsing_exits_when_sample_is_both_pos_and_neg(tmp_path: Path):
    samples = ["ctrl1", "sampleA"]
    config = _control_config(tmp_path, samples)

    with pytest.raises(SystemExit):
        input_qc.control_group_parsing("ctrl1", "ctrl1", "RefA", config)
