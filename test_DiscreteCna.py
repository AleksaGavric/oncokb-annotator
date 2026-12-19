import pytest

import AnnotatorCore as core


@pytest.mark.parametrize("value, expected", [
    ("2.0", "Amplification"), ("-2.00", "Deletion"), ("-1.50", "Deletion"),
    ("1.0", "Gain"), ("-1.000", "Loss"),
])
def test_exact_discrete_values(value, expected):
    assert core.get_cna(value, True) == expected
    assert core.get_cna(value) == (None if expected in ("Gain", "Loss") else expected)


def test_never_round_or_coerce_continuous_values():
    for value in ("0.0", "NA", "", "1.99", "2.0000000000000001", "-1.51", "2e0", "2.0.0", "NaN"):
        assert core.get_cna(value, True) is None


@pytest.mark.parametrize("layout", ["gistic", "individual"])
def test_decimal_calls_reach_annotation(tmp_path, monkeypatch, layout):
    source = tmp_path / "calls.tsv"
    output = tmp_path / "out.tsv"
    if layout == "gistic":
        source.write_text("Hugo_Symbol\tS1\nCCND2\t2.0\nPTEN\t-2.0\nKIT\t0.0\nKRAS\tNA\n")
    else:
        source.write_text("SAMPLE_ID\tHUGO_SYMBOL\tCNA\nS1\tCCND2\t2.0\nS1\tPTEN\t-2.0\n")
    sent = []

    def capture(queries, descriptions):
        sent.extend((q.gene.hugoSymbol, q.copyNameAlterationType) for q in queries)
        return [["True"] for q in queries]

    monkeypatch.setattr(core, "pull_cna_info", capture)
    core.process_cna_data(str(source), str(output), "", "NSGCT", {}, False, cna_format=layout)
    assert sent == [("CCND2", "AMPLIFICATION"), ("PTEN", "DELETION")]
