import csv

import pytest

import AnnotatorCore as core
from AnnotatorCore import MutationStatus, QueryType


def resolve(fields, requested=None):
    headers = core.readheaders([list(fields)])
    return core.resolve_query_type_for_row(list(fields.values()), headers, requested, MutationStatus.SOMATIC)


@pytest.mark.parametrize("marker", ["NA", ".", " N/A ", "null", "", "NULL"])
def test_missing_protein_uses_next_valid_change(marker):
    assert resolve({"HGVSp_Short": marker, "HGVSp": "p.Val600Glu"}) == QueryType.HGVSP
    assert resolve({"HGVSp": marker, "HGVSg": "5:g.1295228G>A"}) == QueryType.HGVSG
    assert resolve({"ALTERATION": marker}) is None
    assert resolve({"HGVSp_Short": marker}, QueryType.HGVSP_SHORT) is None


def test_keep_real_protein_changes_and_indel_alleles():
    assert resolve({"HGVSp_Short": "p.N123A", "HGVSg": "5:g.1295228G>A"}) == QueryType.HGVSP_SHORT
    assert resolve({"ALTERATION": "MSI-H"}) == QueryType.HGVSP_SHORT
    row = dict(zip(core.GENOMIC_CHANGE_HEADERS, ["1", "20", "21", "-", "C"]))
    assert resolve(row) == QueryType.GENOMIC_CHANGE
    row["START_POSITION"] = "NA"
    assert resolve(row) is None
    assert resolve(row, QueryType.GENOMIC_CHANGE) is None


def test_promoter_row_falls_back_to_coordinates(tmp_path, monkeypatch):
    source = tmp_path / "input.maf"
    output = tmp_path / "output.maf"
    source.write_text(
        "SAMPLE_ID\tHugo_Symbol\tHGVSp_Short\tHGVSp\tChromosome\tStart_Position\tEnd_Position\t"
        "Reference_Allele\tTumor_Seq_Allele2\n"
        "S1\tTERT\tNA\t.\t5\t1295228\t1295228\tG\tA\n"
        "S2\tTERT\t.\tNA\t5\t\t1295228\tG\tA\n"
    )
    calls = []

    def capture(query_type, queries, *args):
        calls.extend((query_type, getattr(q, 'genomicLocation', None)) for q in queries)
        return [["True"] for q in queries]

    monkeypatch.setattr(core, "pull_annotations_by_query_type", capture)
    core.processalterationevents(str(source), str(output), "", "NSGCT", {}, False, None, None, False)
    assert calls == [(QueryType.GENOMIC_CHANGE, "5,1295228,1295228,G,A")]
    with output.open() as f:
        assert [r["ANNOTATED"] for r in csv.DictReader(f, delimiter="\t")] == ["True", "False"]
