"""Test suite for CodonForge."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from codonforge import (
    CodonUsage,
    ConstraintConfig,
    OptimizationResult,
    OptimizeConfig,
    SeqRecord,
    greedy_optimize,
    load_table,
    optimize,
    read_fasta,
    scan,
    translate,
    write_fasta,
)
from codonforge.cli import build_parser, main
from codonforge.constraints import (
    find_homopolymers,
    find_restriction_sites,
    gc_windows,
    resolve_enzymes,
)
from codonforge.genetic_code import (
    AA_TO_CODONS,
    normalize_dna,
    reverse_complement,
)
from codonforge.tables import BUILTIN_TABLES, list_tables

INS_CDS = (
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAG"
    "CCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGG"
    "CTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGG"
    "GGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAAC"
    "AATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)


class TestGeneticCode:
    def test_translate_insulin_start_and_stop(self):
        protein = translate(INS_CDS)
        assert protein.startswith("MALW")
        assert protein.endswith("*")
        assert len(protein) == len(INS_CDS) // 3

    def test_reverse_complement_is_an_involution(self):
        assert reverse_complement(reverse_complement(INS_CDS)) == INS_CDS

    def test_normalize_dna_accepts_rna_and_lowercase(self):
        assert normalize_dna("auggcc") == "ATGGCC"

    def test_every_sense_codon_maps_to_a_single_amino_acid(self):
        for codons in AA_TO_CODONS.values():
            amino_acid = {translate(codon) for codon in codons}
            assert len(amino_acid) == 1

    def test_internal_stop_in_protein_is_rejected(self):
        with pytest.raises(ValueError):
            optimize("MALA*W", load_table("ecoli"), OptimizeConfig(), is_protein=True)

    def test_trailing_stop_is_translated(self):
        assert translate("ATGTAA") == "M*"


class TestSeqIO:
    def test_fasta_roundtrip(self, tmp_path: Path):
        path = tmp_path / "seq.fa"
        write_fasta([SeqRecord("g1", "demo", INS_CDS)], path)
        record = read_fasta(path)[0]
        assert record.id == "g1"
        assert record.sequence == INS_CDS

    def test_multiline_fasta_is_joined(self, tmp_path: Path):
        path = tmp_path / "seq.fa"
        path.write_text(">x\nATGG\nCCTA\nA\n", encoding="utf-8")
        assert read_fasta(path)[0].sequence == "ATGGCCTAA"


class TestUsage:
    @pytest.fixture
    def table(self):
        return load_table("ecoli")

    def test_bundled_tables_are_listed(self):
        keys = {row["key"] for row in list_tables()}
        assert {"ecoli", "human", "yeast"} <= keys == set(BUILTIN_TABLES)

    def test_table_metadata(self, table):
        assert table.total_codons == 2330943
        assert table.metadata["source"].startswith("Kazusa")

    def test_rscu_sums_to_number_of_synonyms(self, table):
        from codonforge.genetic_code import AA_TO_CODONS

        for codons in AA_TO_CODONS.values():
            total = sum(table.rscu(codon) for codon in codons)
            assert total == pytest.approx(len(codons), rel=1e-9)

    def test_cai_in_unit_interval(self, table):
        assert 0.0 < table.cai(INS_CDS) <= 1.0

    def test_gc_and_gc3s(self, table):
        assert table.gc(INS_CDS) == pytest.approx(0.6456, abs=1e-3)
        assert 0.0 <= table.gc3s(INS_CDS) <= 1.0

    def test_enc_range(self, table):
        assert 20.0 <= table.enc(INS_CDS) <= 61.0

    def test_table_json_roundtrip(self, table, tmp_path: Path):
        path = tmp_path / "table.json"
        table.to_json(path)
        restored = load_table(path)
        assert restored.counts == table.counts

    def test_from_records_rejects_empty_input(self):
        with pytest.raises(ValueError):
            CodonUsage.from_records([])


class TestConstraints:
    def test_ecori_site_found_on_both_strands(self):
        enzymes = resolve_enzymes(["EcoRI"])
        hits = find_restriction_sites("AAAAGAATTCAAAA", enzymes)
        assert len(hits) == 1
        hits = find_restriction_sites("AAAAGAATTCTTTT", enzymes)
        assert len(hits) == 1

    def test_palindromic_and_asymmetric_enzymes(self):
        enzymes = resolve_enzymes(["BsaI", "EcoRI"])
        hits = find_restriction_sites("AAAAGGTCTCAAAA", enzymes)
        assert {hit["enzyme"] for hit in hits} == {"BsaI"}

    def test_homopolymer_threshold_is_inclusive(self):
        assert find_homopolymers("CCCAAAAAA", 6) == [{"base": "A", "start": 3, "length": 6}]
        assert find_homopolymers("CCCAAAAA", 6) == []

    def test_gc_windows_sliding_sum(self):
        windows = gc_windows("GCGCATAT", 4)
        assert windows[0] == {"start": 0, "gc": 1.0}
        assert windows[-1] == {"start": 4, "gc": 0.0}
        assert len(windows) == 5

    def test_scan_reports_site_violation(self):
        metrics = scan(
            "ATGGCAGAATTCGCTGCTTAA",
            ConstraintConfig(gc_target=None, avoid_shine_dalgarno=False),
        )
        assert metrics["gc_windows"]["outside"] == 0
        assert len(metrics["restriction_sites"]) == 1
        assert metrics["ok"] is False

    def test_scan_flags_homopolymer_and_sd(self):
        metrics = scan(
            "ATGAAAAAAAGGAGGTAA",
            ConstraintConfig(gc_target=None, window=9),
        )
        kinds = {violation["type"] for violation in metrics["violations"]}
        assert {"homopolymer", "shine_dalgarno"} <= kinds


class TestOptimize:
    @pytest.fixture
    def result(self) -> OptimizationResult:
        return optimize(INS_CDS, load_table("ecoli"), OptimizeConfig(beam_width=16))

    def test_protein_is_preserved(self, result):
        assert translate(result.dna) == translate(INS_CDS)

    def test_length_includes_stop(self, result):
        assert len(result.dna) == len(INS_CDS)

    def test_constraints_are_satisfied(self, result):
        assert result.metrics["restriction_site_count"] == 0
        assert result.metrics["gc_windows"]["outside"] == 0
        assert result.metrics["max_homopolymer"] <= 6
        assert result.metrics["shine_dalgarno_count"] == 0
        assert result.violations == []

    def test_cai_improves_on_native(self, result):
        assert result.cai > load_table("ecoli").cai(INS_CDS) + 0.15

    def test_result_serialisation(self, result):
        payload = result.to_dict()
        assert payload["protein_ok"] is True
        assert payload["cai"] == pytest.approx(result.cai)
        assert "dna" not in payload
        assert result.to_dict(include_sequence=True)["dna"] == result.dna

    def test_protein_input_is_accepted(self):
        protein = translate(INS_CDS).rstrip("*")
        result = optimize(protein, load_table("ecoli"), OptimizeConfig(beam_width=8))
        assert translate(result.dna).rstrip("*") == protein

    def test_optimisation_is_deterministic(self):
        cfg = OptimizeConfig(beam_width=8)
        first = optimize(INS_CDS, load_table("yeast"), cfg).dna
        second = optimize(INS_CDS, load_table("yeast"), cfg).dna
        assert first == second

    def test_greedy_baseline_picks_most_frequent_codons(self):
        dna = greedy_optimize(INS_CDS, load_table("ecoli"))
        assert translate(dna) == translate(INS_CDS)
        assert "CTG" in dna  # most frequent leucine codon in E. coli

    def test_invalid_input_is_rejected(self):
        protein_without_start = "ALAW"
        with pytest.raises(ValueError):
            optimize(
                protein_without_start,
                load_table("ecoli"),
                OptimizeConfig(),
                is_protein=True,
            )
        with pytest.raises(ValueError):
            optimize("ATGNNTATG", load_table("ecoli"), OptimizeConfig(), is_protein=False)


class TestCli:
    def test_tables_command(self, capsys):
        assert main(["tables"]) == 0
        assert "ecoli" in capsys.readouterr().out

    def test_optimize_and_check_commands(self, tmp_path: Path, capsys):
        source = tmp_path / "ins.fa"
        write_fasta([SeqRecord("INS", "", INS_CDS)], source)
        output = tmp_path / "ins_opt.fa"
        report = tmp_path / "report.json"
        assert main(["optimize", str(source), "--beam", "8", "--out", str(output),
                     "--report", str(report)]) == 0
        assert output.exists()
        payload = json.loads(report.read_text(encoding="utf-8"))
        assert payload["results"][0]["protein_ok"] is True
        assert payload["results"][0]["ok"] is True
        assert main(["check", str(output), "--strict"]) == 0
        capsys.readouterr()

    def test_check_strict_returns_one_on_violation(self, tmp_path: Path, capsys):
        source = tmp_path / "bad.fa"
        write_fasta([SeqRecord("bad", "", "ATGGAATTCAAAAAATAA")], source)
        assert main(["check", str(source), "--strict"]) == 1

    def test_invalid_gc_value_exits_with_two(self, tmp_path: Path, capsys):
        source = tmp_path / "ins.fa"
        write_fasta([SeqRecord("INS", "", INS_CDS)], source)
        with pytest.raises(SystemExit) as excinfo:
            main(["optimize", str(source), "--gc", "1.5", "--out", str(tmp_path / "x.fa")])
        assert excinfo.value.code == 2

    def test_ui_command_is_registered(self):
        args = build_parser().parse_args(["ui", "--no-browser", "--port", "9001"])
        assert args.func.__name__ == "command_ui"
        assert args.port == 9001
        assert args.no_browser is True


class TestWebUI:
    def test_clean_sequence_strips_fasta_header(self):
        from codonforge.webui import _clean_sequence

        assert _clean_sequence(">gene\nATG GCC\nTAA\n") == "ATGGCCTAA"

    def test_optimize_api_returns_metrics_and_profile(self):
        from codonforge.webui import api_optimize

        data = api_optimize(
            {"sequence": "MFVNQHLCGSHLVEALYLVCGERGFFYTPKT", "host": "ecoli", "beam": 16}
        )
        result = data["result"]
        assert data["input"]["kind"] == "protein"
        assert result["dna"].startswith("ATG")
        assert result["protein_ok"] is True
        assert result["violations"] == []
        assert result["cai"] > 0.9
        assert data["gc_profile"]["points"]

    def test_check_api_reports_ecori_site(self):
        from codonforge.webui import api_check

        data = api_check({"sequence": "ATGGAATTCGCTTAA", "host": "ecoli"})
        metrics = data["input"]["metrics"]
        assert metrics["restriction_site_count"] >= 1
        assert metrics["ok"] is False

    def test_unknown_host_is_rejected(self):
        from codonforge.webui import ApiError, api_optimize

        with pytest.raises(ApiError):
            api_optimize({"sequence": "MALW", "host": "mouse"})

    def test_dna_length_must_be_multiple_of_three(self):
        with pytest.raises(ValueError, match="multiple of three"):
            optimize("ATGGC", load_table("ecoli"))
