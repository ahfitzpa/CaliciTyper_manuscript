"""Automated pytest suite for benchmarking/insilico_pcr scripts."""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import insilico_pcr_panel as pcr


def test_insilico_pcr_polcap_deoxyinosine_and_3prime_clamp():
    """Verify MON431 deoxyinosine ('I') matching and strict 3'-clamp rejection."""
    mon431_concrete = "TGGACGAGGGGCCCCAACCA"
    g2skr_concrete_rc = pcr.revcomp("CCGCCGGCATGTCCGTTGTACAT")
    insert = "ACGT" * 132
    genome = "A" * 500 + mon431_concrete + insert + g2skr_concrete_rc + "T" * 1500

    fwd_mat = pcr._primer_match_matrix("TGGACIAGRGGICCYAAYCA")
    rev_rc_mat = pcr._primer_match_matrix(pcr.revcomp("CCRCCNGCATRHCCRTTRTACAT"))

    hit = pcr.extract_amplicon(
        genome, fwd_mat, rev_rc_mat,
        fwd_len=20, rev_len=23, expected_bp=570,
        max_mismatches=3, three_prime_clamp=2,
    )
    assert hit is not None
    assert hit["full_len"] == 571
    assert hit["trimmed_len"] == 528
    assert hit["fwd_mismatches"] == 0
    assert hit["rev_mismatches"] == 0

    broken_3p = "A" * 500 + mon431_concrete[:-1] + "G" + insert + g2skr_concrete_rc + "T" * 1500
    miss = pcr.extract_amplicon(
        broken_3p, fwd_mat, rev_rc_mat,
        fwd_len=20, rev_len=23, expected_bp=570,
        max_mismatches=3, three_prime_clamp=2,
    )
    assert miss is None


def test_evaluate_amplicon_panel_score_only(tmp_path):
    amp_dir = tmp_path / "amps"
    amp_dir.mkdir()
    (amp_dir / "NoV_GII_PolCap_MON431_G2SKR.trimmed.fasta").write_text(">seq1\nACGT\n>seq2\nACGT\n")

    truth_tsv = tmp_path / "truth.tsv"
    truth_tsv.write_text(
        "query\tgenogroup\torf1_type\torf1_accepted\torf2_type\torf2_accepted\n"
        "seq1\tGII\tGII.P16\taccepted\tGII.4_Sydney\taccepted\n"
        "seq2\tGII\tGII.P12\taccepted\tGII.3\taccepted\n"
    )
    out_eval = tmp_path / "eval_out"
    out_eval.mkdir()
    (out_eval / "NoV_GII_PolCap_MON431_G2SKR.trimmed.min170.tsv").write_text(
        "query\tgenogroup\torf1_type\torf1_accepted\torf2_type\torf2_accepted\n"
        "seq1\tGII\tGII.P16\taccepted\tGII.4\taccepted\n"
        "seq2\tGII\tGII.P12\taccepted\tGII.3\taccepted\n"
    )
    r1 = subprocess.run(
        [
            sys.executable, str(HERE / "evaluate_amplicon_panel.py"),
            "--amplicon-dir", str(amp_dir),
            "--truth-tsv", str(truth_tsv),
            "--outdir", str(out_eval),
            "--mode", "trimmed",
            "--min-sites-grid", "170",
            "--score-only",
        ],
        capture_output=True, text=True, check=True,
    )
    assert "amplicon_accuracy_sweep.tsv" in r1.stdout
    rows = list(csv.DictReader((out_eval / "amplicon_accuracy_sweep.tsv").open(), delimiter="\t"))
    by_level = {r["level"]: r for r in rows}
    assert float(by_level["dual"]["accepted_precision"]) == 1.0
    assert int(by_level["gii4_variant"]["n_accepted"]) == 0


def test_load_excluded_accessions_reads_accession_column(tmp_path):
    # CaliciTyper's reference_accessions.tsv: the accession is column 5, not 1.
    ref = tmp_path / "reference_accessions.tsv"
    ref.write_text("virus\tregion\tgenogroup\ttype\taccession\tnt\n"
                   "norovirus\tORF2\tGII\tGII.4\tJX459908.1\t1623\n")
    excl = pcr.load_excluded_accessions(ref)
    assert {"JX459908.1", "JX459908"} <= excl
    assert "norovirus" not in excl


def test_rtqpcr_specificity_synthetic_and_bucket_mapping():
    import check_rtqpcr_specificity as rtq

    assert rtq.classify_genogroup_bucket("GII", "GIX.1") == "NoV GIX"
    assert rtq.classify_genogroup_bucket("Caliciviridae_Sapovirus_GII", "GII.4") == "Sapovirus"
    assert rtq.classify_genogroup_bucket("GI", "GI.1") == "NoV GI"

    # Build a 2.5 kb synthetic NoV GII template containing QNIF2 + QNIFS + COG2R_rc
    gii_seq = (
        "A" * 1000
        + "ATGTTCAGATGGATGAGATTCTCTGA"  # QNIF2
        + "CCC"
        + "AGCACGTGGGAGGGCGATCG"        # QNIFS
        + "TTTTTTTTTTTTTTTTTTT"
        + pcr.revcomp("TCGACGCCATCTTCATTCACA")  # COG2R rc
        + "C" * 1400
    )
    sav_seq = "ACTG" * 625  # 2,500 nt non-matching sapovirus control
    recs = [("gii_1", gii_seq), ("sav_1", sav_seq)]
    gg_map = {"gii_1": "NoV GII", "sav_1": "Sapovirus"}
    rows = rtq.evaluate_rtqpcr(recs, gg_map)
    by_key = {(r["assay_id"], r["mode"], r["detected_genogroup"]): r for r in rows}
    assert by_key[("ISO15216_GII_QNIF2_COG2R", "primers_plus_probe", "NoV GII")]["n_hits_2kb"] == 1
    assert by_key[("ISO15216_GII_QNIF2_COG2R", "primers_plus_probe", "Sapovirus")]["n_hits_2kb"] == 0
    assert by_key[("ISO15216_GI_QNIF4_NV1LCR", "primers_plus_probe", "NoV GII")]["n_hits_2kb"] == 0


def test_load_excluded_accessions_plain_list(tmp_path):
    ref = tmp_path / "ids.txt"
    ref.write_text("AB039774.1\nAB039775\n")
    assert pcr.load_excluded_accessions(ref) == {"AB039774.1", "AB039774", "AB039775"}
