"""Unit tests for cross_validate_predictions.py.

Exercises the pure-Python `cross_validate()` generator directly with
in-memory dicts — no filesystem writes, no subprocess. Covers each
trigger tool independently (DLP, DSE), the SignalP evidence-only rule,
the DSE T3SS flagging guard, and the `n_prediction_tools_agreeing` count.
"""

import pytest
from cross_validate_predictions import cross_validate


def _dlp_row(locus, ext_prob, om_prob=0.0, **probs):
    """A DeepLocPro row with exactly the columns run_deeplocpro.py emits.

    It emits one probability per class and no summary of them. This helper used to
    supply `max_localization` and `max_probability` too, which production never
    produces -- so every test ran against a field the pipeline could not have, and the
    fallback that silently substituted the extracellular probability was never
    exercised. Do not add keys here that run_deeplocpro.py does not write.
    """
    return {
        "locus_tag": locus,
        "predicted_localization": "Extracellular" if ext_prob >= 0.5 else "Cytoplasmic",
        "extracellular_prob": str(ext_prob),
        "outer_membrane_prob": str(probs.get("outer_membrane_prob", om_prob)),
        "periplasmic_prob": str(probs.get("periplasmic_prob", 0.0)),
        "cytoplasmic_prob": str(probs.get("cytoplasmic_prob", 0.0)),
        "cytoplasmic_membrane_prob": str(probs.get("cytoplasmic_membrane_prob", 0.0)),
    }


def _dse_row(locus, ss_type, max_prob=0.9):
    return {
        "locus_tag": locus,
        "dse_ss_type": ss_type,
        "dse_max_prob": str(max_prob),
    }


def _sp_row(locus, prediction, probability=0.95):
    return {
        "locus_tag": locus,
        "signalp_prediction": prediction,
        "signalp_probability": str(probability),
        "signalp_cs_position": "",
    }


def _run(
    dlp=None,
    dse=None,
    sp=None,
    conf_threshold=0.8,
    ss_component_info=None,
):
    return list(
        cross_validate(
            dlp_data=dlp or {},
            dse_data=dse or {},
            sp_data=sp or {},
            sample_id="sample1",
            conf_threshold=conf_threshold,
            ss_component_info=ss_component_info,
        )
    )


class TestEqualTriggers:
    """DLP and DSE are equal secretion predictors."""

    def test_dlp_alone_marks_secreted(self):
        rows = _run(dlp={"G1": _dlp_row("G1", 0.95)})
        assert len(rows) == 1
        r = rows[0]
        assert r["is_secreted"] is True
        assert r["n_prediction_tools_agreeing"] == 1
        assert r["secretion_evidence"] == "DeepLocPro"

    def test_dse_alone_marks_secreted(self):
        rows = _run(dse={"G1": _dse_row("G1", "T1SS")})
        assert rows[0]["is_secreted"] is True
        assert rows[0]["n_prediction_tools_agreeing"] == 1
        assert rows[0]["secretion_evidence"] == "DeepSecE"

    def test_below_dlp_threshold_not_secreted(self):
        rows = _run(dlp={"G1": _dlp_row("G1", 0.5)}, conf_threshold=0.8)
        assert rows[0]["is_secreted"] is False
        assert rows[0]["n_prediction_tools_agreeing"] == 0
        assert rows[0]["secretion_evidence"] == ""

    def test_dse_non_secreted_not_counted(self):
        rows = _run(dse={"G1": _dse_row("G1", "Non-secreted", max_prob=0.95)})
        assert rows[0]["is_secreted"] is False

    def test_protein_absent_from_dlp_is_not_extracellular(self):
        # A protein withheld from DeepLocPro (e.g. an over-length mega-protein
        # skipped by the length guard) is absent from the DLP dict. cross_validate
        # must handle it without error and not credit DLP for it.
        rows = _run(dse={"G1": _dse_row("G1", "T1SS")})  # G1 present via DSE, absent from DLP
        assert "DeepLocPro" not in rows[0]["secretion_evidence"]
        assert rows[0]["is_secreted"] is True  # DSE still marks it; no crash from the missing DLP row


class TestAgreeingCount:
    """`n_prediction_tools_agreeing` counts only DLP+DSE (0-2)."""

    def test_two_tools_agree(self):
        rows = _run(
            dlp={"G1": _dlp_row("G1", 0.95)},
            dse={"G1": _dse_row("G1", "T1SS")},
        )
        assert rows[0]["n_prediction_tools_agreeing"] == 2
        assert set(rows[0]["secretion_evidence"].split(",")) == {
            "DeepLocPro",
            "DeepSecE",
        }

    def test_signalp_does_not_increment_count(self):
        rows = _run(sp={"G1": _sp_row("G1", "SP(Sec/SPI)")})
        assert rows[0]["n_prediction_tools_agreeing"] == 0
        assert rows[0]["is_secreted"] is False
        assert rows[0]["signalp_supports_secretion"] is True
        assert "SignalP" not in rows[0]["secretion_evidence"]


class TestSignalPEvidenceOnly:
    """SignalP is recorded but does not trigger `is_secreted`."""

    def test_signalp_alone_not_secreted(self):
        rows = _run(sp={"G1": _sp_row("G1", "LIPO(Sec/SPII)")})
        r = rows[0]
        assert r["is_secreted"] is False
        assert r["signalp_supports_secretion"] is True
        assert r["signalp_prediction"] == "LIPO(Sec/SPII)"

    def test_signalp_negative_recorded(self):
        rows = _run(sp={"G1": _sp_row("G1", "OTHER")})
        assert rows[0]["signalp_supports_secretion"] is False

    def test_signalp_plus_dlp_still_counts_one(self):
        """SignalP doesn't contribute to the agreeing count — even
        together with DLP, the count is 1, not 2."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", 0.95)},
            sp={"G1": _sp_row("G1", "SP(Sec/SPI)")},
        )
        assert rows[0]["n_prediction_tools_agreeing"] == 1
        assert rows[0]["secretion_evidence"] == "DeepLocPro"
        assert rows[0]["signalp_supports_secretion"] is True


class TestDseT3ssGuard:
    """DSE T3SS calls are ALWAYS flagged and excluded. DeepSecE cannot
    distinguish injectisome from flagellar T3SS, so it is never trusted for
    T3SS regardless of genome content (now that T3SS is detected by default,
    a genome-content escape hatch would re-admit the flagellar false positives)."""

    def test_dse_t3ss_always_flagged_and_excluded(self):
        rows = _run(dse={"G1": _dse_row("G1", "T3SS")})
        r = rows[0]
        assert r["dse_T3SS_flagged"] is True
        assert r["is_secreted"] is False
        assert r["n_prediction_tools_agreeing"] == 0

    def test_dse_t3ss_flagged_even_alongside_real_secretion(self):
        # A genuine DLP signal still carries the protein; only the DSE T3SS call
        # is discounted. This is the case the old genome-content condition let
        # through (a T3SS-bearing genome) — now it is flagged unconditionally.
        rows = _run(
            dlp={"G1": _dlp_row("G1", 0.95)},
            dse={"G1": _dse_row("G1", "T3SS")},
        )
        r = rows[0]
        assert r["dse_T3SS_flagged"] is True
        assert r["is_secreted"] is True  # DLP carries it
        assert r["n_prediction_tools_agreeing"] == 1  # DSE T3SS not counted

    def test_non_t3ss_dse_calls_count(self):
        rows = _run(dse={"G1": _dse_row("G1", "T1SS")})
        r = rows[0]
        assert r["dse_T3SS_flagged"] is False
        assert r["is_secreted"] is True
        assert r["n_prediction_tools_agreeing"] == 1


class TestT5SSLocalisationRule:
    """Per-component T5SS DLP rules — match real TXSScan biology.

    TXSScan v2 models exactly three T5 subtypes (T5a/b/c), each with one
    HMM-modelled component (the β-barrel/translocator). The DLP rule is
    per (ss_type, gene_name), not per subtype.
    """

    def test_t5a_autotransporter_om_passes(self):
        """T5aSS_PF03797 with OM=0.95 (untethered passenger) passes."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={"G1": ("T5aSS", "T5aSS_PF03797")},
        )
        assert rows[0]["is_secreted"] is True
        assert rows[0]["secretion_evidence"] == "DeepLocPro"

    def test_t5a_autotransporter_extracellular_passes(self):
        """T5aSS_PF03797 with ext=0.95 (cleaved passenger) also passes."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.95, om_prob=0.0)},
            ss_component_info={"G1": ("T5aSS", "T5aSS_PF03797")},
        )
        assert rows[0]["is_secreted"] is True

    def test_t5b_translocator_om_passes(self):
        """T5bSS_translocator (TpsB pore) with OM=0.95 passes — biology."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={"G1": ("T5bSS", "T5bSS_translocator")},
        )
        assert rows[0]["is_secreted"] is True

    def test_t5b_translocator_extracellular_does_NOT_pass(self):
        """The headline correctness fix: a TpsB pore predicted as
        extracellular is biologically wrong — pores live in the outer
        membrane. Don't accept extracellular as evidence for TpsB."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.95, om_prob=0.05)},
            ss_component_info={"G1": ("T5bSS", "T5bSS_translocator")},
        )
        assert rows[0]["is_secreted"] is False
        assert rows[0]["n_prediction_tools_agreeing"] == 0

    @pytest.mark.parametrize(
        "ss_type,gene_name",
        [
            ("T5aSS", "T5aSS_PF03797"),
            ("T5cSS", "T5cSS_PF03895"),
        ],
    )
    def test_t5a_t5c_both_localizations_valid(self, ss_type, gene_name):
        """T5a (cleaved-or-tethered passenger) and T5c (surface-displayed
        trimeric AT) both legitimately localize to either Extracellular
        or Outer membrane. T5b is excluded — its translocator is OM-only."""
        rows_om = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={"G1": (ss_type, gene_name)},
        )
        rows_ext = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.95, om_prob=0.05)},
            ss_component_info={"G1": (ss_type, gene_name)},
        )
        assert rows_om[0]["is_secreted"] is True
        assert rows_ext[0]["is_secreted"] is True

    def test_non_t5_om_protein_does_not_trigger(self):
        """A T1SS component with OM=0.95, ext=0.05 should NOT be flagged
        — T1SS substrates are extracellular, not OM-tethered."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={"G1": ("T1SS", "T1SS_abc")},
        )
        assert rows[0]["is_secreted"] is False
        assert rows[0]["n_prediction_tools_agreeing"] == 0

    def test_unmapped_protein_uses_standard_rule(self):
        """Proteins absent from ss_component_info (neighborhood, not a
        component) get the standard extracellular-only rule. The TpsA
        passenger of T5bSS lands here because TXSScan doesn't model it
        as a system component — and the standard ext-only rule is
        correct biology for the secreted partner."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={},
        )
        assert rows[0]["is_secreted"] is False

    def test_t5a_below_threshold_in_both_does_not_trigger(self):
        """If neither ext nor OM crosses threshold, even T5SS shouldn't pass."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.3, om_prob=0.4)},
            ss_component_info={"G1": ("T5aSS", "T5aSS_PF03797")},
            conf_threshold=0.8,
        )
        assert rows[0]["is_secreted"] is False

    def test_no_ss_components_arg_preserves_old_behaviour(self):
        """Calling cross_validate without ss_component_info kwarg = same
        behaviour as before this change."""
        rows = _run(dlp={"G1": _dlp_row("G1", ext_prob=0.95)})
        assert rows[0]["is_secreted"] is True

    def test_t5_subtype_with_unknown_gene_name_falls_back(self):
        """If MacSyFinder/TXSScan ever emits a new T5 component we
        haven't mapped (e.g. a new T5 subtype model), fall back to the
        safe extracellular-only rule."""
        rows = _run(
            dlp={"G1": _dlp_row("G1", ext_prob=0.05, om_prob=0.95)},
            ss_component_info={"G1": ("T5aSS", "T5aSS_some_future_gene")},
        )
        assert rows[0]["is_secreted"] is False


class TestOutputShape:
    def test_union_of_loci(self):
        """Output should have one row per protein in the union of inputs."""
        rows = _run(
            dlp={"A": _dlp_row("A", 0.5)},
            dse={"B": _dse_row("B", "Non-secreted")},
            sp={"D": _sp_row("D", "OTHER")},
        )
        assert [r["locus_tag"] for r in rows] == ["A", "B", "D"]

    def test_all_required_fields_present(self):
        rows = _run(dlp={"G1": _dlp_row("G1", 0.95)})
        required = {
            "locus_tag",
            "sample_id",
            "is_secreted",
            "n_prediction_tools_agreeing",
            "secretion_evidence",
            "dse_T3SS_flagged",
            "signalp_supports_secretion",
        }
        assert required <= set(rows[0].keys())

    def test_sample_id_propagated(self):
        rows = _run(dlp={"G1": _dlp_row("G1", 0.95)})
        assert rows[0]["sample_id"] == "sample1"


class TestDlpMaxColumns:
    """`dlp_max_probability` must be the largest class probability, not a stand-in.

    Regression for a bug shipped in v1.0.0: `dlp.get("max_probability", ext_prob)` fell
    back to the extracellular probability because run_deeplocpro.py emits no such key,
    so the column silently reported the extracellular probability for every protein.
    On a real 4,423-protein run it was byte-identical to `dlp_extracellular_prob` and
    matched the true row max only for the proteins that happened to be Extracellular.
    """

    def test_max_is_the_winning_class_not_extracellular(self):
        # A cytoplasmic protein: extracellular is the SMALLEST of the five.
        row = _dlp_row("g1", 0.01, om_prob=0.04, periplasmic_prob=0.05, cytoplasmic_prob=0.88)
        out = _run(dlp={"g1": row})[0]
        assert out["dlp_max_probability"] == pytest.approx(0.88)
        assert out["dlp_max_localization"] == "Cytoplasmic"
        assert out["dlp_extracellular_prob"] == pytest.approx(0.01)

    def test_max_agrees_with_extracellular_when_extracellular_wins(self):
        row = _dlp_row("g1", 0.93, om_prob=0.04)
        out = _run(dlp={"g1": row})[0]
        assert out["dlp_max_probability"] == pytest.approx(0.93)
        assert out["dlp_max_localization"] == "Extracellular"

    @pytest.mark.parametrize(
        "winner,column",
        [
            ("Periplasmic", "periplasmic_prob"),
            ("Outer Membrane", "outer_membrane_prob"),
            ("Cytoplasmic Membrane", "cytoplasmic_membrane_prob"),
            ("Cytoplasmic", "cytoplasmic_prob"),
        ],
    )
    def test_every_class_can_win(self, winner, column):
        row = _dlp_row("g1", 0.02, **{column: 0.71})
        out = _run(dlp={"g1": row})[0]
        assert out["dlp_max_localization"] == winner
        assert out["dlp_max_probability"] == pytest.approx(0.71)

    def test_skipped_protein_keeps_its_label_and_reports_no_probability(self):
        # DeepLocPro emits all-zero probabilities for sequences it declined to predict.
        row = _dlp_row("g1", 0.0)
        row["predicted_localization"] = "Not predicted (too long)"
        out = _run(dlp={"g1": row})[0]
        assert out["dlp_max_localization"] == "Not predicted (too long)"
        assert out["dlp_max_probability"] == ""
