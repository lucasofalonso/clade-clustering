import pandas as pd

from clade_clustering import references

REFERENCE = "GCA_000000009.1"

NO_MANUAL = pd.DataFrame({"fasta_filename": ["x.fasta"], "biosample": ["SX"]})


def _audit(catalog: dict, approved: dict, excluded: dict) -> pd.DataFrame:
    df_excluded = pd.DataFrame(excluded).assign(exclusion_reason="duplicate_biosample")
    return references.audit_references(
        pd.DataFrame(catalog),
        pd.DataFrame(approved),
        df_excluded,
        NO_MANUAL,
        manual_fasta_names=set(),
        reference_accession=REFERENCE,
    )


def test_label_moves_to_approved_assembly_of_same_biosample():
    df_audit = _audit(
        catalog={"catalog_name": ["gcf000000001_1_a.fasta"], "clade": ["III"]},
        approved={"accession": ["GCA_000000001.1"], "biosample": ["S1"]},
        excluded={"accession": ["GCF_000000001.1"], "biosample": ["S1"]},
    )
    row = df_audit.iloc[0]

    assert row["decision"] == "label_transferred"
    assert row["anchor_sample_id"] == "GCA_000000001.1"
    assert row["label_transfer_reason"] == references.LABEL_TRANSFER_REASON

    df_anchors = references.build_expert_anchors(df_audit)
    assert df_anchors.to_dict("records") == [{
        "sample_id": "GCA_000000001.1", "clade": "III", "source": "ncbi", "biosample": "S1",
        "original_expert_accession": "GCF_000000001.1", "label_transfer_reason": "same_biosample",
    }]


def test_conflicting_labels_of_a_biosample_give_no_anchor():
    # Excluded RefSeq copy labeled III, approved GenBank assembly labeled IV
    df_audit = _audit(
        catalog={
            "catalog_name": ["gcf000000003_1_c.fasta", "gca000000003_1_c.fasta"],
            "clade": ["III", "IV"],
        },
        approved={"accession": ["GCA_000000003.1"], "biosample": ["S3"]},
        excluded={"accession": ["GCF_000000003.1"], "biosample": ["S3"]},
    ).set_index("sample_id")

    # Both rows flagged, with their original labels, and neither is an anchor
    assert (df_audit["decision"] == "label_conflict").all()
    assert not df_audit["anchor"].any()
    assert df_audit["anchor_sample_id"].isna().all()
    assert df_audit["clade"].to_dict() == {"GCF_000000003.1": "III", "GCA_000000003.1": "IV"}

    # The approved assembly is still aligned, only left out of the anchors
    assert df_audit.at["GCA_000000003.1", "in_alignment"]
    assert references.build_expert_anchors(df_audit.reset_index()).empty
