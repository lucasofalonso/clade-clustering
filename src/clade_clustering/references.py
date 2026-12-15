import re
from pathlib import Path

import pandas as pd


# Version-independent catalog of biological references, relative to the data
# directory (layout.data). First column (no header): sample name, either an
# old NCBI file name ("gca014638885_1_..._cli.fasta") or the FASTA name of a
# genome outside NCBI ("SRR9007776.pilon.fasta", "558.pilon.fasta"); then
# clade, country and year.
REFERENCE_DIR = Path("reference")
REFERENCE_CATALOG_FILE = "reference_sample_meta.csv"

# BioSamples of the manually added genomes, taken from their SRA runs
# (NCBI SRA run info); used to find the same isolate among the NCBI assemblies
MANUAL_BIOSAMPLES_FILE = "manual_genome_biosamples.csv"

# Old NCBI file name in the catalog -> accession: "gca014638885_1_..." -> "GCA_014638885.1"
CATALOG_ACCESSION_PATTERN = re.compile(r"^(gc[af])(\d+)_(\d+)", re.IGNORECASE)

# Catalog label of the samples without an expert clade
UNLABELED_CLADE = "MG"

# Suffix of the catalog row of the old Parsnp reference
ALIGNMENT_REFERENCE_SUFFIX = ".ref"

# decision: why each catalog row is or is not an anchor
DECISIONS = {
    "anchor": "Expert anchor in this version",
    "label_transferred": "Excluded by QC; its label anchors the approved assembly of the same BioSample",
    "label_conflict": "Expert labels of the same BioSample disagree; not an anchor, review the catalog",
    "excluded_by_qc": "NCBI assembly excluded by the QC of this version",
    "not_in_snapshot": "NCBI assembly absent from the snapshot of this version",
    "duplicate_of_approved_ncbi": "Same BioSample as an approved NCBI assembly",
    "fasta_not_in_manual_dir": "Genome outside NCBI without FASTA in data/manual/incoming",
    "alignment_reference": "Parsnp reference, not a row of the genotype matrix",
    "unlabeled": "No expert clade",
}

AUDIT_COLUMNS = [
    "catalog_name", "sample_id", "source", "role", "clade", "biosample",
    "available", "qc_status", "exclusion_reason", "represented_by",
    "in_alignment", "anchor", "anchor_sample_id", "label_transfer_reason", "decision",
]

# label_transfer_reason of a label moved to another assembly of the same isolate
LABEL_TRANSFER_REASON = "same_biosample"

ANCHOR_COLUMNS = [
    "sample_id", "clade", "source", "biosample",
    "original_expert_accession", "label_transfer_reason",
]


def read_reference_catalog(catalog_path: Path) -> pd.DataFrame:
    """
    Read the catalog of biological references.

    Args:
        catalog_path: reference_sample_meta.csv (see REFERENCE_CATALOG_FILE).

    Returns:
        DataFrame with the columns catalog_name, clade, country and year, all
        as text, in file order.

    Raises:
        FileNotFoundError: If catalog_path does not exist.
        ValueError: If a sample name is empty or repeated, or a row has no clade.
    """
    if not catalog_path.is_file():
        raise FileNotFoundError(f"Reference catalog not found: {catalog_path}")

    df_catalog = pd.read_csv(catalog_path, dtype=str)
    df_catalog = df_catalog.rename(columns={df_catalog.columns[0]: "catalog_name"})

    if df_catalog["catalog_name"].isna().any():
        raise ValueError(f"Reference catalog has rows without a sample name: {catalog_path}")

    duplicated = df_catalog.loc[df_catalog["catalog_name"].duplicated(), "catalog_name"].tolist()
    if duplicated:
        raise ValueError(f"Repeated sample names in the reference catalog: {duplicated}")

    if df_catalog["clade"].isna().any():
        names = df_catalog.loc[df_catalog["clade"].isna(), "catalog_name"].tolist()
        raise ValueError(f"Reference catalog rows without clade: {names}")

    return df_catalog


def read_manual_biosamples(manual_biosamples_path: Path) -> pd.DataFrame:
    """
    Read the BioSamples of the manually added genomes.

    Args:
        manual_biosamples_path: manual_genome_biosamples.csv (see
            MANUAL_BIOSAMPLES_FILE), with at least the columns fasta_filename
            and biosample.

    Returns:
        DataFrame with one row per FASTA file, every column as text.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If a required column is missing, or a FASTA name or a
            BioSample is empty or repeated.
    """
    if not manual_biosamples_path.is_file():
        raise FileNotFoundError(f"Manual genome BioSamples not found: {manual_biosamples_path}")

    df_biosamples = pd.read_csv(manual_biosamples_path, dtype=str)

    for column in ["fasta_filename", "biosample"]:
        if column not in df_biosamples.columns:
            raise ValueError(f"{manual_biosamples_path} has no {column} column.")
        if df_biosamples[column].isna().any() or df_biosamples[column].duplicated().any():
            raise ValueError(f"Empty or repeated values in {column} of {manual_biosamples_path}")

    return df_biosamples


def _catalog_accession(catalog_name: str) -> str | None:
    """
    Accession of a catalog row named after an old NCBI file, or None.

    Args:
        catalog_name: First column of the catalog.

    Returns:
        E.g. "GCA_014638885.1" for "gca014638885_1_fg_ge5_italy_2020_cli.fasta";
        None for names without one (e.g. "SRR9007776.pilon.fasta").
    """
    match = CATALOG_ACCESSION_PATTERN.match(catalog_name)
    if match is None:
        return None

    prefix, number, version = match.groups()
    return f"{prefix.upper()}_{number}.{version}"


def _transfer_labels(df_audit: pd.DataFrame, reference_accession: str) -> pd.DataFrame:
    """
    Keep the expert label of an excluded NCBI assembly on the approved assembly of the same BioSample.

    QC keeps one assembly per BioSample, which may not be the one in the
    catalog (e.g. it excludes the RefSeq copy of an approved GenBank
    assembly). The label then moves to the approved assembly, only when
    unambiguous:

    - the excluded row is an NCBI expert reference with exactly one approved
      assembly of its BioSample (represented_by), which is not the Parsnp
      reference (not a row of the matrix);
    - the labels involved agree: those of every excluded row pointing to the
      same approved assembly and, if it is in the catalog, its own label.
      Otherwise no label is chosen: every row involved, the approved one
      included, gets "label_conflict" and is not an anchor (the approved
      assembly stays in the alignment), for review of the catalog.

    If the approved assembly is in the catalog, its own row already anchors
    it and nothing moves. Otherwise the first pointing row, in catalog order,
    becomes the anchor (decision "label_transferred", anchor_sample_id =
    approved accession, label_transfer_reason = LABEL_TRANSFER_REASON).

    Args:
        df_audit: Audit rows with their first decisions (see audit_references).
        reference_accession: Accession of the Parsnp reference.

    Returns:
        A new DataFrame with the transfers applied; df_audit is left unchanged.
    """
    df_audit = df_audit.copy()

    target = df_audit["represented_by"].astype("string")
    is_candidate = (
        (df_audit["source"] == "ncbi")
        & (df_audit["role"] == "expert")
        & (df_audit["qc_status"] == "excluded")
        & target.notna()
        & ~target.str.contains(";", regex=False).fillna(False)  # more than one approved
        & (target != reference_accession).fillna(False)
    )

    expert_clade = df_audit.loc[df_audit["role"] == "expert"].set_index("sample_id")["clade"]

    for approved_accession, claims in df_audit.loc[is_candidate].groupby("represented_by", sort=False):
        clades = set(claims["clade"])
        in_catalog = approved_accession in expert_clade.index
        if in_catalog:
            clades.add(expert_clade[approved_accession])

        if len(clades) > 1:
            involved = claims.index
            if in_catalog:
                is_approved_row = (df_audit["role"] == "expert") & (df_audit["sample_id"] == approved_accession)
                involved = involved.union(df_audit.index[is_approved_row])
            df_audit.loc[involved, "decision"] = "label_conflict"
            df_audit.loc[involved, "anchor"] = False
            df_audit.loc[involved, "anchor_sample_id"] = pd.NA
            continue

        if in_catalog:
            continue

        first = claims.index[0]
        df_audit.loc[first, "decision"] = "label_transferred"
        df_audit.loc[first, "anchor"] = True
        df_audit.loc[first, "anchor_sample_id"] = approved_accession
        df_audit.loc[first, "label_transfer_reason"] = LABEL_TRANSFER_REASON

    return df_audit


def audit_references(
    df_catalog: pd.DataFrame,
    df_approved: pd.DataFrame,
    df_excluded: pd.DataFrame,
    df_manual_biosamples: pd.DataFrame,
    manual_fasta_names: set[str],
    reference_accession: str,
) -> pd.DataFrame:
    """
    Decide, for one dataset version, which references of the catalog are expert anchors.

    Each catalog row gets the identifier it will have in the genotype matrix
    (sample_id): the accession for NCBI assemblies, the FASTA name for genomes
    outside NCBI (as genotypes.map_samples_to_accessions names them). Then:

    - NCBI expert references are anchors if approved by the QC of the
      version; otherwise the QC status and the exclusion reason are kept.
    - Expert genomes outside NCBI (e.g. the SRR assemblies) are accepted
      without QC, by methodological decision, but only if their FASTA is in
      data/manual/incoming and their BioSample is not already represented by
      an approved NCBI assembly (one representation per isolate).
    - The Parsnp reference is dropped from the matrix, so it is never an anchor.
    - Samples without an expert clade (UNLABELED_CLADE) are never anchors.

    represented_by names the approved NCBI assembly with the same BioSample,
    for rows that are not approved themselves (e.g. a RefSeq copy excluded as
    a duplicate). The label of an excluded NCBI reference then moves to that
    assembly when unambiguous (see _transfer_labels); anchor_sample_id is the
    matrix row each anchor labels. The catalog is not changed.

    Args:
        df_catalog: Catalog as returned by read_reference_catalog.
        df_approved: Approved assemblies of the version, with the columns
            accession and biosample (sample_metadata_clean.parquet).
        df_excluded: Excluded assemblies of the version, with the columns
            accession, biosample and exclusion_reason (exclusion report).
        df_manual_biosamples: As returned by read_manual_biosamples.
        manual_fasta_names: Names of the FASTA files in data/manual/incoming.
        reference_accession: Accession of the Parsnp reference of the version.

    Returns:
        DataFrame with the columns in AUDIT_COLUMNS, one row per catalog row,
        in catalog order.

    Raises:
        ValueError: If two catalog rows get the same sample_id, an expert
            genome outside NCBI has no recorded BioSample, or two anchors
            label the same matrix row or share a BioSample.
    """
    approved_biosample = df_approved.set_index("accession")["biosample"]
    excluded = df_excluded.set_index("accession")
    manual_biosample = df_manual_biosamples.set_index("fasta_filename")["biosample"]
    # BioSample -> approved assemblies (one per BioSample when QC removes duplicates)
    approved_by_biosample = (
        df_approved.dropna(subset=["biosample"])
        .groupby("biosample")["accession"]
        .agg("; ".join)
    )

    rows = []
    for name, clade in zip(df_catalog["catalog_name"], df_catalog["clade"]):
        accession = _catalog_accession(name)
        is_ncbi = accession is not None

        if name.endswith(ALIGNMENT_REFERENCE_SUFFIX):
            role = "alignment_reference"
        elif clade == UNLABELED_CLADE:
            role = "unlabeled"
        else:
            role = "expert"

        row = {
            "catalog_name": name,
            "sample_id": accession if is_ncbi else name,
            "source": "ncbi" if is_ncbi else "manual",
            "role": role,
            "clade": clade,
            "exclusion_reason": pd.NA,
        }

        if is_ncbi:
            if accession in approved_biosample.index:
                row.update(available=True, qc_status="approved",
                           biosample=approved_biosample[accession])
            elif accession in excluded.index:
                row.update(available=True, qc_status="excluded",
                           biosample=excluded.at[accession, "biosample"],
                           exclusion_reason=excluded.at[accession, "exclusion_reason"])
            else:
                row.update(available=False, qc_status="not_in_snapshot", biosample=pd.NA)
        else:
            available = name in manual_fasta_names
            row.update(
                available=available,
                qc_status="accepted_without_qc" if available else "not_applicable",
                biosample=manual_biosample.get(name, pd.NA),
            )

        biosample = row["biosample"]
        is_approved = row["qc_status"] == "approved"
        row["represented_by"] = (
            approved_by_biosample.get(biosample, pd.NA)
            if not is_approved and pd.notna(biosample) else pd.NA
        )

        # Decision, in order of precedence
        if role == "unlabeled":
            decision = "unlabeled"
        elif role == "alignment_reference" or row["sample_id"] == reference_accession:
            decision = "alignment_reference"
        elif is_ncbi:
            decision = {
                "approved": "anchor",
                "excluded": "excluded_by_qc",
                "not_in_snapshot": "not_in_snapshot",
            }[row["qc_status"]]
        elif not row["available"]:
            decision = "fasta_not_in_manual_dir"
        elif pd.isna(biosample):
            raise ValueError(
                f"No BioSample recorded for {name}; add it to {MANUAL_BIOSAMPLES_FILE}."
            )
        elif pd.notna(row["represented_by"]):
            decision = "duplicate_of_approved_ncbi"
        else:
            decision = "anchor"

        row["decision"] = decision
        row["anchor"] = decision == "anchor"
        row["anchor_sample_id"] = row["sample_id"] if row["anchor"] else pd.NA
        row["label_transfer_reason"] = pd.NA
        # NCBI assemblies are aligned if approved; manual genomes only as anchors
        row["in_alignment"] = is_approved if is_ncbi else row["anchor"]
        rows.append(row)

    df_audit = pd.DataFrame(rows, columns=AUDIT_COLUMNS)

    duplicated = df_audit.loc[df_audit["sample_id"].duplicated(keep=False), "catalog_name"].tolist()
    if duplicated:
        raise ValueError(f"Catalog rows with the same sample identifier: {duplicated}")

    df_audit = _transfer_labels(df_audit, reference_accession)

    anchor_ids = df_audit.loc[df_audit["anchor"], "anchor_sample_id"]
    if anchor_ids.duplicated().any():
        repeated = sorted(set(anchor_ids[anchor_ids.duplicated()]))
        raise ValueError(f"Matrix rows labeled by more than one anchor: {repeated}")

    anchor_biosamples = df_audit.loc[df_audit["anchor"], "biosample"].dropna()
    if anchor_biosamples.duplicated().any():
        repeated = sorted(set(anchor_biosamples[anchor_biosamples.duplicated()]))
        raise ValueError(f"Anchors sharing a BioSample: {repeated}")

    return df_audit


def build_expert_anchors(df_audit: pd.DataFrame) -> pd.DataFrame:
    """
    Select the expert anchors of the version from the audit.

    Args:
        df_audit: Audit as returned by audit_references.

    Returns:
        DataFrame with the columns in ANCHOR_COLUMNS, one row per anchor.
        sample_id is the row identifier in the genotype matrix; for a
        transferred label, original_expert_accession is the catalog
        reference it came from and label_transfer_reason says why (empty
        otherwise).
    """
    df_anchors = df_audit.loc[df_audit["anchor"]]
    is_transfer = df_anchors["label_transfer_reason"].notna()

    return pd.DataFrame({
        "sample_id": df_anchors["anchor_sample_id"],
        "clade": df_anchors["clade"],
        "source": df_anchors["source"],
        "biosample": df_anchors["biosample"],
        "original_expert_accession": df_anchors["sample_id"].where(is_transfer),
        "label_transfer_reason": df_anchors["label_transfer_reason"],
    }, columns=ANCHOR_COLUMNS).reset_index(drop=True)


def manual_fastas_for_alignment(df_audit: pd.DataFrame) -> set[str]:
    """
    Names of the manually added FASTA files the audit selected for the alignment.

    Args:
        df_audit: Audit as returned by audit_references or read_reference_audit.

    Returns:
        FASTA file names (e.g. {"SRR18325429.pilon.fasta", ...}).
    """
    selected = (df_audit["source"] == "manual") & df_audit["in_alignment"]
    return set(df_audit.loc[selected, "catalog_name"])


def read_reference_audit(audit_path: Path) -> pd.DataFrame:
    """
    Read the reference audit of a dataset version.

    Args:
        audit_path: reference_audit.csv written by save_reference_audit.

    Returns:
        DataFrame with the columns in AUDIT_COLUMNS.

    Raises:
        FileNotFoundError: If audit_path does not exist.
        ValueError: If a column in AUDIT_COLUMNS is missing.
    """
    if not audit_path.is_file():
        raise FileNotFoundError(f"Reference audit not found, run the audit first: {audit_path}")

    df_audit = pd.read_csv(audit_path, dtype=str)

    missing = [column for column in AUDIT_COLUMNS if column not in df_audit.columns]
    if missing:
        raise ValueError(f"Reference audit is missing columns: {missing}")

    for column in ["available", "in_alignment", "anchor"]:
        df_audit[column] = df_audit[column].map({"True": True, "False": False})

    return df_audit


def save_reference_audit(
    df_audit: pd.DataFrame,
    df_anchors: pd.DataFrame,
    *,
    audit_path: Path,
    anchors_path: Path,
) -> None:
    """
    Write the reference audit and the expert anchors manifest of a version.

    Args:
        df_audit: Audit as returned by audit_references.
        df_anchors: Anchors as returned by build_expert_anchors.
        audit_path: Destination of the audit (layout.reference_audit).
        anchors_path: Destination of the anchors (layout.expert_anchors_manifest).

    Raises:
        FileExistsError: If either file already exists; nothing is written.
    """
    existing = [str(path) for path in [audit_path, anchors_path] if path.exists()]
    if existing:
        raise FileExistsError(f"Audit outputs already exist, not overwritten: {existing}")

    for path in [audit_path, anchors_path]:
        path.parent.mkdir(parents=True, exist_ok=True)

    df_audit.to_csv(audit_path, index=False)
    df_anchors.to_csv(anchors_path, index=False)
