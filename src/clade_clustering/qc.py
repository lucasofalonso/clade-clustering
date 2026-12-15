from pathlib import Path

import pandas as pd


EXCLUDED_GENOMES_REPORT_FILE = "excluded_genomes_report.csv"
QC_PARAMS_FILE = "qc_params.json"   # criteria and counts of the QC run

# Columns of the exclusion report: identity, QC values and the reason
EXCLUSION_REPORT_COLUMNS = [
    "accession", "biosample", "fasta_filename",
    "size_mb", "n_contigs", "assembly_status",
    "assembly_is_atypical", "assembly_warnings", "assembly_notes",
    "exclusion_reason",
]

# Flag column -> reason written in exclusion_reason
EXCLUSION_REASONS = {
    "exclude_missing_qc_data": "missing_qc_data",
    "exclude_size_out_of_range": "size_mb_out_of_range",
    "exclude_fragmented": "n_contigs_above_threshold",
    "exclude_atypical": "atypical_assembly",
    "exclude_duplicate": "duplicate_biosample",
}


def _flag_duplicates(df_meta_files: pd.DataFrame, fails_other: pd.Series) -> pd.Series:
    """
    Flag every assembly of a BioSample except the one to keep.

    The same genome can appear twice, e.g. in GenBank (GCA_) and as its RefSeq
    copy (GCF_). The assembly kept is, in order of preference: one that passes
    the other criteria, with status "current", from GenBank, and the lowest
    accession. Assemblies without a BioSample are never flagged.

    Args:
        df_meta_files: Metadata with the accession, biosample and
            assembly_status columns.
        fails_other: True for the assemblies already excluded by another
            criterion.

    Returns:
        Boolean Series aligned with df_meta_files.
    """
    priority = pd.DataFrame({
        "fails_other": fails_other,
        "not_current": df_meta_files["assembly_status"].ne("current"),
        "is_refseq": df_meta_files["accession"].str.startswith("GCF_"),
        "accession": df_meta_files["accession"],
        "biosample": df_meta_files["biosample"],
    }).sort_values(["fails_other", "not_current", "is_refseq", "accession"])

    # duplicated() keeps the first row of each BioSample, the preferred one
    is_duplicate = priority["biosample"].notna() & priority["biosample"].duplicated()

    return is_duplicate.reindex(df_meta_files.index)


def evaluate_qc(
    df_meta_files: pd.DataFrame,
    size_mb_range: tuple[float, float] | None = (11, 13),
    max_contigs: int | None = 500,
    exclude_atypical: bool = True,
    exclude_duplicates: bool = True,
) -> pd.DataFrame:
    """
    Flag the assemblies that fail the quality criteria, without moving any file.

    Each criterion can be turned off: None for size_mb_range or max_contigs,
    False for exclude_atypical or exclude_duplicates. A disabled criterion
    keeps its flag column, always False.

    - Size: size_mb outside size_mb_range (bounds included).
    - Fragmentation: n_contigs above max_contigs.
    - Atypical: assembly_is_atypical True, as flagged by NCBI; the reasons
      (e.g. "partial", "unverified source organism") are in
      assembly_warnings. Missing means not atypical.
    - Missing data: size_mb or n_contigs missing while its criterion is on;
      such an assembly cannot be checked, so it is excluded.
    - Duplicate: more than one assembly of the same BioSample; one is kept
      (see _flag_duplicates).

    Args:
        df_meta_files: Metadata as returned by merge_metadata_with_fastas.
        size_mb_range: Accepted (min, max) genome size in Mb, or None.
        max_contigs: Largest accepted number of contigs, or None.
        exclude_atypical: Whether assemblies flagged as atypical are excluded.
        exclude_duplicates: Whether only one assembly per BioSample is kept.

    Returns:
        A copy of df_meta_files with one boolean column per flag in
        EXCLUSION_REASONS, exclusion_reason (the reasons joined by "; ",
        empty if none) and passed_qc.
    """
    no_flag = pd.Series(False, index=df_meta_files.index)
    flags = pd.DataFrame({flag: no_flag for flag in EXCLUSION_REASONS})

    if size_mb_range is not None:
        size_mb = df_meta_files["size_mb"]
        flags["exclude_size_out_of_range"] = size_mb.notna() & ~size_mb.between(*size_mb_range)
        flags["exclude_missing_qc_data"] |= size_mb.isna()

    if max_contigs is not None:
        n_contigs = df_meta_files["n_contigs"]
        flags["exclude_fragmented"] = n_contigs > max_contigs
        flags["exclude_missing_qc_data"] |= n_contigs.isna()

    if exclude_atypical:
        flags["exclude_atypical"] = df_meta_files["assembly_is_atypical"] == True  # NaN: not atypical

    # Last, so the copy kept is one that passes the other criteria
    if exclude_duplicates:
        flags["exclude_duplicate"] = _flag_duplicates(df_meta_files, flags.any(axis=1))

    exclusion_reason = flags.apply(
        lambda row: "; ".join(EXCLUSION_REASONS[flag] for flag in flags.columns if row[flag]),
        axis=1,
    )

    return df_meta_files.assign(
        **flags,
        exclusion_reason=exclusion_reason,
        passed_qc=~flags.any(axis=1),
    )


def split_qc_results(df_qc: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Separate the approved assemblies from the exclusion report.

    Args:
        df_qc: Metadata as returned by evaluate_qc.

    Returns:
        A tuple (df_approved, df_excluded), both with a new 0..n-1 index:
        df_approved holds the approved assemblies with the metadata columns
        only (no QC flags); df_excluded holds the excluded ones with
        EXCLUSION_REPORT_COLUMNS.
    """
    qc_columns = [*EXCLUSION_REASONS, "exclusion_reason", "passed_qc"]
    passed = df_qc["passed_qc"]

    df_approved = df_qc.loc[passed].drop(columns=qc_columns).reset_index(drop=True)
    df_excluded = df_qc.loc[~passed, EXCLUSION_REPORT_COLUMNS].reset_index(drop=True)

    return df_approved, df_excluded


def build_manifest(df_approved: pd.DataFrame) -> pd.DataFrame:
    """
    Build the list of approved genomes read by the Parsnp stage (notebook 02).

    Args:
        df_approved: Approved assemblies as returned by split_qc_results.

    Returns:
        DataFrame with the columns accession and fasta_filename, sorted by
        accession, with a new 0..n-1 index.
    """
    return (
        df_approved[["accession", "fasta_filename"]]
        .sort_values("accession")
        .reset_index(drop=True)
    )


def save_qc_outputs(
    df_approved: pd.DataFrame,
    df_excluded: pd.DataFrame,
    df_manifest: pd.DataFrame,
    *,
    sample_metadata_path: Path,
    excluded_report_path: Path,
    manifest_path: Path,
) -> None:
    """
    Save the approved metadata, the exclusion report and the manifest.

    Parent directories are created if needed and existing files are
    overwritten. The paths are keyword-only, so the three files cannot be
    swapped by position.

    Args:
        df_approved: Approved assemblies, saved as parquet.
        df_excluded: Exclusion report, saved as CSV.
        df_manifest: Approved genomes list, saved as CSV.
        sample_metadata_path: Destination of df_approved
            (sample_metadata_clean.parquet).
        excluded_report_path: Destination of df_excluded.
        manifest_path: Destination of df_manifest (approved_genomes.csv).
    """
    for path in [sample_metadata_path, excluded_report_path, manifest_path]:
        path.parent.mkdir(parents=True, exist_ok=True)

    df_approved.to_parquet(sample_metadata_path, index=False)
    df_excluded.to_csv(excluded_report_path, index=False)
    df_manifest.to_csv(manifest_path, index=False)
