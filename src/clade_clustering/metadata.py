import re
import pandas as pd
import json
import warnings

from pathlib import Path

# Accession at the start of an NCBI FASTA name (e.g. "GCA_001189475.1" in
# "GCA_001189475.1_ASM118947v1_genomic.fna")
FASTA_ACCESSION_PATTERN = r"^([^_]+_[^_]+)"


# Metadata kept from the assembly report, by group:
# snake_case name in the report -> column name used in the project
SAMPLE_IDENTITY_COLUMNS = {
    "accession":                                "accession",
    "organism.organism_name":                   "organism",
    "assembly_info.assembly_name":              "assembly_name",
    "assembly_info.biosample.strain":           "strain",
    "assembly_info.biosample.accession":        "biosample",
}

ASSEMBLY_STATUS_COLUMNS = {
    "assembly_info.assembly_status":            "assembly_status",
    "assembly_info.atypical.is_atypical":       "assembly_is_atypical",
    "assembly_info.atypical.warnings":          "assembly_warnings",
    "assembly_info.genome_notes":               "assembly_notes",
}

BIOLOGICAL_COLUMNS = {
    "assembly_info.biosample.lat_lon":          "coordinates",
    "assembly_info.biosample.geo_loc_name":     "country_raw",
    "assembly_info.biosample.collection_date":  "collection_date_raw",
    "assembly_info.biosample.isolation_source": "isolation_source",
    "assembly_info.biosample.host":             "host",
}

QUALITY_CONTROL_COLUMNS = {
    "assembly_info.sequencing_tech":            "sequencing_tech",
    "assembly_stats.total_sequence_length":     "total_sequence_length",
    "assembly_stats.contig_n50":                "contig_n50",
    "assembly_stats.number_of_contigs":         "n_contigs",
    "assembly_info.assembly_level":             "assembly_level",
}

# The order of the groups sets the order of the columns
METADATA_COLUMNS = {
    **SAMPLE_IDENTITY_COLUMNS,
    **ASSEMBLY_STATUS_COLUMNS,
    **BIOLOGICAL_COLUMNS,
    **QUALITY_CONTROL_COLUMNS,
}

# Fields NCBI omits from a record when they are empty: json_normalize only
# creates the column if at least one assembly has the field (e.g. no
# "atypical" block when no assembly is atypical). Missing, they become empty
# columns; any other missing column is a schema change and raises.
OPTIONAL_METADATA_COLUMNS = {
    "assembly_info.atypical.is_atypical",
    "assembly_info.atypical.warnings",
    "assembly_info.genome_notes",
    "assembly_info.biosample.strain",
    "assembly_info.biosample.lat_lon",
    "assembly_info.biosample.geo_loc_name",
    "assembly_info.biosample.collection_date",
    "assembly_info.biosample.isolation_source",
    "assembly_info.biosample.host",
}

# Columns of the metadata table after the derived fields are built
FINAL_METADATA_COLUMNS = [
    "accession", "organism", "assembly_name",
    "strain", "biosample", "assembly_status", "assembly_is_atypical",
    "assembly_warnings", "assembly_notes", "country", "coordinates",
    "year", "isolation_source", "host",
    "sequencing_tech", "total_sequence_length", "size_mb",
    "contig_n50", "n_contigs", "assembly_level",
]


def read_assembly_report(assembly_report_path: Path) -> pd.DataFrame:
    """
    Read the NCBI Datasets assembly report into a flat DataFrame.

    Each line of the JSONL file is the nested JSON record of one assembly.
    Nested fields are flattened into dot-separated columns (e.g.
    "assemblyInfo.biosample.strain"); column names are kept as written by
    NCBI, in camelCase.

    Args:
        assembly_report_path: assembly_data_report.jsonl from an NCBI Datasets
            genome package.

    Returns:
        DataFrame with one row per assembly, in file order.
    """
    records = []

    with open(assembly_report_path, 'r') as f:
        for line in f:
            records.append(json.loads(line))

    return pd.json_normalize(records)


def _to_snake(name: str) -> str:
    """
    Convert a camelCase/PascalCase column name to snake_case.

    Each dot-separated part is converted on its own, so the dots introduced by
    pandas.json_normalize are kept (e.g. "assemblyInfo.biosample.geoLocName"
    becomes "assembly_info.biosample.geo_loc_name").

    Args:
        name: Column name as written by NCBI.

    Returns:
        The column name in snake_case.
    """
    parts = name.split(".")
    snake_parts = []

    for part in parts:
        part = re.sub(r"(.)([A-Z][a-z]+)", r"\1_\2", part)
        part = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", part)
        snake_parts.append(part.lower())

    return ".".join(snake_parts)


def select_metadata_columns(df_raw: pd.DataFrame) -> pd.DataFrame:
    """
    Keep the metadata used downstream and give it the project's column names.

    Column names of the report are converted to snake_case; the keys of
    METADATA_COLUMNS are then kept, in that order (sample identity, assembly
    status, biological context and quality control), and renamed to its
    values (e.g. "assembly_stats.number_of_contigs" -> "n_contigs").
    Columns in OPTIONAL_METADATA_COLUMNS that no assembly has are added
    empty, with a warning.

    Args:
        df_raw: Assembly report as returned by read_assembly_report.

    Returns:
        DataFrame with the columns named by the values of METADATA_COLUMNS,
        one row per assembly.

    Raises:
        ValueError: If a required key of METADATA_COLUMNS (not in
            OPTIONAL_METADATA_COLUMNS) is missing from the report, e.g. after
            a change in the NCBI schema.

    Warns:
        UserWarning: If optional columns are missing and added empty.
    """
    df_norm = df_raw.rename(columns=_to_snake)

    missing_columns = [col for col in METADATA_COLUMNS if col not in df_norm.columns]

    missing_required = [col for col in missing_columns if col not in OPTIONAL_METADATA_COLUMNS]
    if missing_required:
        raise ValueError(
            "Expected columns missing from the NCBI assembly report: "
            f"{missing_required}"
        )

    if missing_columns:
        warnings.warn(
            f"Optional columns absent from every assembly, added empty: {missing_columns}"
        )

    return df_norm.reindex(columns=list(METADATA_COLUMNS)).rename(columns=METADATA_COLUMNS)


def derive_metadata_fields(df_selected: pd.DataFrame) -> pd.DataFrame:
    """
    Derive the cleaned fields from the selected metadata and keep the final columns.

    - country: text of country_raw before the first ":" (e.g. "India: Delhi"
      -> "india"), lowercased and stripped.
    - year: first 4-digit number in collection_date_raw, kept as text.
    - size_mb: total_sequence_length in megabases.
    - contig_n50 and n_contigs: converted to numbers.

    Values that cannot be parsed become missing instead of raising. The raw
    country and collection date columns are dropped.

    Args:
        df_selected: Metadata as returned by select_metadata_columns.

    Returns:
        A new DataFrame with the columns in FINAL_METADATA_COLUMNS, one row per
        assembly; df_selected is left unchanged.
    """
    df_meta = df_selected.assign(
        country=(
            df_selected["country_raw"]
            .astype("string").str.lower()
            .str.extract(r"([^:]+)")[0]
            .str.strip()
        ),
        year=(
            df_selected["collection_date_raw"]
            .astype("string").str.extract(r"(\d{4})")[0]
        ),
        size_mb=pd.to_numeric(df_selected["total_sequence_length"], errors="coerce") / 1e6,
        contig_n50=pd.to_numeric(df_selected["contig_n50"], errors="coerce"),
        n_contigs=pd.to_numeric(df_selected["n_contigs"], errors="coerce"),
    )

    return df_meta[FINAL_METADATA_COLUMNS]


def index_fasta_files(genomes_dir: Path) -> pd.DataFrame:
    """
    List the FASTA files (*.fna) of the downloaded genomes.

    Only the file name is kept, not the full path, so the table stays valid
    when the project is moved to another machine.

    Args:
        genomes_dir: Directory with every downloaded genome. QC does not move
            files, so excluded genomes are expected here too.

    Returns:
        DataFrame with the columns accession (taken from the start of the file
        name) and fasta_filename, one row per file, sorted by name.
    """
    fasta_files = sorted(genomes_dir.glob("*.fna"))

    fasta_filenames = pd.Series([path.name for path in fasta_files], dtype="str")

    return pd.DataFrame({
        "accession": fasta_filenames.str.extract(FASTA_ACCESSION_PATTERN, expand=False),
        "fasta_filename": fasta_filenames,
    })


def merge_metadata_with_fastas(df_meta: pd.DataFrame, df_files: pd.DataFrame) -> pd.DataFrame:
    """
    Attach to each assembly the name of its FASTA file.

    Every assembly in df_meta must have exactly one FASTA. FASTA files without
    metadata are left out, with a warning.

    Args:
        df_meta: Metadata as returned by derive_metadata_fields.
        df_files: FASTA files as returned by index_fasta_files.

    Returns:
        df_meta with a fasta_filename column, same rows in the same order.

    Raises:
        ValueError: If any assembly has no FASTA file.
        pandas.errors.MergeError: If an accession appears more than once in
            either table (e.g. the same genome in two directories).

    Warns:
        UserWarning: If any FASTA file has no metadata.
    """
    without_fasta = ~df_meta["accession"].isin(df_files["accession"])
    if without_fasta.any():
        accessions = df_meta.loc[without_fasta, "accession"].tolist()
        raise ValueError(
            f"{len(accessions)} assemblies have metadata but no FASTA, e.g. {accessions[:3]}"
        )

    without_metadata = ~df_files["accession"].isin(df_meta["accession"])
    if without_metadata.any():
        filenames = df_files.loc[without_metadata, "fasta_filename"].tolist()
        warnings.warn(
            f"{len(filenames)} FASTA files have no metadata and are left out, e.g. {filenames[:3]}"
        )

    return df_meta.merge(df_files, on="accession", how="left", validate="one_to_one")
