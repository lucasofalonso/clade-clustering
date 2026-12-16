import shutil
import subprocess
from pathlib import Path

import pandas as pd


# Columns of the approved genomes manifest written by qc.build_manifest
MANIFEST_COLUMNS = ["accession", "fasta_filename"]

FASTA_SUFFIXES = {".fna", ".fa", ".fasta"}

# Manually added genomes, relative to the data directory (layout.data);
# versioned in the repository and shared by every dataset version
MANUAL_DIR = Path("manual") / "incoming"

# Parsnp reference: B11220 (clade II), GenBank assembly
REFERENCE_ACCESSION = "GCA_003013715.2"

# Parsnp files: input list under the work directory, alignment in the
# directory of the VCF (layout.parsnp_vcf.parent)
PARSNP_INPUTS_FILE = "parsnp_inputs.txt"
PARSNP_GGR_FILE = "parsnp.ggr"
DEFAULT_PARSNP_THREADS = 64

# Record of what a Parsnp run aligned, under the work directory; a finished
# alignment is reused only if it matches the run requested
PARSNP_RUN_FILE = "parsnp_run.json"

# Genomes added by hand (data/manual/incoming/). Lab genomes: hold-outs for
# the classification of new isolates
LAB_MANUAL_FASTAS = {
    "Ca9.fasta",
    "Ca10.fasta",
    "Ca11.fasta",
    "Ca12.fasta",
    "Ca13.fasta",
    "Ca14.fasta",
}

# Pilon assemblies of SRA runs, clade V references
SRR_MANUAL_FASTAS = {
    "SRR9007776.pilon.fasta",
    "SRR18325429.pilon.fasta",
    "SRR18325430.pilon.fasta",
    "SRR18325431.pilon.fasta",
    "SRR18325432.pilon.fasta",
}

# The directory must hold exactly these 11 files (the v4 alignment used all)
EXPECTED_MANUAL_FASTAS = LAB_MANUAL_FASTAS | SRR_MANUAL_FASTAS

# Candidates of each manual set; for "srr", the reference audit of the
# version (references.py) decides which of them are aligned
MANUAL_SETS = {
    "all": EXPECTED_MANUAL_FASTAS,
    "srr": SRR_MANUAL_FASTAS,
}


def read_manifest(manifest_path: Path) -> pd.DataFrame:
    """
    Read the approved genomes manifest and check that it can drive the download.

    Args:
        manifest_path: approved_genomes.csv written by qc.save_qc_outputs.

    Returns:
        DataFrame with the manifest rows, every column read as text.

    Raises:
        FileNotFoundError: If manifest_path does not exist.
        ValueError: If a column in MANIFEST_COLUMNS is missing, or any
            accession is empty or duplicated.
    """
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Manifest not found: {manifest_path}")

    df_manifest = pd.read_csv(manifest_path, dtype=str)

    missing_columns = [col for col in MANIFEST_COLUMNS if col not in df_manifest.columns]
    if missing_columns:
        raise ValueError(f"Manifest is missing columns: {missing_columns}")

    if df_manifest["accession"].isna().any():
        raise ValueError("Manifest has empty accessions.")

    if df_manifest["accession"].duplicated().any():
        duplicated = df_manifest.loc[df_manifest["accession"].duplicated(), "accession"].tolist()
        raise ValueError(f"Manifest has duplicated accessions, e.g. {duplicated[:3]}")

    return df_manifest


def find_manual_fastas(
    manual_dir: Path,
    expected_names: set[str] = EXPECTED_MANUAL_FASTAS,
) -> list[Path]:
    """
    Find the manually added FASTA files and check that they are exactly the expected ones.

    Files with a suffix in FASTA_SUFFIXES are searched in manual_dir and its
    subdirectories.

    Args:
        manual_dir: Directory with the manually added genomes
            (data/manual/incoming).
        expected_names: File names that must be present, and nothing else.

    Returns:
        Paths of the FASTA files, sorted.

    Raises:
        ValueError: If two files share a name, or a file not in
            expected_names is present.
        FileNotFoundError: If a file in expected_names is missing (they are
            versioned in the repository, so the clone may be incomplete).
    """
    manual_fastas = sorted(
        path
        for path in manual_dir.rglob("*")
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES
    )
    names = [path.name for path in manual_fastas]

    if len(names) != len(set(names)):
        raise ValueError(f"Manual FASTA files with the same name in {manual_dir}")

    missing = sorted(expected_names - set(names))
    if missing:
        raise FileNotFoundError(
            f"Manual FASTA files missing from {manual_dir}: {missing}. "
            "They are versioned in the repository; check that the clone is complete."
        )

    unexpected = sorted(set(names) - expected_names)
    if unexpected:
        raise ValueError(f"Unexpected manual FASTA files in {manual_dir}: {unexpected}")

    return manual_fastas


def select_reference(
    ncbi_fastas: dict[str, Path],
    accession: str = REFERENCE_ACCESSION,
) -> Path:
    """
    Pick the FASTA of the reference genome among the downloaded ones.

    Args:
        ncbi_fastas: Dict accession -> FASTA, as returned by
            ncbi.find_rehydrated_fastas.
        accession: Accession of the reference.

    Returns:
        Path of the reference FASTA.

    Raises:
        ValueError: If the reference is not among the downloaded genomes
            (e.g. it was excluded by QC or left out of the manifest).
    """
    if accession not in ncbi_fastas:
        raise ValueError(f"Reference {accession} is not among the downloaded genomes.")

    return ncbi_fastas[accession]


def plan_parsnp_inputs(
    ncbi_fastas: dict[str, Path],
    manual_fastas: list[Path],
    reference_fasta: Path,
) -> list[Path]:
    """
    List the genomes aligned against the reference by Parsnp (its -d input).

    The reference is passed to Parsnp on its own (-r), so it is left out of
    this list. NCBI genomes come first, sorted by path, then the manual ones.
    Nothing is written to disk.

    Args:
        ncbi_fastas: Dict accession -> FASTA, as returned by
            ncbi.find_rehydrated_fastas.
        manual_fastas: Manually added genomes, as returned by
            find_manual_fastas; an empty list leaves them out of the
            alignment.
        reference_fasta: Reference FASTA, as returned by select_reference.

    Returns:
        Paths of the input genomes, without the reference.

    Raises:
        ValueError: If the reference is not among the NCBI genomes, or two
            input files share a name (Parsnp names samples after the file).
    """
    ncbi_paths = sorted(ncbi_fastas.values())

    if reference_fasta not in ncbi_paths:
        raise ValueError(f"Reference {reference_fasta.name} is not among the NCBI genomes.")

    input_fastas = [path for path in ncbi_paths if path != reference_fasta] + list(manual_fastas)

    names = [path.name for path in [reference_fasta, *input_fastas]]
    duplicated = sorted({name for name in names if names.count(name) > 1})
    if duplicated:
        raise ValueError(f"FASTA files with the same name in the alignment: {duplicated[:10]}")

    return input_fastas


def describe_alignment(
    ncbi_accessions: list[str],
    manual_names: list[str],
    reference_accession: str = REFERENCE_ACCESSION,
) -> dict:
    """
    Describe what a Parsnp run aligns, to compare a finished alignment with a new request.

    Args:
        ncbi_accessions: Accessions of the NCBI genomes (the manifest),
            reference included or not.
        manual_names: File names of the manual genomes aligned.
        reference_accession: Accession of the reference.

    Returns:
        Dict with "reference_accession", "ncbi_accessions" (sorted, without
        the reference) and "manual_fastas" (sorted), ready for JSON.
    """
    return {
        "reference_accession": reference_accession,
        "ncbi_accessions": sorted(set(ncbi_accessions) - {reference_accession}),
        "manual_fastas": sorted(manual_names),
    }


def write_parsnp_inputs(input_fastas: list[Path], list_path: Path) -> None:
    """
    Write the Parsnp input list (-d): one absolute FASTA path per line.

    Paths are resolved on the machine that runs this function, so the list
    must be written where Parsnp will run. The list is derived from the plan
    and is rewritten if it already exists.

    Args:
        input_fastas: Genomes to align, as returned by plan_parsnp_inputs.
        list_path: Destination (e.g. layout.work / PARSNP_INPUTS_FILE); its
            directory is created if needed.

    Raises:
        ValueError: If input_fastas is empty.
        FileNotFoundError: If any FASTA does not exist.
    """
    if not input_fastas:
        raise ValueError("No genome to align.")

    missing = [str(path) for path in input_fastas if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} input FASTA files not found, e.g. {missing[:3]}")

    list_path.parent.mkdir(parents=True, exist_ok=True)
    list_path.write_text("".join(f"{path.resolve()}\n" for path in input_fastas))


def build_parsnp_command(
    input_list_path: Path,
    reference_fasta: Path,
    out_dir: Path,
    threads: int = DEFAULT_PARSNP_THREADS,
    parsnp_bin: str | None = None,
) -> list[str]:
    """
    Build the Parsnp command, without running it (e.g. for a dry run).

    Args:
        input_list_path: List written by write_parsnp_inputs (-d).
        reference_fasta: Reference genome (-r), as returned by
            select_reference.
        out_dir: Output directory (-o); Parsnp creates it.
        threads: Number of threads (-p).
        parsnp_bin: Parsnp executable; by default the "parsnp" found on
            PATH, or the bare name "parsnp" if there is none.

    Returns:
        The command as a list of arguments.
    """
    if parsnp_bin is None:
        parsnp_bin = shutil.which("parsnp") or "parsnp"

    return [
        parsnp_bin,
        "-d", str(input_list_path),
        "-r", str(reference_fasta),
        "-o", str(out_dir),
        "-p", str(threads),
    ]


def run_parsnp(
    input_list_path: Path,
    reference_fasta: Path,
    out_dir: Path,
    threads: int = DEFAULT_PARSNP_THREADS,
    parsnp_bin: str | None = None,
) -> Path:
    """
    Run Parsnp and check that it wrote the alignment (parsnp.ggr).

    Every input is checked before Parsnp starts. If Parsnp fails, out_dir is
    left as it is, for inspection; it is never deleted.

    Args:
        input_list_path: List written by write_parsnp_inputs.
        reference_fasta: Reference genome, as returned by select_reference.
        out_dir: Output directory; it must not exist yet.
        threads: Number of threads.
        parsnp_bin: Parsnp executable; by default the "parsnp" on PATH.

    Returns:
        Path of parsnp.ggr in out_dir.

    Raises:
        FileExistsError: If out_dir already exists (a previous run).
        FileNotFoundError: If the input list, a FASTA it lists or the
            reference does not exist.
        RuntimeError: If the Parsnp executable is not found, or Parsnp ends
            without writing a non-empty parsnp.ggr.
        subprocess.CalledProcessError: If Parsnp fails.
    """
    if out_dir.exists():
        raise FileExistsError(f"Parsnp output directory already exists, review it first: {out_dir}")

    if not input_list_path.is_file():
        raise FileNotFoundError(f"Parsnp input list not found: {input_list_path}")

    listed = [Path(line) for line in input_list_path.read_text().splitlines() if line.strip()]
    missing = [str(path) for path in [*listed, reference_fasta] if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} FASTA files not found, e.g. {missing[:3]}")

    cmd = build_parsnp_command(input_list_path, reference_fasta, out_dir, threads, parsnp_bin)
    if shutil.which(cmd[0]) is None:
        raise RuntimeError(f"Parsnp executable not found: {cmd[0]}")

    out_dir.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(cmd, check=True)

    ggr_path = out_dir / PARSNP_GGR_FILE
    if not ggr_path.is_file() or ggr_path.stat().st_size == 0:
        raise RuntimeError(f"Parsnp finished without a non-empty {PARSNP_GGR_FILE} in {out_dir}")

    return ggr_path


def build_harvesttools_command(
    ggr_path: Path,
    vcf_path: Path,
    harvesttools_bin: str | None = None,
) -> list[str]:
    """
    Build the HarvestTools command that converts the Parsnp alignment into a VCF, without running it.

    Args:
        ggr_path: parsnp.ggr, as returned by run_parsnp (-i).
        vcf_path: VCF to write (-V).
        harvesttools_bin: HarvestTools executable; by default the
            "harvesttools" found on PATH, or the bare name if there is none.

    Returns:
        The command as a list of arguments.
    """
    if harvesttools_bin is None:
        harvesttools_bin = shutil.which("harvesttools") or "harvesttools"

    return [harvesttools_bin, "-i", str(ggr_path), "-V", str(vcf_path)]


def run_harvesttools(
    ggr_path: Path,
    vcf_path: Path,
    harvesttools_bin: str | None = None,
) -> Path:
    """
    Run HarvestTools to write the VCF of the alignment and check that it is a VCF.

    The VCF is first written to "<vcf name>.part" and only renamed to
    vcf_path once HarvestTools has finished and the file has a "#CHROM"
    header line, so an existing vcf_path is always a complete VCF.

    Args:
        ggr_path: parsnp.ggr, as returned by run_parsnp.
        vcf_path: VCF to write (e.g. layout.parsnp_vcf); it must not exist yet.
        harvesttools_bin: HarvestTools executable; by default the
            "harvesttools" on PATH.

    Returns:
        vcf_path.

    Raises:
        FileExistsError: If vcf_path already exists.
        FileNotFoundError: If ggr_path does not exist.
        RuntimeError: If the HarvestTools executable is not found, or the
            output has no "#CHROM" header line.
        subprocess.CalledProcessError: If HarvestTools fails.
    """
    if vcf_path.exists():
        raise FileExistsError(f"VCF already exists, review it first: {vcf_path}")

    if not ggr_path.is_file():
        raise FileNotFoundError(f"Parsnp alignment not found: {ggr_path}")

    part_path = vcf_path.with_name(vcf_path.name + ".part")
    cmd = build_harvesttools_command(ggr_path, part_path, harvesttools_bin)
    if shutil.which(cmd[0]) is None:
        raise RuntimeError(f"HarvestTools executable not found: {cmd[0]}")

    vcf_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        subprocess.run(cmd, check=True)

        with open(part_path) as f:
            has_header = any(line.startswith("#CHROM") for line in f)
        if not has_header:
            raise RuntimeError(f"HarvestTools output has no #CHROM header line: {part_path}")
    except BaseException:
        part_path.unlink(missing_ok=True)
        raise

    part_path.rename(vcf_path)

    return vcf_path
