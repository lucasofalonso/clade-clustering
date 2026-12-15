import hashlib
import json
import shutil
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal


# Layout of a raw snapshot directory (e.g. data/raw/v4)
SNAPSHOT_ZIP_FILE = "cauris_all.zip"        # package downloaded from NCBI Datasets
DOWNLOAD_DIR = "ncbi_download"              # where the package is extracted
GENOMES_DIR = "genomes_all"                 # every downloaded FASTA (*.fna)
METADATA_DIR = "metadata"                   # metadata files moved out of the package
ASSEMBLY_REPORT_FILE = "assembly_data_report.jsonl"
DATASET_CATALOG_FILE = "dataset_catalog.json"
ACQUISITION_FILE = "acquisition.json"       # what was downloaded, when and with which CLI
DEFAULT_TAXON = "Candidozyma auris"

# Approved genomes, downloaded for the alignment (under e.g. data/work/v4)
APPROVED_DIR = "ncbi_approved"
DEHYDRATED_ZIP_FILE = "approved_genomes_dehydrated.zip"
ACCESSIONS_FILE = "approved_accessions.txt"   # --inputfile of the dehydrated download
PACKAGE_DIR = "package"                       # where the dehydrated package is extracted

# Inside the NCBI Datasets package
PACKAGE_DATA_DIR = Path("ncbi_dataset") / "data"
PACKAGE_CHECKSUM_FILE = "md5sum.txt"
PACKAGE_FETCH_FILE = Path("ncbi_dataset") / "fetch.txt"   # dehydrated package only


SnapshotState = Literal["absent", "downloaded", "extracted", "complete", "incomplete"]


def count_catalog_fastas(catalog_path: Path) -> int:
    """
    Count the genome FASTA files listed in an NCBI Datasets dataset_catalog.json.

    Args:
        catalog_path: dataset_catalog.json of a genome package.

    Returns:
        Number of files of type GENOMIC_NUCLEOTIDE_FASTA.
    """
    catalog = json.loads(catalog_path.read_text())

    return sum(
        file["fileType"] == "GENOMIC_NUCLEOTIDE_FASTA"
        for assembly in catalog.get("assemblies", [])
        for file in assembly.get("files", [])
    )


def snapshot_state(raw_dir: Path) -> SnapshotState:
    """
    Tell how far the acquisition of a raw snapshot has gone, so it can be resumed.

    The download and the extraction are atomic (see download_snapshot and
    extract_snapshot), so an existing package or extraction directory is
    always complete. Nothing is created or changed on disk.

    Args:
        raw_dir: Raw snapshot directory of one dataset version.

    Returns:
        "absent": the directory does not exist or holds no file.
        "downloaded": the package is there, not extracted yet.
        "extracted": the package is extracted, its files not organized yet.
        "complete": the assembly report and the dataset catalog are in the
        metadata directory and the genomes directory holds exactly as many
        FASTA files as the catalog lists.
        "incomplete": anything else (e.g. a leftover ".part", or FASTA files
        missing from the genomes directory); it must be reviewed by hand.
    """
    if not raw_dir.exists() or not any(path.is_file() for path in raw_dir.rglob("*")):
        return "absent"

    zip_path = raw_dir / SNAPSHOT_ZIP_FILE
    download_dir = raw_dir / DOWNLOAD_DIR
    genomes_dir = raw_dir / GENOMES_DIR
    report_path = raw_dir / METADATA_DIR / ASSEMBLY_REPORT_FILE
    catalog_path = raw_dir / METADATA_DIR / DATASET_CATALOG_FILE

    leftovers = [
        zip_path.with_name(zip_path.name + ".part"),
        download_dir.with_name(download_dir.name + ".part"),
    ]
    if any(path.exists() for path in leftovers):
        return "incomplete"

    n_fastas = len(list(genomes_dir.glob("*.fna")))
    organizing_started = n_fastas > 0 or report_path.exists() or catalog_path.exists()

    if report_path.is_file() and catalog_path.is_file() and n_fastas > 0:
        return "complete" if n_fastas == count_catalog_fastas(catalog_path) else "incomplete"

    if not organizing_started and download_dir.is_dir():
        return "extracted"

    if not organizing_started and zip_path.is_file():
        return "downloaded"

    return "incomplete"


def datasets_version() -> str:
    """
    Version of the NCBI Datasets CLI on PATH, as it reports it.

    Raises:
        RuntimeError: If the Datasets CLI is not on PATH.
    """
    result = subprocess.run(
        [find_datasets_cli(), "--version"], check=True, capture_output=True, text=True,
    )
    return result.stdout.strip()


def write_acquisition_record(raw_dir: Path, query: dict) -> Path:
    """
    Record what was downloaded and when, next to the package.

    Args:
        raw_dir: Raw snapshot directory.
        query: What was requested, e.g. {"taxon": "Candidozyma auris"}.

    Returns:
        Path of the record (raw_dir / ACQUISITION_FILE).
    """
    record = {
        "query": query,
        "downloaded_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "datasets_version": datasets_version(),
    }
    record_path = raw_dir / ACQUISITION_FILE
    record_path.write_text(json.dumps(record, indent=2) + "\n")

    return record_path


def find_datasets_cli() -> str:
    """
    Locate the NCBI Datasets command-line tool.

    Returns:
        Path of the "datasets" executable found on PATH.

    Raises:
        RuntimeError: If "datasets" is not on PATH.
    """
    datasets_bin = shutil.which("datasets")

    if datasets_bin is None:
        raise RuntimeError("NCBI Datasets CLI ('datasets') not found on PATH.")

    return datasets_bin


def download_snapshot(
    zip_path: Path,
    *,
    taxon: str | None = None,
    accessions: list[str] | None = None,
) -> None:
    """
    Download a genome package (FASTA files and metadata) from NCBI Datasets.

    Give either a taxon, for the full snapshot (e.g. "Candidozyma auris"), or a
    list of accessions, e.g. to test the pipeline on a few genomes. The
    package is first written to "<zip name>.part" and only renamed to
    zip_path once the download has finished, so an existing zip_path is
    always a complete download; a failed download leaves nothing behind.

    Args:
        zip_path: Destination of the package; its directory is created if
            needed.
        taxon: Taxon whose genomes are downloaded.
        accessions: Assembly accessions to download.

    Raises:
        ValueError: If not exactly one of taxon and accessions is given.
        FileExistsError: If zip_path already exists; it is never overwritten.
        RuntimeError: If the Datasets CLI is not on PATH.
        subprocess.CalledProcessError: If the download fails.
    """
    if (taxon is None) == (accessions is None):
        raise ValueError("Give either taxon or accessions, not both and not neither.")

    query = ["taxon", taxon] if taxon is not None else ["accession", *accessions]

    _download_package(zip_path, query)


def download_dehydrated(zip_path: Path, accessions: list[str]) -> None:
    """
    Download a dehydrated genome package for a list of accessions.

    A dehydrated package holds the metadata and a fetch.txt with the address
    of each FASTA, but not the sequences themselves; rehydrate_package
    downloads them afterwards. The accessions are written, one per line, to
    ACCESSIONS_FILE next to zip_path and passed to the Datasets CLI with
    --inputfile. The download is atomic, as in download_snapshot.

    Args:
        zip_path: Destination of the package; its directory is created if
            needed.
        accessions: Assembly accessions to download, e.g. the accession
            column of the approved genomes manifest.

    Raises:
        ValueError: If accessions is empty.
        FileExistsError: If zip_path already exists; it is never overwritten.
        RuntimeError: If the Datasets CLI is not on PATH.
        subprocess.CalledProcessError: If the download fails.
    """
    if not accessions:
        raise ValueError("No accession to download.")

    if zip_path.exists():
        raise FileExistsError(f"Package already downloaded, not overwritten: {zip_path}")

    accessions_path = zip_path.parent / ACCESSIONS_FILE
    accessions_path.parent.mkdir(parents=True, exist_ok=True)
    accessions_path.write_text("\n".join(accessions) + "\n")

    _download_package(
        zip_path,
        ["accession", "--inputfile", str(accessions_path)],
        extra_args=["--dehydrated"],
    )


def _download_package(zip_path: Path, query: list[str], extra_args: list[str] = ()) -> None:
    """
    Run "datasets download genome" into "<zip name>.part", then rename it to zip_path.

    Args:
        zip_path: Destination of the package.
        query: What to download, e.g. ["taxon", "Candidozyma auris"].
        extra_args: Further options, e.g. ["--dehydrated"].

    Raises:
        FileExistsError: If zip_path already exists.
        RuntimeError: If the Datasets CLI is not on PATH.
        subprocess.CalledProcessError: If the download fails.
    """
    if zip_path.exists():
        raise FileExistsError(f"Package already downloaded, not overwritten: {zip_path}")

    part_path = zip_path.with_name(zip_path.name + ".part")
    zip_path.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        find_datasets_cli(),
        "download", "genome", *query,
        "--include", "genome",
        *extra_args,
        "--filename", str(part_path),
    ]

    try:
        subprocess.run(cmd, check=True)
    except BaseException:
        # Interrupted or failed: drop the partial package
        part_path.unlink(missing_ok=True)
        raise

    part_path.rename(zip_path)


def validate_zip(zip_path: Path) -> int:
    """
    Check that a downloaded package is a readable ZIP whose files match their checksums.

    Every file listed in the package's md5sum.txt is read from the ZIP and
    its MD5 compared with the listed one, so a truncated or corrupted
    download is caught before extraction. In a dehydrated package the FASTA
    files are listed in md5sum.txt but only arrive with rehydration; files
    listed in the package's fetch.txt are therefore allowed to be absent.

    Args:
        zip_path: Package written by download_snapshot or download_dehydrated.

    Returns:
        Number of files checked against md5sum.txt.

    Raises:
        FileNotFoundError: If zip_path does not exist.
        ValueError: If the file is not a ZIP, has no md5sum.txt, misses a
            listed file that is not in fetch.txt, or any checksum differs.
    """
    if not zip_path.is_file():
        raise FileNotFoundError(f"Package not found: {zip_path}")

    if not zipfile.is_zipfile(zip_path):
        raise ValueError(f"Not a valid ZIP file: {zip_path}")

    with zipfile.ZipFile(zip_path) as zf:
        members = set(zf.namelist())

        if PACKAGE_CHECKSUM_FILE not in members:
            raise ValueError(f"{PACKAGE_CHECKSUM_FILE} not found in {zip_path}")

        expected = _parse_checksums(zf.read(PACKAGE_CHECKSUM_FILE).decode())

        # Files still to be fetched by rehydration (dehydrated package only).
        # Each fetch.txt line: "<url>\t<size>\t<path relative to ncbi_dataset/>"
        to_fetch = set()
        if PACKAGE_FETCH_FILE.as_posix() in members:
            to_fetch = {
                (PACKAGE_FETCH_FILE.parent / line.split("\t")[2]).as_posix()
                for line in zf.read(PACKAGE_FETCH_FILE.as_posix()).decode().splitlines()
                if line.strip()
            }

        missing = sorted(set(expected) - members - to_fetch)
        if missing:
            raise ValueError(f"{len(missing)} files listed in {PACKAGE_CHECKSUM_FILE} are missing, e.g. {missing[:3]}")

        expected = {member: md5 for member, md5 in expected.items() if member in members}

        mismatched = []
        for member, md5 in expected.items():
            with zf.open(member) as f:
                if _md5(f) != md5:
                    mismatched.append(member)

        if mismatched:
            raise ValueError(f"{len(mismatched)} files fail the MD5 check, e.g. {mismatched[:3]}")

    return len(expected)


def _parse_checksums(text: str) -> dict[str, str]:
    """Map each path of an md5sum.txt ("<md5>  <path>" per line) to its MD5."""
    return {
        path: md5
        for md5, path in (line.split(maxsplit=1) for line in text.splitlines() if line.strip())
    }


def _md5(f) -> str:
    """MD5 of a binary file object, read in 1 MB chunks."""
    digest = hashlib.md5()
    for chunk in iter(lambda: f.read(1 << 20), b""):
        digest.update(chunk)
    return digest.hexdigest()


def extract_snapshot(zip_path: Path, download_dir: Path) -> None:
    """
    Extract a downloaded package into an empty directory.

    The package is first extracted into "<download_dir>.part" and only
    renamed to download_dir once extraction has finished, so download_dir
    never holds a half-extracted package.

    Args:
        zip_path: Package checked by validate_zip.
        download_dir: Destination; it must not exist or be empty.

    Raises:
        FileExistsError: If download_dir already holds files, or a leftover
            "<download_dir>.part" exists.
    """
    if download_dir.exists() and any(download_dir.iterdir()):
        raise FileExistsError(f"Extraction directory is not empty: {download_dir}")

    part_dir = download_dir.with_name(download_dir.name + ".part")
    if part_dir.exists():
        raise FileExistsError(f"Leftover partial extraction, review and remove it: {part_dir}")

    try:
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(part_dir)
    except BaseException:
        shutil.rmtree(part_dir, ignore_errors=True)
        raise

    # rename() needs the destination to be absent, so drop the empty directory
    if download_dir.exists():
        download_dir.rmdir()
    part_dir.rename(download_dir)


def organize_snapshot(download_dir: Path, raw_dir: Path) -> int:
    """
    Move the FASTA files and the metadata files out of an extracted package.

    FASTA files go to raw_dir/GENOMES_DIR; the assembly report and the
    dataset catalog go to raw_dir/METADATA_DIR. Every check is done before
    the first file is moved, so a refused call leaves the disk unchanged.

    Args:
        download_dir: Directory filled by extract_snapshot.
        raw_dir: Raw snapshot directory of the dataset version.

    Returns:
        Number of FASTA files moved.

    Raises:
        FileNotFoundError: If the package has no FASTA file, no assembly
            report or no dataset catalog.
        FileExistsError: If the genomes directory already holds FASTA files
            or a metadata file already exists at its destination.
        ValueError: If two FASTA files in the package have the same name.
        RuntimeError: If the number of FASTA files in the genomes directory
            after moving differs from the number found in the package.
    """
    data_dir = download_dir / PACKAGE_DATA_DIR
    genomes_dir = raw_dir / GENOMES_DIR
    metadata_dir = raw_dir / METADATA_DIR

    fasta_files = sorted(data_dir.rglob("*_genomic.fna"))
    metadata_moves = {
        data_dir / ASSEMBLY_REPORT_FILE: metadata_dir / ASSEMBLY_REPORT_FILE,
        data_dir / DATASET_CATALOG_FILE: metadata_dir / DATASET_CATALOG_FILE,
    }

    # ---- Checks: nothing is moved unless all of them pass ----
    if not fasta_files:
        raise FileNotFoundError(f"No FASTA file found in {data_dir}")

    for source in metadata_moves:
        if not source.is_file():
            raise FileNotFoundError(f"Metadata file not found in the package: {source}")

    fasta_names = [path.name for path in fasta_files]
    if len(set(fasta_names)) != len(fasta_names):
        raise ValueError(f"Two FASTA files in {data_dir} have the same name")

    if any(genomes_dir.glob("*.fna")):
        raise FileExistsError(f"Genomes directory already holds FASTA files: {genomes_dir}")

    for destination in metadata_moves.values():
        if destination.exists():
            raise FileExistsError(f"Metadata file already exists: {destination}")

    # ---- Moves ----
    genomes_dir.mkdir(parents=True, exist_ok=True)
    metadata_dir.mkdir(parents=True, exist_ok=True)

    for source in fasta_files:
        shutil.move(source, genomes_dir / source.name)

    for source, destination in metadata_moves.items():
        shutil.move(source, destination)

    n_organized = len(list(genomes_dir.glob("*.fna")))
    if n_organized != len(fasta_files):
        raise RuntimeError(
            f"Expected {len(fasta_files)} FASTA files in {genomes_dir}, found {n_organized}"
        )

    return len(fasta_files)


def rehydrate_package(package_dir: Path) -> int:
    """
    Download the FASTA files listed in the fetch.txt of an extracted dehydrated package.

    Files are written inside the package (ncbi_dataset/data/<accession>/).
    The Datasets CLI skips files already rehydrated, so an interrupted call
    can simply be run again.

    Args:
        package_dir: Directory filled by extract_snapshot from a package
            written by download_dehydrated.

    Returns:
        Number of files listed in fetch.txt.

    Raises:
        FileNotFoundError: If the package has no fetch.txt.
        ValueError: If fetch.txt lists no file.
        RuntimeError: If the Datasets CLI is not on PATH.
        subprocess.CalledProcessError: If the rehydration fails.
    """
    fetch_path = package_dir / PACKAGE_FETCH_FILE

    if not fetch_path.is_file():
        raise FileNotFoundError(f"fetch.txt not found, is this a dehydrated package? {fetch_path}")

    n_files = sum(1 for line in fetch_path.read_text().splitlines() if line.strip())
    if n_files == 0:
        raise ValueError(f"fetch.txt lists no file: {fetch_path}")

    subprocess.run(
        [find_datasets_cli(), "rehydrate", "--directory", str(package_dir)],
        check=True,
    )

    return n_files


def find_rehydrated_fastas(
    package_dir: Path,
    accessions: list[str],
    *,
    verify_md5: bool = True,
) -> dict[str, Path]:
    """
    Find the rehydrated FASTA of each accession and check that the set is complete and intact.

    Each FASTA lives in ncbi_dataset/data/<accession>/; the accession is taken
    from that directory name. With verify_md5, each FASTA is also compared
    with the MD5 listed in the package's md5sum.txt, which catches a file
    left half-written by an interrupted rehydration.

    Args:
        package_dir: Package rehydrated by rehydrate_package.
        accessions: Accessions the package must hold, e.g. those of the
            manifest.
        verify_md5: Whether to check every FASTA against md5sum.txt.

    Returns:
        Dict accession -> FASTA path, in the order of accessions.

    Raises:
        ValueError: If an accession has more than one FASTA, the accessions
            found differ from the expected ones, or a FASTA fails the MD5
            check (delete it and run rehydrate_package again).
        FileNotFoundError: If verify_md5 is on and the package has no
            md5sum.txt.
    """
    data_dir = package_dir / PACKAGE_DATA_DIR
    fasta_files = sorted(data_dir.rglob("*_genomic.fna"))

    fasta_by_accession: dict[str, Path] = {}
    for path in fasta_files:
        accession = path.parent.name
        if accession in fasta_by_accession:
            raise ValueError(f"More than one FASTA for {accession} in {data_dir}")
        fasta_by_accession[accession] = path

    missing = sorted(set(accessions) - set(fasta_by_accession))
    unexpected = sorted(set(fasta_by_accession) - set(accessions))
    if missing or unexpected:
        raise ValueError(
            f"Rehydrated FASTAs do not match the expected accessions: "
            f"{len(missing)} missing (e.g. {missing[:3]}), "
            f"{len(unexpected)} unexpected (e.g. {unexpected[:3]})"
        )

    if verify_md5:
        checksum_path = package_dir / PACKAGE_CHECKSUM_FILE
        if not checksum_path.is_file():
            raise FileNotFoundError(f"{PACKAGE_CHECKSUM_FILE} not found: {checksum_path}")

        expected = _parse_checksums(checksum_path.read_text())

        mismatched = []
        for path in fasta_by_accession.values():
            with open(path, "rb") as f:
                if _md5(f) != expected.get(path.relative_to(package_dir).as_posix()):
                    mismatched.append(path.name)

        if mismatched:
            raise ValueError(
                f"{len(mismatched)} FASTAs fail the MD5 check, delete them and rehydrate "
                f"again, e.g. {mismatched[:3]}"
            )

    return {accession: fasta_by_accession[accession] for accession in accessions}
