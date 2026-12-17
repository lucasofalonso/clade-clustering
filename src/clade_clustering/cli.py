import shlex
import subprocess
from pathlib import Path

import click

from clade_clustering import alignment, ncbi, pipeline
from clade_clustering.layout import Layout
from clade_clustering.paths import PROJECT_ROOT

# Errors reported as a one-line message instead of a traceback
PIPELINE_ERRORS = (
    FileNotFoundError, FileExistsError, ValueError, RuntimeError, subprocess.CalledProcessError,
)

# Returns a decorator, which are stored on variables to be used in all subcommands
# The help field is printed under the flag --help
version_option = click.option(
    "--version", "version", required=True, help="Dataset version, e.g. v5."
)
root_option = click.option(
    "--root",
    type=click.Path(file_okay=False, path_type=Path),
    default=PROJECT_ROOT,
    show_default=True,
    help="Project root under which data/ and manifests/ are resolved.",
)
dry_run_option = click.option(
    "--dry-run", is_flag=True, help="Check inputs and outputs and show the plan, without running."
)


def _echo_paths(title: str, paths: list[Path]) -> None:
    click.echo(title)
    for path in paths:
        click.echo(f"  {path}")

# Entry point for grouping all the subcommands
@click.group()
def cli() -> None:
    """Candida auris genomic pipeline: acquisition, QC, alignment and genotype matrices."""

# Note the decorators, version_option, root_option and dry_run_option being used
@cli.command()
@version_option
@root_option
@dry_run_option
def matrices(version: str, root: Path, dry_run: bool) -> None:
    """Build the genotype matrices from the Parsnp VCF."""
    layout = Layout(version, root=root)

    try:
        result = pipeline.run_matrices(layout, dry_run=dry_run)
    except PIPELINE_ERRORS as error:
        raise click.ClickException(str(error)) from error

    _echo_paths("Inputs:", result["inputs"])
    _echo_paths("Would write:" if dry_run else "Wrote:", result["outputs"])


@cli.command()
@version_option
@root_option
@click.option(
    "--taxon", default=ncbi.DEFAULT_TAXON, show_default=True,
    help="Taxon whose genomes are downloaded.",
)
@click.option(
    "--accession", "accessions", multiple=True,
    help="Download only this accession instead of the taxon (repeatable), e.g. for a test.",
)
@dry_run_option
def acquire(version: str, root: Path, taxon: str, accessions: tuple[str, ...], dry_run: bool) -> None:
    """Download, check, extract and organize the raw NCBI snapshot (resumable)."""
    layout = Layout(version, root=root)

    try:
        result = pipeline.run_acquisition(
            layout, taxon=taxon, accessions=list(accessions) or None, dry_run=dry_run,
        )
    except PIPELINE_ERRORS as error:
        raise click.ClickException(str(error)) from error

    click.echo(f"Snapshot {layout.raw}: {result['state']}")
    click.echo("Plan:" if dry_run else "Done:")
    for step, action in result["steps"].items():
        click.echo(f"  {step:20s} {action}")
    if not dry_run:
        click.echo(f"FASTA files in the snapshot: {result['n_fastas']}")


@cli.command(name="qc")
@version_option
@root_option
@click.option(
    "--size-range", type=float, nargs=2, default=(11, 13), show_default=True,
    metavar="MIN MAX", help="Accepted genome size in Mb (bounds included).",
)
@click.option("--no-size-filter", is_flag=True, help="Do not filter by genome size.")
@click.option(
    "--max-contigs", type=int, default=500, show_default=True,
    help="Largest accepted number of contigs.",
)
@click.option("--no-contigs-filter", is_flag=True, help="Do not filter by number of contigs.")
@click.option(
    "--exclude-atypical/--keep-atypical", default=True, show_default=True,
    help="Exclude assemblies flagged as atypical by NCBI.",
)
@click.option(
    "--exclude-duplicates/--keep-duplicates", default=True, show_default=True,
    help="Keep a single assembly per BioSample (GenBank preferred).",
)
@dry_run_option
def qc_command(
    version: str,
    root: Path,
    size_range: tuple[float, float],
    no_size_filter: bool,
    max_contigs: int,
    no_contigs_filter: bool,
    exclude_atypical: bool,
    exclude_duplicates: bool,
    dry_run: bool,
) -> None:
    """Process the snapshot metadata, apply QC and write the manifest."""
    layout = Layout(version, root=root)

    try:
        result = pipeline.run_qc(
            layout,
            size_mb_range=None if no_size_filter else size_range,
            max_contigs=None if no_contigs_filter else max_contigs,
            exclude_atypical=exclude_atypical,
            exclude_duplicates=exclude_duplicates,
            dry_run=dry_run,
        )
    except PIPELINE_ERRORS as error:
        raise click.ClickException(str(error)) from error

    _echo_paths("Inputs:", result["inputs"])
    if not dry_run:
        counts = result["counts"]
        click.echo(
            f"Assemblies: {counts['assemblies']}  approved: {counts['approved']}  "
            f"excluded: {counts['excluded']}"
        )
        for reason, n in result["exclusion_reasons"].items():
            click.echo(f"  {n:5d}  {reason}")
    _echo_paths("Would write:" if dry_run else "Wrote:", result["outputs"])


@cli.command()
@version_option
@root_option
@dry_run_option
def audit(version: str, root: Path, dry_run: bool) -> None:
    """Audit the expert references against the QC and write the anchors (after qc, before align)."""
    layout = Layout(version, root=root)

    try:
        result = pipeline.run_audit(layout, dry_run=dry_run)
    except PIPELINE_ERRORS as error:
        raise click.ClickException(str(error)) from error

    _echo_paths("Inputs:", result["inputs"])
    if not dry_run:
        click.echo("Expert references per clade (catalog -> anchors):")
        for clade, counts in result["clades"].items():
            click.echo(f"  {clade:5s} {counts['catalog']:4d} -> {counts['anchors']:4d}")
        click.echo("Decisions:")
        for (source, decision), n in result["decisions"].items():
            click.echo(f"  {n:5d}  {source:6s} {decision}")
        if result["label_conflicts"]:
            click.echo("LABEL CONFLICTS, review the catalog (not anchors):")
            for row in result["label_conflicts"]:
                click.echo(f"  {row['sample_id']:26s} {row['clade']:3s} {row['biosample']}")
        click.echo("Genomes outside NCBI:")
        for row in result["manual"]:
            biosample, represented_by = (
                value if isinstance(value, str) else "-"
                for value in (row["biosample"], row["represented_by"])
            )
            click.echo(
                f"  {row['catalog_name']:26s} {row['clade']:3s} {biosample:14s} "
                f"{row['decision']} {represented_by.strip('-')}".rstrip()
            )
    _echo_paths("Would write:" if dry_run else "Wrote:", result["outputs"])


@cli.command()
@version_option
@root_option
@click.option(
    "--threads", type=int, default=alignment.DEFAULT_PARSNP_THREADS, show_default=True,
    help="Parsnp threads.",
)
@click.option(
    "--with-manual/--without-manual", default=True, show_default=True,
    help="Align the manually added genomes (data/manual/incoming) too.",
)
@click.option(
    "--manual-set", type=click.Choice(sorted(alignment.MANUAL_SETS)), default=None,
    help="Manual genomes to align: all 11 [default], or the SRR selected by the audit.",
)
@dry_run_option
def align(
    version: str, root: Path, threads: int, with_manual: bool, manual_set: str | None, dry_run: bool,
) -> None:
    """Download the approved genomes and produce the Parsnp VCF."""
    if manual_set is not None and not with_manual:
        raise click.UsageError("--manual-set cannot be combined with --without-manual.")

    layout = Layout(version, root=root)

    try:
        result = pipeline.run_alignment(
            layout, threads=threads, with_manual=with_manual,
            manual_set=manual_set or "all", dry_run=dry_run,
        )
    except PIPELINE_ERRORS as error:
        raise click.ClickException(str(error)) from error

    click.echo("Plan:" if dry_run else "Done:")
    for step, action in result["steps"].items():
        click.echo(f"  {step:13s} {action}")
    _echo_paths("Manual genomes:", result["manual_fastas"] or ["(none)"])
    click.echo(f"Parsnp command:\n  {shlex.join(result['parsnp_command'])}")
    _echo_paths("Would write:" if dry_run else "Wrote:", result["outputs"])


if __name__ == "__main__":
    cli()
