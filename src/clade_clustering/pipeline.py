import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from clade_clustering import alignment, genotypes, metadata, ncbi, qc, references
from clade_clustering.layout import Layout


def run_acquisition(
    layout: Layout,
    *,
    taxon: str = ncbi.DEFAULT_TAXON,
    accessions: list[str] | None = None,
    dry_run: bool = False,
) -> dict:
    """
    Download, check, extract and organize the raw NCBI snapshot of a dataset version.

    The snapshot state (see ncbi.snapshot_state) decides where to start:
    "absent" downloads, "downloaded" extracts, "extracted" organizes and
    "complete" does nothing. An "incomplete" snapshot is reported, never
    deleted or fixed automatically. A record of the download (query, date,
    Datasets CLI version) is written next to the package.

    Args:
        layout: Paths of the dataset version.
        taxon: Taxon to download, for the full snapshot.
        accessions: Accessions to download instead of the taxon, e.g. for a
            reduced test snapshot.
        dry_run: Only report the state and the steps, without running.

    Returns:
        Dict with "state" (before running), "steps" (step name -> what is or
        would be done) and, unless dry_run, "n_fastas" in the organized
        snapshot.

    Raises:
        RuntimeError: If the snapshot is incomplete, or not complete after
            organizing.
        FileNotFoundError, FileExistsError, ValueError,
        subprocess.CalledProcessError: From the steps run.
    """
    raw_dir = layout.raw
    zip_path = raw_dir / ncbi.SNAPSHOT_ZIP_FILE
    download_dir = raw_dir / ncbi.DOWNLOAD_DIR
    query = {"accessions": accessions} if accessions else {"taxon": taxon}

    state = ncbi.snapshot_state(raw_dir)
    if state == "incomplete":
        raise RuntimeError(
            f"Snapshot in {raw_dir} is incomplete (e.g. interrupted organization or missing "
            "FASTA files); review it by hand, nothing was changed."
        )

    order = ["absent", "downloaded", "extracted", "complete"]
    done = order.index(state)
    steps = {
        "download": "skip, done" if done >= 1 else f"{query}",
        "validate + extract": "skip, done" if done >= 2 else "run",
        "organize": "skip, done" if done >= 3 else "run",
    }
    result = {"state": state, "steps": steps}

    if dry_run:
        return result

    if state == "absent":
        ncbi.download_snapshot(zip_path, **query)
        ncbi.write_acquisition_record(raw_dir, query)

    if done < 2:
        ncbi.validate_zip(zip_path)
        ncbi.extract_snapshot(zip_path, download_dir)

    if done < 3:
        ncbi.organize_snapshot(download_dir, raw_dir)

    final_state = ncbi.snapshot_state(raw_dir)
    if final_state != "complete":
        raise RuntimeError(f"Snapshot in {raw_dir} is {final_state} after organizing; review it.")

    result["n_fastas"] = len(list((raw_dir / ncbi.GENOMES_DIR).glob("*.fna")))

    return result


def run_qc(
    layout: Layout,
    *,
    size_mb_range: tuple[float, float] | None = (11, 13),
    max_contigs: int | None = 500,
    exclude_atypical: bool = True,
    exclude_duplicates: bool = True,
    dry_run: bool = False,
) -> dict:
    """
    Process the metadata of a raw snapshot, apply QC and save the approved genomes and the manifest.

    Reads the assembly report and the FASTA files of the organized snapshot
    (layout.raw), and writes the approved metadata
    (layout.sample_metadata_clean), the exclusion report (in
    layout.processed) and the manifest (layout.approved_genomes_manifest).
    The QC criteria are those of qc.evaluate_qc. The criteria, the counts
    and the acquisition record of the snapshot are saved to QC_PARAMS_FILE
    in layout.processed. Outputs are never overwritten.

    Args:
        layout: Paths of the dataset version.
        size_mb_range: Accepted (min, max) genome size in Mb, or None.
        max_contigs: Largest accepted number of contigs, or None.
        exclude_atypical: Whether assemblies flagged as atypical are excluded.
        exclude_duplicates: Whether only one assembly per BioSample is kept.
        dry_run: Only check inputs and outputs, without processing or writing.

    Returns:
        Dict with "inputs", "outputs" and, unless dry_run, "counts"
        (assemblies, approved, excluded) and "exclusion_reasons"
        (reason -> number of assemblies).

    Raises:
        FileNotFoundError: If the snapshot is not complete.
        FileExistsError: If any output already exists.
        ValueError: From the metadata steps (e.g. an assembly without FASTA).
    """
    assembly_report_path = layout.raw / ncbi.METADATA_DIR / ncbi.ASSEMBLY_REPORT_FILE
    genomes_dir = layout.raw / ncbi.GENOMES_DIR
    excluded_report_path = layout.processed / qc.EXCLUDED_GENOMES_REPORT_FILE
    qc_params_path = layout.processed / qc.QC_PARAMS_FILE
    acquisition_path = layout.raw / ncbi.ACQUISITION_FILE

    inputs = [assembly_report_path, genomes_dir]
    outputs = [
        layout.sample_metadata_clean, excluded_report_path,
        layout.approved_genomes_manifest, qc_params_path,
    ]

    state = ncbi.snapshot_state(layout.raw)
    if state != "complete":
        raise FileNotFoundError(f"Snapshot in {layout.raw} is {state}; run the acquisition first.")

    existing = [str(path) for path in outputs if path.exists()]
    if existing:
        raise FileExistsError(f"QC outputs already exist, not overwritten: {existing}")

    result = {"inputs": inputs, "outputs": outputs}
    if dry_run:
        return result

    df_meta = metadata.derive_metadata_fields(
        metadata.select_metadata_columns(metadata.read_assembly_report(assembly_report_path))
    )
    df_meta_files = metadata.merge_metadata_with_fastas(df_meta, metadata.index_fasta_files(genomes_dir))

    df_qc = qc.evaluate_qc(
        df_meta_files,
        size_mb_range=size_mb_range,
        max_contigs=max_contigs,
        exclude_atypical=exclude_atypical,
        exclude_duplicates=exclude_duplicates,
    )
    df_approved, df_excluded = qc.split_qc_results(df_qc)

    qc.save_qc_outputs(
        df_approved, df_excluded, qc.build_manifest(df_approved),
        sample_metadata_path=layout.sample_metadata_clean,
        excluded_report_path=excluded_report_path,
        manifest_path=layout.approved_genomes_manifest,
    )

    result["counts"] = {
        "assemblies": len(df_qc),
        "approved": len(df_approved),
        "excluded": len(df_excluded),
    }
    result["exclusion_reasons"] = df_excluded["exclusion_reason"].value_counts().to_dict()

    qc_params = {
        "evaluated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "criteria": {
            "size_mb_range": list(size_mb_range) if size_mb_range is not None else None,
            "max_contigs": max_contigs,
            "exclude_atypical": exclude_atypical,
            "exclude_duplicates": exclude_duplicates,
        },
        "counts": result["counts"],
        "exclusion_reasons": result["exclusion_reasons"],
        # raw/ is not synchronized between machines, so the record is copied here
        "acquisition": json.loads(acquisition_path.read_text()) if acquisition_path.is_file() else None,
    }
    qc_params_path.write_text(json.dumps(qc_params, indent=2) + "\n")

    return result


def run_audit(layout: Layout, *, dry_run: bool = False) -> dict:
    """
    Audit the biological references against the QC of a dataset version and write the expert anchors.

    Runs after the QC and before the alignment. The version-independent
    catalog (data/reference) is crossed with the approved and excluded
    assemblies of the version and with the manual genomes; see
    references.audit_references for the rules. Writes the audit
    (layout.reference_audit), which also selects the SRR genomes for
    "align --manual-set srr", and the anchors (layout.expert_anchors_manifest).
    The catalog is never changed and outputs are never overwritten.

    Args:
        layout: Paths of the dataset version.
        dry_run: Only check inputs and outputs, without auditing or writing.

    Returns:
        Dict with "inputs", "outputs" and, unless dry_run, "clades" (clade ->
        expert references in the catalog and anchors), "decisions"
        ((source, decision) -> number of catalog rows), "label_conflicts"
        (catalog rows of a BioSample with disagreeing labels, to review) and
        "manual" (one dict per catalog row outside NCBI).

    Raises:
        FileNotFoundError: If an input is missing (e.g. the QC has not run).
        FileExistsError: If any output already exists.
        ValueError: From the audit (e.g. repeated identifiers in the catalog).
    """
    reference_dir = layout.data / references.REFERENCE_DIR
    catalog_path = reference_dir / references.REFERENCE_CATALOG_FILE
    manual_biosamples_path = reference_dir / references.MANUAL_BIOSAMPLES_FILE
    excluded_report_path = layout.processed / qc.EXCLUDED_GENOMES_REPORT_FILE
    manual_dir = layout.data / alignment.MANUAL_DIR

    inputs = [
        catalog_path, manual_biosamples_path,
        layout.sample_metadata_clean, excluded_report_path, manual_dir,
    ]
    outputs = [layout.reference_audit, layout.expert_anchors_manifest]

    missing = [str(path) for path in inputs if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Audit inputs not found (has the QC run?): {missing}")

    existing = [str(path) for path in outputs if path.exists()]
    if existing:
        raise FileExistsError(f"Audit outputs already exist, not overwritten: {existing}")

    result = {"inputs": inputs, "outputs": outputs}
    if dry_run:
        return result

    df_audit = references.audit_references(
        references.read_reference_catalog(catalog_path),
        df_approved=pd.read_parquet(layout.sample_metadata_clean, columns=["accession", "biosample"]),
        df_excluded=pd.read_csv(excluded_report_path, dtype=str),
        df_manual_biosamples=references.read_manual_biosamples(manual_biosamples_path),
        manual_fasta_names={path.name for path in alignment.find_manual_fastas(manual_dir)},
        reference_accession=alignment.REFERENCE_ACCESSION,
    )
    df_anchors = references.build_expert_anchors(df_audit)

    references.save_reference_audit(
        df_audit, df_anchors,
        audit_path=layout.reference_audit,
        anchors_path=layout.expert_anchors_manifest,
    )

    experts = df_audit.loc[df_audit["role"] == "expert"]
    result["clades"] = {
        clade: {"catalog": int(len(group)), "anchors": int(group["anchor"].sum())}
        for clade, group in experts.groupby("clade")
    }
    result["decisions"] = df_audit.groupby(["source", "decision"]).size().to_dict()
    result["label_conflicts"] = df_audit.loc[
        df_audit["decision"] == "label_conflict", ["sample_id", "clade", "biosample"]
    ].to_dict("records")
    result["manual"] = (
        df_audit.loc[df_audit["source"] == "manual",
                     ["catalog_name", "clade", "biosample", "represented_by", "decision"]]
        .to_dict("records")
    )

    return result


def run_alignment(
    layout: Layout,
    *,
    threads: int = alignment.DEFAULT_PARSNP_THREADS,
    with_manual: bool = True,
    manual_set: str = "all",
    dry_run: bool = False,
) -> dict:
    """
    Produce the Parsnp VCF of a dataset version from its approved genomes manifest.

    Steps: download the dehydrated package of the manifest's genomes,
    extract it, rehydrate the FASTAs (checked by MD5), add the manual
    genomes, run Parsnp against the reference and convert the alignment to a
    VCF with HarvestTools. Work files go to layout.work; the alignment and
    the VCF to the directory of layout.parsnp_vcf.

    What Parsnp aligns (reference, NCBI accessions, manual FASTAs) is
    recorded in alignment.PARSNP_RUN_FILE under layout.work before Parsnp
    starts.

    An interrupted run can be started again: a downloaded package, an
    extracted package and rehydrated FASTAs are reused, and so is a finished
    Parsnp alignment (parsnp.ggr) if its record matches the genomes
    requested, so only HarvestTools runs again. Nothing is deleted.

    Args:
        layout: Paths of the dataset version.
        threads: Parsnp threads.
        with_manual: Whether manually added genomes are aligned too.
        manual_set: Which manual genomes, a key of alignment.MANUAL_SETS:
            "all" (the 11, as in v4) or "srr" (the SRR assemblies selected
            by the reference audit, layout.reference_audit).
        dry_run: Only check inputs and show the plan, without downloading or
            running anything.

    Returns:
        Dict with "steps" (step name -> what is or would be done),
        "manual_fastas" (names), "parsnp_command" and "outputs".

    Raises:
        FileExistsError: If the VCF already exists, or the Parsnp output
            directory exists without a finished alignment, or with one that
            has no record.
        ValueError: If manual_set is unknown or given without manual
            genomes, the reference is not in the manifest, the package
            already downloaded was made for another manifest, the audit
            selected an unexpected manual genome, or a finished alignment
            was made with other genomes.
        FileNotFoundError, RuntimeError, subprocess.CalledProcessError: From
            the steps run (missing inputs or tools, failed processes).
    """
    vcf_path = layout.parsnp_vcf
    parsnp_dir = vcf_path.parent
    ggr_path = parsnp_dir / alignment.PARSNP_GGR_FILE
    approved_dir = layout.work / ncbi.APPROVED_DIR
    zip_path = approved_dir / ncbi.DEHYDRATED_ZIP_FILE
    accessions_path = approved_dir / ncbi.ACCESSIONS_FILE
    package_dir = approved_dir / ncbi.PACKAGE_DIR
    inputs_path = layout.work / alignment.PARSNP_INPUTS_FILE
    run_record_path = layout.work / alignment.PARSNP_RUN_FILE

    # ---- Checks: nothing is downloaded or run unless all of them pass ----
    if manual_set not in alignment.MANUAL_SETS:
        raise ValueError(f"Unknown manual set {manual_set!r}; expected one of {list(alignment.MANUAL_SETS)}")
    if not with_manual and manual_set != "all":
        raise ValueError(f"Manual set {manual_set!r} given, but manual genomes are left out.")

    if vcf_path.exists():
        raise FileExistsError(f"VCF already exists, not overwritten: {vcf_path}")

    parsnp_done = ggr_path.is_file() and ggr_path.stat().st_size > 0
    if parsnp_dir.exists() and not parsnp_done:
        raise FileExistsError(
            f"Parsnp output directory exists without a finished alignment, review it: {parsnp_dir}"
        )

    df_manifest = alignment.read_manifest(layout.approved_genomes_manifest)
    accessions = df_manifest["accession"].tolist()

    if alignment.REFERENCE_ACCESSION not in accessions:
        raise ValueError(f"Reference {alignment.REFERENCE_ACCESSION} is not in the manifest.")

    manual_fastas = []
    if with_manual:
        # The directory is always checked in full, whatever the set selected
        manual_fastas = alignment.find_manual_fastas(layout.data / alignment.MANUAL_DIR)
        selected = alignment.MANUAL_SETS[manual_set]

        if manual_set == "srr":
            audited = references.manual_fastas_for_alignment(
                references.read_reference_audit(layout.reference_audit)
            )
            unexpected = sorted(audited - selected)
            if unexpected:
                raise ValueError(f"The reference audit selected genomes outside the SRR set: {unexpected}")
            selected = audited

        manual_fastas = [path for path in manual_fastas if path.name in selected]
    manual_names = [path.name for path in manual_fastas]

    composition = alignment.describe_alignment(accessions, manual_names)
    if parsnp_done:
        if not run_record_path.is_file():
            raise FileExistsError(
                f"Parsnp alignment found without a record of what it aligned ({run_record_path}); "
                f"review {parsnp_dir}."
            )
        if json.loads(run_record_path.read_text())["composition"] != composition:
            raise ValueError(
                f"The Parsnp alignment in {parsnp_dir} was made with other genomes "
                f"(see {run_record_path}); review it."
            )

    if zip_path.exists():
        downloaded = accessions_path.read_text().split() if accessions_path.is_file() else None
        if downloaded != accessions:
            raise ValueError(
                f"The package in {approved_dir} was downloaded for another manifest; review it."
            )

    # Reference path as it will be after rehydration (known from the manifest)
    reference_filename = df_manifest.set_index("accession").at[alignment.REFERENCE_ACCESSION, "fasta_filename"]
    expected_reference = (
        package_dir / ncbi.PACKAGE_DATA_DIR / alignment.REFERENCE_ACCESSION / reference_filename
    )

    steps = {
        "download": "skip, already downloaded" if zip_path.exists() else f"{len(accessions)} genomes (dehydrated)",
        "extract": "skip, already extracted" if package_dir.exists() else "run",
        "rehydrate": "run (files already rehydrated are skipped), then MD5 check",
        "parsnp": (
            "skip, alignment found" if parsnp_done
            else f"{len(accessions) - 1 + len(manual_fastas)} genomes against "
                 f"{alignment.REFERENCE_ACCESSION} ({len(manual_fastas)} manual), {threads} threads"
        ),
        "harvesttools": "run",
    }
    result = {
        "steps": steps,
        "manual_fastas": manual_names,
        "parsnp_command": alignment.build_parsnp_command(inputs_path, expected_reference, parsnp_dir, threads),
        "outputs": [vcf_path],
    }

    if dry_run:
        return result

    # ---- Run ----
    if not zip_path.exists():
        ncbi.download_dehydrated(zip_path, accessions)
    ncbi.validate_zip(zip_path)

    if not package_dir.exists():
        ncbi.extract_snapshot(zip_path, package_dir)

    ncbi.rehydrate_package(package_dir)
    ncbi_fastas = ncbi.find_rehydrated_fastas(package_dir, accessions)
    reference_fasta = alignment.select_reference(ncbi_fastas)

    if not parsnp_done:
        input_fastas = alignment.plan_parsnp_inputs(ncbi_fastas, manual_fastas, reference_fasta)
        alignment.write_parsnp_inputs(input_fastas, inputs_path)
        run_record = {
            "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "manual_set": manual_set if with_manual else None,
            "threads": threads,
            "composition": composition,
        }
        run_record_path.write_text(json.dumps(run_record, indent=2) + "\n")
        alignment.run_parsnp(inputs_path, reference_fasta, parsnp_dir, threads)

    alignment.run_harvesttools(ggr_path, vcf_path)

    return result


def run_matrices(layout: Layout, *, dry_run: bool = False) -> dict[str, list[Path]]:
    """
    Build the genotype matrices of a dataset version from its Parsnp VCF and save them.

    Reads layout.parsnp_vcf and layout.sample_metadata_clean and writes
    X_genotypes, snp_info and sample_metadata to layout.parsnp_matrices_dir.
    Inputs are checked and existing outputs refused before anything is
    processed; with dry_run, nothing else is done.

    Args:
        layout: Paths of the dataset version.
        dry_run: Only check inputs and outputs, without building or writing.

    Returns:
        Dict with the "inputs" read and the "outputs" written (or that would
        be written, with dry_run).

    Raises:
        FileNotFoundError: If an input is missing.
        FileExistsError: If any output already exists; matrices are never
            overwritten.
    """
    inputs = [layout.parsnp_vcf, layout.sample_metadata_clean]
    out_dir = layout.parsnp_matrices_dir
    outputs = [
        out_dir / genotypes.X_GENOTYPES_FILE,
        out_dir / genotypes.SNP_INFO_FILE,
        out_dir / genotypes.SAMPLE_METADATA_FILE,
    ]

    missing = [str(path) for path in inputs if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing inputs: {missing}")

    existing = [str(path) for path in outputs if path.exists()]
    if existing:
        raise FileExistsError(f"Matrices already exist, not overwritten: {existing}")

    if not dry_run:
        X_genotypes, df_snp_info, df_sample_metadata = genotypes.build_matrices_from_vcf(
            vcf_path=layout.parsnp_vcf,
            sample_metadata_path=layout.sample_metadata_clean,
        )
        genotypes.save_genotype_matrices(X_genotypes, df_snp_info, df_sample_metadata, out_dir)

    return {"inputs": inputs, "outputs": outputs}
