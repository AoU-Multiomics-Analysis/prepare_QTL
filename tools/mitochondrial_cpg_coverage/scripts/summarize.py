#!/usr/bin/env python3
"""Summarize apparent mitochondrial CpG methylation and coverage retention."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
from statistics import fmean, quantiles
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "pb_cpg_downsample"))
from cpg_calls import CALL_FIELDS, MITOCHONDRIAL_CONTIGS, integer, open_text, read_bed, read_mask


MANIFEST_COLUMNS = ("donor_id", "run_id", "target_depth", "seed", "status", "bed")
STATUSES = {"complete", "skipped_insufficient_depth", "no_eligible_reads"}
TAIL_QUANTILES = (0.50, 0.95, 0.99)
MIN_BOOTSTRAP_DONORS = 5


@dataclass(frozen=True)
class Run:
    donor: str
    run_id: str
    target: int | None
    seed: int | None
    status: str
    bed: Path | None

    @property
    def arm(self):
        return "full" if self.target is None else self.target


def read_manifest(path):
    donors = set()
    full_donors = set()
    run_keys = set()
    settings = set()
    bed_identities = set()
    runs = []
    with open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        if reader.fieldnames is None or sorted(reader.fieldnames) != sorted(
            MANIFEST_COLUMNS
        ):
            raise ValueError(
                "Manifest must have these columns: " + ", ".join(MANIFEST_COLUMNS)
            )
        for row in reader:
            where = f"Manifest line {reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{where} has the wrong number of fields")
            donor, run_id, depth, seed, status, bed_file = (
                row[name]
                for name in MANIFEST_COLUMNS
            )
            if not donor.strip() or not run_id.strip() or status not in STATUSES:
                raise ValueError(f"{where} needs a donor, run ID, and valid status")
            run_key = (donor, run_id)
            if run_key in run_keys:
                raise ValueError(f"{where} has a duplicate donor and run ID")
            run_keys.add(run_key)
            donors.add(donor)
            if (status == "complete") != bool(bed_file):
                raise ValueError(f"{where} must list a BED only for a complete run")
            if "://" in bed_file:
                raise ValueError(f"{where} must list a local BED path")
            bed = path.parent / bed_file if bed_file else None
            if bed is not None:
                bed = bed.resolve(strict=True)
                if not bed.is_file():
                    raise ValueError(f"{where} must list a regular BED file")
                info = bed.stat()
                identity = (info.st_dev, info.st_ino)
                if identity in bed_identities:
                    raise ValueError(f"{where} reuses a completed BED from another run")
                bed_identities.add(identity)
            if run_id == "full":
                if depth or seed or status != "complete":
                    raise ValueError(
                        f"{where} needs a complete full run with blank depth and seed"
                    )
                full_donors.add(donor)
                runs.append(Run(donor, run_id, None, None, status, bed))
                continue
            target = integer(depth, 1, f"{where} target depth")
            run_seed = integer(seed, 0, f"{where} seed")
            setting = (donor, target, run_seed)
            if setting in settings:
                raise ValueError(
                    f"{where} has a duplicate donor, target depth, and seed"
                )
            settings.add(setting)
            runs.append(Run(donor, run_id, target, run_seed, status, bed))
    if not donors or full_donors != donors:
        raise ValueError(
            "Manifest requires exactly one complete full run for every donor"
        )
    return sorted(runs, key=lambda run: (run.donor, run.target or 0, run.seed or 0))


def bootstrap(values, repetitions, seed):
    if (
        repetitions < 2
        or len(values) < MIN_BOOTSTRAP_DONORS
        or min(values) == max(values)
    ):
        return None, None
    rng = random.Random(seed)
    estimates = [fmean(rng.choices(values, k=len(values))) for _ in range(repetitions)]
    # The first and last of 39 cut points are the 2.5th and 97.5th percentiles.
    limits = quantiles(estimates, n=40, method="inclusive")
    return limits[0], limits[-1]


def weighted_tail(donors):
    observations = []
    for sites in donors.values():
        for calls in sites.values():
            weight = 1 / (len(donors) * len(sites) * len(calls))
            observations.extend((score, weight) for score in calls)
    observations.sort()
    total_weight = math.fsum(weight for _, weight in observations)
    targets = iter(TAIL_QUANTILES)
    target = next(targets, None)
    tails = []
    weight_seen = 0.0
    for score, weight in observations:
        weight_seen += weight
        while target is not None and weight_seen + 1e-12 >= target * total_weight:
            tails.append(score)
            target = next(targets, None)
    if target is not None:
        raise ValueError(
            "Weighted methylation quantiles did not reach the expected mass"
        )
    return tails


def summarize_tails(coverage_groups, thresholds, repetitions, seed):
    tail_rows = []
    exceedance_rows = []
    for coverage, by_donor in sorted(coverage_groups.items()):
        site_count = len({site for by_site in by_donor.values() for site in by_site})
        observation_count = sum(
            len(calls) for by_site in by_donor.values() for calls in by_site.values()
        )
        counts = (len(by_donor), site_count, observation_count)
        tail_rows.append((coverage, *counts, *weighted_tail(by_donor)))
        for threshold in thresholds:
            values = [
                fmean(
                    fmean(score >= threshold for score in calls)
                    for calls in by_site.values()
                )
                for by_site in by_donor.values()
            ]
            exceedance_rows.append(
                (
                    coverage,
                    threshold,
                    *counts,
                    fmean(values),
                    *bootstrap(values, repetitions, seed),
                )
            )
    return tail_rows, exceedance_rows


def summarize_retention(groups, max_cutoff, repetitions, seed):
    rows = []
    for arm, by_donor in groups.items():
        donor_count = len(by_donor)
        run_count = sum(len(runs) for runs in by_donor.values())
        panel_count = sum(size for runs in by_donor.values() for size, _ in runs)
        for cutoff in range(1, max_cutoff + 1):
            values = [
                fmean(counts[cutoff] / size for size, counts in runs)
                for runs in by_donor.values()
            ]
            rows.append(
                (
                    arm,
                    cutoff,
                    donor_count,
                    run_count,
                    panel_count,
                    fmean(values),
                    *bootstrap(values, repetitions, seed),
                )
            )
    return rows


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def summarize(args):
    runs = read_manifest(args.manifest)
    mask = read_mask(args.numt_mask, args.contig, args.contig_length, args.reference)
    coverage_groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    retention_groups = defaultdict(lambda: defaultdict(list))
    status_runs = Counter()
    status_donors = defaultdict(set)
    mask_counts = defaultdict(Counter)
    caller_settings = None
    input_digest = hashlib.sha256()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(
        args.output_dir / "cpg_calls.tsv.gz", "wt", compresslevel=6, encoding="utf-8", newline=""
    ) as stream:
        calls = csv.writer(stream, delimiter="\t", lineterminator="\n")
        calls.writerow(CALL_FIELDS)
        # read_manifest orders each donor's full run before that donor's downsampled runs.
        for run in runs:
            fingerprint = file_digest(run.bed) if run.bed else None
            snapshot = (run.donor, run.run_id, run.target, run.seed, run.status, fingerprint)
            input_digest.update(json.dumps(snapshot).encode("utf-8") + b"\n")
            status_key = (run.arm, run.status)
            status_runs[status_key] += 1
            status_donors[status_key].add(run.donor)
            if run.status == "skipped_insufficient_depth":
                continue
            pileup = {}
            if run.bed:
                pileup, settings, before_mask = read_bed(
                    run.bed, args.contig, mask, args.contig_length, args.reference
                )
                if caller_settings is None:
                    caller_settings = settings
                if caller_settings != settings:
                    raise ValueError("BED caller settings differ. Analyze each caller configuration separately.")
                mask_counts[run.arm].update(
                    complete_runs=1, calls_before_mask=before_mask, calls_after_mask=len(pileup)
                )
            if run.target is None:
                panel = set(pileup)
                if not panel:
                    raise ValueError(
                        "A full run has no mitochondrial CpGs after NUMT exclusion"
                    )
            caps = Counter()
            panel_calls = panel.intersection(pileup)
            mask_counts[run.arm]["calls_on_full_panel"] += len(panel_calls)
            for site in sorted(panel_calls):
                coverage, score, discretized_score = pileup[site]
                calls.writerow((
                    run.donor, run.run_id, run.target, run.seed, args.contig, site, site + 1, coverage, score,
                    discretized_score,
                ))
                caps[min(coverage, args.max_cutoff)] += 1
                if run.target is not None:
                    coverage_groups[coverage][run.donor][site].append(score)
            counts = [0] * (args.max_cutoff + 1)
            retained = 0
            for cutoff in range(args.max_cutoff, 0, -1):
                retained += caps[cutoff]
                counts[cutoff] = retained
            retention_groups[run.arm][run.donor].append((len(panel), counts))

    def arm_order(arm):
        return 0 if arm == "full" else arm

    ordered_retention = {
        arm: retention_groups[arm] for arm in sorted(retention_groups, key=arm_order)
    }
    tails, exceedance = summarize_tails(
        coverage_groups, args.score_threshold, args.bootstrap_reps, args.bootstrap_seed
    )
    retention = summarize_retention(
        ordered_retention, args.max_cutoff, args.bootstrap_reps, args.bootstrap_seed
    )
    status = [
        (arm, name, len(status_donors[arm, name]), status_runs[arm, name])
        for arm, name in sorted(
            status_runs, key=lambda key: (arm_order(key[0]), key[1])
        )
    ]
    write_table(
        args.output_dir / "tail.tsv",
        ("coverage", "donors", "sites", "observations", "median", "p95", "p99"),
        tails,
    )
    write_table(
        args.output_dir / "exceedance.tsv",
        (
            "coverage",
            "score_threshold",
            "donors",
            "sites",
            "observations",
            "rate",
            "lower",
            "upper",
        ),
        exceedance,
    )
    write_table(
        args.output_dir / "retention.tsv",
        (
            "target_depth",
            "cutoff",
            "donors",
            "runs",
            "eligible_sites",
            "retention",
            "lower",
            "upper",
        ),
        retention,
    )
    write_table(
        args.output_dir / "run_status.tsv",
        ("target_depth", "status", "donors", "runs"),
        status,
    )
    qc_fields = ("complete_runs", "calls_before_mask", "calls_after_mask", "calls_on_full_panel")
    write_table(
        args.output_dir / "mask_qc.tsv", ("target_depth", *qc_fields),
        [(arm, *(mask_counts[arm][field] for field in qc_fields)) for arm in sorted(mask_counts, key=arm_order)],
    )
    write_table(args.output_dir / "caller_settings.tsv", ("setting", "value"), caller_settings.items())
    write_table(args.output_dir / "input_fingerprints.tsv", ("input", "sha256"), (
        ("normalized_runs_and_bed_bytes", input_digest.hexdigest()),
        ("numt_mask_bytes", file_digest(args.numt_mask)),
    ))
    print(
        f"Runs summarized: {len(runs)}. Actual depths: {len(coverage_groups)}.",
        file=sys.stderr,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--numt-mask", type=Path, required=True)
    parser.add_argument("--contig", choices=MITOCHONDRIAL_CONTIGS, default="chrM")
    parser.add_argument("--contig-length", type=int, required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--max-cutoff", type=int, default=30)
    parser.add_argument("--score-threshold", type=float, action="append")
    parser.add_argument("--bootstrap-reps", type=int, default=1000)
    parser.add_argument("--bootstrap-seed", type=int, default=1)
    args = parser.parse_args()
    args.score_threshold = sorted(set(args.score_threshold or [5, 10]))
    if args.contig_length < 2 or args.max_cutoff < 1 or args.bootstrap_reps < 0 or args.bootstrap_seed < 0:
        parser.error(
            "Use a positive max cutoff and a nonnegative bootstrap count and seed."
        )
    if any(not 0 <= threshold <= 100 for threshold in args.score_threshold):
        parser.error("Score thresholds must be between 0 and 100.")
    try:
        summarize(args)
    except (OSError, ValueError, EOFError, csv.Error) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
