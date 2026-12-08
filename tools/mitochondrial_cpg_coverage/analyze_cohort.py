#!/usr/bin/env python3
"""Summarize a merged mitochondrial CpG table for the cohort coverage figure."""

import argparse
from collections import defaultdict
import csv
from math import fsum
from pathlib import Path
import random
import sys

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pb_cpg_downsample"))
from cpg_calls import CALL_FIELDS, LEGACY_CALL_FIELDS, MITOCHONDRIAL_CONTIGS, integer, open_text


SCORE_CUTOFFS = (20.0, 30.0, 40.0, 50.0)
RUN_FIELDS = ("run_id", "target_depth", "seed")
HIMITO_CUTOFF_FIELD = "himito_fraction_max_methylation"
DEPTH_FIELDS = {"mean_aligned_depth", "median_cpg_coverage"}
BOUNDARY_EXCLUDE_BP = 500
DONOR_MEAN_SUPPORT_PCT = 95
COMPLETE = "complete"
EMPTY = "no_eligible_reads"
SKIPPED = "skipped_insufficient_depth"
# A declared run that produced no calls still contributes its panel to retention.
AVAILABLE = {COMPLETE, EMPTY}
DEPTH_KINDS = ("Minimum", "Exact")
BOOTSTRAP_BATCH_SIZE = 128
HISTOGRAM_BINS_PER_PERCENT = 4
SPECIFICITY_HEADER = (
    "depth_kind coverage score_cutoff_pct exceedance_donors sites high_sites specificity "
    "specificity_donor_weighted raw_calls raw_high_calls"
)


def validate_local_file(path):
    if str(path).startswith(("gs:", "s3:", "https:", "http:")) or not path.is_file():
        raise ValueError(f"File localization error: expected a readable local file at {path}")


def read_table(path, required, *, allowed_headers=None):
    validate_local_file(path)
    with open_text(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not set(required).issubset(header):
            raise ValueError(f"{path.name} has an invalid TSV header")
        if allowed_headers is not None and tuple(header) not in allowed_headers:
            raise ValueError(f"{path.name} must use the merged CpG table header")
        for row in reader:
            where = f"{path.name}, line {reader.line_num}"
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{where} has the wrong number of fields")
            yield row, header, where


def run_key(donor, row, where):
    if not donor or not donor.strip() or "\n" in donor or "\r" in donor or "\t" in donor:
        raise ValueError(f"{where}: invalid donor ID")
    run, target, seed = (row[field] for field in RUN_FIELDS)
    if run == "full":
        if target or seed:
            raise ValueError(f"{where}: a full-depth run requires blank target depth and seed")
        return donor, None, None
    depth = integer(target, 1, f"{where} target depth")
    seed_number = integer(seed, 0, f"{where} seed")
    if run != f"depth_{depth}_seed_{seed_number}":
        raise ValueError(f"{where}: run ID must match the target depth and seed")
    return donor, depth, seed_number


def score_pct(value, where):
    message = f"{where} must be a percent between 0 and 100"
    try:
        score = float(value)
    except ValueError as exc:
        raise ValueError(message) from exc
    if not 0 <= score <= 100:
        raise ValueError(message)
    return score


def read_calls(path, contig_length):
    records = defaultdict(dict)
    metafora_errors = defaultdict(dict)
    contigs = set()
    for row, _, where in read_table(path, LEGACY_CALL_FIELDS, allowed_headers=(LEGACY_CALL_FIELDS, CALL_FIELDS)):
        key = run_key(row["donor_id"], row, where)
        contigs.add(row["chrom"])
        begin = integer(row["begin"], 0, f"{where} CpG begin")
        end = integer(row["end"], begin + 1, f"{where} CpG end")
        if end != begin + 1 or begin + 2 > contig_length:
            raise ValueError(f"{where}: expected a one-base CpG call within the declared contig")
        depth = integer(row["coverage"], 1, f"{where} coverage")
        score = score_pct(row["mod_score"], f"{where}: modification score")
        if begin in records[key]:
            raise ValueError(f"{where}: duplicate CpG in a donor run")
        records[key][begin] = (depth, score)
        value = row.get("discretized_mod_score", "")
        if value != "":
            discretized_score = score_pct(value, f"{where}: discretized modification score")
            if key[1] is None:
                metafora_errors[key[0]][begin] = discretized_score * depth / (depth + 2)
    if len(contigs) != 1 or not contigs.issubset(MITOCHONDRIAL_CONTIGS):
        raise ValueError("The calls must contain one mitochondrial contig")
    panels = {donor: sites for (donor, target, _), sites in records.items() if target is None}
    for (donor, _, _), sites in records.items():
        if donor not in panels or not sites.keys() <= panels[donor].keys():
            raise ValueError("Each CpG call must be on the same donor's full-depth panel")
    return next(iter(contigs)), records, panels, metafora_errors


def read_path_list(path):
    validate_local_file(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or any(not line.strip() for line in lines):
        raise ValueError(f"{path.name} must have one nonempty entry per line")
    return lines


def manifest_statuses(sample_ids, manifest_list, calls, panels):
    ids = read_path_list(sample_ids)
    paths = read_path_list(manifest_list)
    if len(ids) != len(paths) or len(ids) != len(set(ids)) or set(ids) != set(panels):
        raise ValueError("The paired sample IDs and run manifests must match the full-depth donors")
    statuses = {}
    cutoffs = set()
    depth_bases = set()
    for donor, name in zip(ids, paths, strict=True):
        seen_full = False
        for row, header, where in read_table(Path(name), (*RUN_FIELDS, "status")):
            key = run_key(donor, row, where)
            if key in statuses:
                raise ValueError(f"{where}: duplicate manifest run")
            status = row["status"]
            if status not in AVAILABLE | {SKIPPED}:
                raise ValueError(f"{where}: unrecognized run status")
            if key[1] is None:
                seen_full = True
                if status != COMPLETE:
                    raise ValueError(f"{where}: the full-depth run must be complete")
            if key in calls and status != COMPLETE:
                raise ValueError(f"{where}: a skipped or no-eligible-reads run has exported calls")
            statuses[key] = status
            fields = DEPTH_FIELDS.intersection(header)
            if len(fields) > 1:
                raise ValueError(f"{where}: manifest declares two depth bases")
            depth_bases.add(next(iter(fields), "unrecorded"))
            cutoff = float(row[HIMITO_CUTOFF_FIELD]) if HIMITO_CUTOFF_FIELD in header else None
            if cutoff is not None and not 0 <= cutoff <= 1:
                raise ValueError(f"{where}: Himito cutoff must be between 0 and 1")
            cutoffs.add(cutoff)
        if not seen_full:
            raise ValueError("Each run manifest must include the full-depth run")
    if calls.keys() - statuses.keys():
        raise ValueError("Every exported call must match a run in the supplied manifests")
    if len(depth_bases) != 1 or len(cutoffs) != 1:
        raise ValueError("The supplied manifests mix depth bases or Himito cutoffs")
    cutoff = next(iter(cutoffs))
    return statuses, next(iter(depth_bases)), "unrecorded" if cutoff is None else cutoff


def boundary_sites(panels, width, contig_length):
    # CpG BED rows are one base, but eligibility requires the entire two-base motif.
    return {
        begin for sites in panels.values() for begin in sites
        if begin < width or begin + 2 > contig_length - width
    }


def available_arms(calls, statuses, panels, excluded):
    arms = defaultdict(lambda: defaultdict(list))
    for key, status in statuses.items():
        donor, target, _ = key
        if target is not None and status in AVAILABLE and panels[donor]:
            sites = calls.get(key, {})
            arms[target][donor].append(tuple(call for begin, call in sites.items() if begin not in excluded))
    return arms


def call_histogram(draw, thresholds, start, stop):
    """Keep a bin above the plot limit for minimum-coverage counts."""
    calls = np.array(draw, dtype=float, ndmin=2)
    if calls.size == 0:
        return np.zeros((1 + len(thresholds), stop - start + 2), dtype=np.int64)
    depth, scores = calls.T
    bins = np.minimum(depth, stop + 1).astype(int) - start
    counts = [
        np.bincount(bins, minlength=stop - start + 2),
        *(np.bincount(bins[scores > cutoff], minlength=stop - start + 2) for cutoff in thresholds),
    ]
    return np.stack(counts)


def select_kind(values, kind):
    if kind == "Minimum":
        return np.cumsum(values[..., ::-1], axis=-1)[..., ::-1][..., :-1]
    return values[..., :-1]


def divide(numerator, denominator):
    shape = np.broadcast_shapes(np.shape(numerator), np.shape(denominator))
    return np.divide(numerator, denominator, out=np.full(shape, np.nan), where=denominator != 0)


def bootstrap_errors(full, retained, high, supported, reps, seed):
    errors = np.full((2, retained.shape[1]), np.nan)
    if reps < 2 or not np.any(supported) or len(full) < 2:
        return errors
    retained = retained[:, supported]
    high = high[:, supported]
    generator = random.Random(seed)
    fractions = []
    for offset in range(0, reps, BOOTSTRAP_BATCH_SIZE):
        batch = min(BOOTSTRAP_BATCH_SIZE, reps - offset)
        weights = np.stack([
            np.bincount(generator.choices(range(len(full)), k=len(full)), minlength=len(full))
            for _ in range(batch)
        ]).astype(float)
        kept = weights @ retained
        fractions.append(np.stack((divide(kept, (weights @ full)[:, None]), divide(weights @ high, kept))))
    ratios = np.concatenate(fractions, axis=1)
    for number, samples in enumerate(ratios):
        valid = np.count_nonzero(np.isfinite(samples), axis=0) > 1
        standard_errors = np.full(samples.shape[1], np.nan)
        standard_errors[valid] = np.nanstd(samples[:, valid], ddof=1, axis=0)
        errors[number, supported] = standard_errors
    return errors


def specificity_rows(kind, start, thresholds, donor_counts, raw):
    pooled = donor_counts.sum(axis=0)
    covered = donor_counts[:, 0, :] > 0
    scored = covered.sum(axis=0)
    for column, sites in enumerate(pooled[0]):
        for index, cutoff in enumerate(thresholds, start=1):
            donor_specificity = 1 - divide(donor_counts[:, index, column], donor_counts[:, 0, column])
            high = pooled[index, column]
            yield (
                kind, start + column, cutoff, scored[column], sites, high, 1 - high / sites if sites else None,
                np.mean(donor_specificity[covered[:, column]]) if scored[column] else None,
                raw[0, column], raw[index, column],
            )


def panel_tables(draws, panels, thresholds, args):
    if not any(draw for per_donor in draws.values() for draw in per_donor):
        raise ValueError("The selected target-depth arm has no CpG calls to score after boundary exclusion")
    start = min(depth for per_donor in draws.values() for draw in per_donor for depth, _ in draw)
    stop = args.max_coverage
    if stop < start:
        raise ValueError("The maximum plotted coverage is below every observed depth in the selected arm")
    donors = sorted(draws)
    full = np.array([len(panels[donor]) for donor in donors])
    coverage = range(start, stop + 1)
    per_donor = [
        np.sum([call_histogram(draw, thresholds, start, stop) for draw in draws[donor]], axis=0)
        for donor in donors
    ]
    raw_hist = np.stack(per_donor)
    # Collapsing each donor's draws before pooling preserves the per-donor scale
    # for the figure guides, without overweighting donors with more eligible seeds.
    hist = raw_hist / np.array([len(draws[donor]) for donor in donors])[:, None, None]
    raw_counts = raw_hist.sum(axis=0)
    reference = thresholds.index(args.score_cutoff) + 1
    panel_a = []
    panel_b = []
    for kind in DEPTH_KINDS:
        donor_counts = select_kind(hist, kind)
        raw = select_kind(raw_counts, kind)
        if kind == "Minimum":
            pooled = donor_counts.sum(axis=0)
            covered = donor_counts[:, 0, :] > 0
            scored = covered.sum(axis=0)
            rates = divide(pooled[reference], pooled[0])
            retention_errors, exceedance_errors = bootstrap_errors(
                full, donor_counts[:, 0, :], donor_counts[:, reference, :],
                scored >= args.min_donors, args.bootstrap, args.bootstrap_seed,
            )
            for column, reads in enumerate(coverage):
                donor_rates = divide(donor_counts[:, reference, column], donor_counts[:, 0, column])
                panel_a.append((
                    reads, len(donors), scored[column], full.sum(), pooled[0, column], pooled[reference, column],
                    pooled[0, column] / full.sum(), rates[column], 1 - rates[column], retention_errors[column],
                    exceedance_errors[column], np.mean(donor_counts[:, 0, column] / full),
                    np.mean(donor_rates[covered[:, column]]) if scored[column] else None,
                    raw[0, column], raw[reference, column], pooled[reference, column] / len(donors),
                    args.bootstrap if np.isfinite(retention_errors[column]) else 0,
                ))
        panel_b.extend(specificity_rows(kind, start, thresholds, donor_counts, raw))
    return panel_a, panel_b


def pooled_specificity_rows(arms, thresholds):
    """Pool downsampling arms after averaging available seeds within donor and arm."""
    depths = {depth for arm in arms.values() for draws in arm.values()
              for draw in draws for depth, _ in draw}
    start, stop = min(depths), max(depths)
    donors = sorted({donor for arm in arms.values() for donor in arm})
    indices = {donor: index for index, donor in enumerate(donors)}
    shape = (1 + len(thresholds), stop - start + 2)
    hist = np.zeros((len(indices), *shape))
    raw = np.zeros(shape, dtype=np.int64)
    for _, arm in sorted(arms.items()):
        for donor, draws in arm.items():
            counts = np.sum([call_histogram(draw, thresholds, start, stop) for draw in draws], axis=0)
            raw += counts
            hist[indices[donor]] += counts / len(draws)
    for kind in DEPTH_KINDS:
        yield from specificity_rows(kind, start, thresholds, select_kind(hist, kind), select_kind(raw, kind))


def donor_score_histogram_rows(arms, panels):
    """Each donor gets one vote per arm, split equally among its scored draws."""
    full = {donor: (sites.values(),) for donor, sites in panels.items()}
    for target, arm in (*sorted(arms.items()), (None, full)):
        counts = defaultdict(float)
        typical_scored = []
        for draws in arm.values():
            scored = [draw for draw in draws if draw]
            if not scored:
                continue
            typical_scored.append(np.median([len(draw) for draw in scored]))
            weight = 1 / len(scored)
            for draw in scored:
                scores = np.fromiter((score for _, score in draw), dtype=float)
                for cutoff in SCORE_CUTOFFS:
                    high = int(np.count_nonzero(scores > cutoff))
                    # Integer division keeps exact bin edges stable without floating point rounding.
                    bin_index = 100 * HISTOGRAM_BINS_PER_PERCENT * high // len(draw) + 1 if high else 0
                    counts[cutoff, bin_index] += weight
        if not counts:
            continue
        median_scored = np.median(typical_scored)
        for (cutoff, bin_index), donors in sorted(counts.items()):
            lower = max(0, bin_index - 1) / HISTOGRAM_BINS_PER_PERCENT
            upper = bin_index / HISTOGRAM_BINS_PER_PERCENT
            yield target, cutoff, bin_index, lower, upper, donors, len(typical_scored), median_scored


def full_depth_sites(contig, panels, excluded):
    scored_calls = defaultdict(list)
    for panel in panels.values():
        for begin, call in panel.items():
            scored_calls[begin].append(call)
    for begin, values in sorted(scored_calls.items()):
        mean_coverage, mean_score = np.mean(values, axis=0)
        yield contig, begin, begin + 1, len(values), mean_score, str(begin in excluded).lower(), mean_coverage


def full_depth_donor_means(panels, supported_sites, metafora_errors):
    rows = {"all": [], "supported": []}
    for donor, panel in panels.items():
        errors = metafora_errors.get(donor, {})
        for site_set, sites in (("all", panel.keys()), ("supported", panel.keys() & supported_sites)):
            if sites:
                mean_score = fsum(panel[begin][1] for begin in sites) / len(sites)
                error_sites = sites & errors.keys()
                mean_error = fsum(errors[begin] for begin in error_sites) / len(error_sites) if error_sites else None
                rows[site_set].append((len(sites), mean_score, len(error_sites), mean_error))
    for site_set, values in rows.items():
        for row in sorted(values, key=lambda row: (row[1], row[0], row[2], row[3] or 0)):
            yield site_set, *row


def depth_statistics(depths, method):
    if not depths:
        return (None,) * 5
    values = [method(draw) for draw in depths]
    return (*np.quantile(values, [0.1, 0.5, 0.9]), min(values), max(values))


def arm_tables(arms, panels, thresholds):
    coverage_rows = []
    specificity_rows = []
    complete_cohort = set.intersection(*(
        {donor for donor, draws in arm.items() if any(draws)} for arm in arms.values()
    ))
    for label, cohort in (("available", set(panels)), ("complete", complete_cohort)):
        if not cohort:
            continue
        for target, arm in sorted(arms.items()):
            donors = sorted(cohort.intersection(arm))
            by_donor = [arm[donor] for donor in donors]
            if not by_donor:
                continue
            scored_draws = [
                [depth for depth, _ in draw] for donor_draws in by_donor for draw in donor_draws if draw
            ]
            scored = sum(any(draws) for draws in by_donor)
            counts = np.array([np.mean([len(draw) for draw in draws]) for draws in by_donor])
            denominator = sum(len(panels[donor]) for donor in donors)
            median_depth = depth_statistics(scored_draws, np.median)
            mean_depth = depth_statistics(scored_draws, np.mean)
            coverage_rows.append((
                label, target, scored, sum(map(len, by_donor)), len(cohort), counts.sum() / denominator,
                *median_depth[:3], *mean_depth[:3], *median_depth[3:], *mean_depth[3:],
                denominator, counts.sum(), len(donors), len(scored_draws),
            ))
            for cutoff in thresholds:
                high = np.array([
                    np.mean([sum(score > cutoff for _, score in draw) for draw in draws])
                    for draws in by_donor
                ])
                supported = counts > 0
                specificity_rows.append((
                    label, target, cutoff, 1 - high.sum() / counts.sum() if scored else None,
                    scored, counts.sum(), high.sum(),
                    np.mean(1 - high[supported] / counts[supported]) if scored else None,
                ))
    return coverage_rows, specificity_rows


def run_status_rows(calls, statuses, using_manifests, excluded):
    counts = defaultdict(list)
    for key, status in statuses.items():
        donor, target, _ = key
        sites = calls.get(key, {})
        site_count = len(sites)
        if not using_manifests:
            category = "observed_calls_only"
        else:
            category = "complete_empty" if status == COMPLETE and not site_count else status
        retained_count = site_count - len(sites.keys() & excluded)
        counts[(target if target is not None else 0, category)].append((donor, site_count, retained_count))
    return [
        (target or "full", status, len({donor for donor, _, _ in entries}), len(entries),
         sum(site_count for _, site_count, _ in entries), sum(retained for _, _, retained in entries))
        for (target, status), entries in sorted(counts.items())
    ]


def write_table(path, header, rows):
    def cell(value):
        return "" if value is None or isinstance(value, float) and not np.isfinite(value) else value

    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([cell(value) for value in row])


def analyze(args):
    if bool(args.sample_ids_file) != bool(args.run_manifests_file):
        raise ValueError("Supply both --sample-ids-file and --run-manifests-file, or neither")
    if not 0 <= args.score_cutoff <= 100:
        raise ValueError("The score cutoff must be a percent between 0 and 100")
    if min(args.target_depth, args.max_coverage, args.min_donors) < 1 or args.contig_length < 2:
        raise ValueError("Target, coverage, support, and contig length must be positive")
    if args.boundary_exclude_bp < 0 or args.boundary_exclude_bp * 2 >= args.contig_length:
        raise ValueError("Boundary exclusion must be nonnegative and leave an interior between the two windows")
    if args.bootstrap < 0 or args.bootstrap == 1 or args.bootstrap_seed < 0:
        raise ValueError("Use zero or at least two bootstrap replicates and a nonnegative seed")

    contig, calls, panels, metafora_errors = read_calls(args.calls, args.contig_length)
    if args.sample_ids_file:
        statuses, depth_basis, cutoff = manifest_statuses(args.sample_ids_file, args.run_manifests_file, calls, panels)
    else:
        statuses = dict.fromkeys(calls, COMPLETE)
        depth_basis = cutoff = "unrecorded"
    excluded = boundary_sites(panels, args.boundary_exclude_bp, args.contig_length)
    masked_panels = {
        donor: {begin: call for begin, call in sites.items() if begin not in excluded}
        for donor, sites in panels.items()
    }
    if not any(masked_panels.values()):
        raise ValueError("Boundary exclusion removes every full-depth CpG")
    arms = available_arms(calls, statuses, masked_panels, excluded)
    if args.target_depth not in arms:
        raise ValueError("The selected target-depth arm has no available draws with a retained full-depth panel")
    thresholds = sorted(set((*SCORE_CUTOFFS, args.score_cutoff)))
    panel_a, panel_b = panel_tables(arms[args.target_depth], masked_panels, thresholds, args)
    arm_coverage, arm_specificity = arm_tables(arms, masked_panels, thresholds)
    site_rows = list(full_depth_sites(contig, panels, excluded))
    supported_sites = {begin for _, begin, _, donors, *_ in site_rows
                       if 100 * donors >= DONOR_MEAN_SUPPORT_PCT * len(panels)}
    args.output_dir.mkdir(parents=True, exist_ok=False)
    tables = {
        "panel_a.tsv": (
            "coverage donors exceedance_donors full_depth_sites retained_sites high_sites retention "
            "exceedance specificity retention_se exceedance_se retention_donor_weighted "
            "exceedance_donor_weighted raw_retained_calls raw_high_calls mean_high_per_donor bootstrap_replicates",
            panel_a,
        ),
        "panel_b.tsv": (SPECIFICITY_HEADER, panel_b),
        "pooled_specificity.tsv": (SPECIFICITY_HEADER, pooled_specificity_rows(arms, thresholds)),
        "donor_score_histogram.tsv": (
            "target_depth score_cutoff_pct bin lower_pct upper_pct donors scored_donors median_scored_cpgs",
            donor_score_histogram_rows(arms, masked_panels),
        ),
        "full_depth_sites.tsv": (
            "chrom begin end donors mean_score_pct excluded_boundary mean_observed_coverage", site_rows,
        ),
        "full_depth_donor_means.tsv": (
            "site_set scored_cpgs mean_score_pct metafora_scored_cpgs metafora_error_pct",
            full_depth_donor_means(panels, supported_sites, metafora_errors),
        ),
        "arm_coverage.tsv": (
            "cohort target_depth donors draws reference_donors retention median_depth_p10 median_depth_center "
            "median_depth_p90 mean_depth_p10 mean_depth_center mean_depth_p90 median_depth_min median_depth_max "
            "mean_depth_min mean_depth_max full_depth_sites retained_sites available_donors scored_draws",
            arm_coverage,
        ),
        "arm_specificity.tsv": (
            "cohort target_depth score_cutoff_pct specificity donors sites high_sites specificity_donor_weighted",
            arm_specificity,
        ),
        "run_status.tsv": (
            "target_depth status donors draws calls calls_after_boundary_exclusion",
            run_status_rows(calls, statuses, bool(args.sample_ids_file), excluded),
        ),
        "settings.tsv": (
            "setting value", (
                ("contig", contig), ("contig_length", args.contig_length), ("target_depth", args.target_depth),
                ("score_cutoff_pct", args.score_cutoff), ("score_comparison", "strictly_greater"),
                ("histogram_bin_width_pct", 1 / HISTOGRAM_BINS_PER_PERCENT),
                ("full_depth_donor_min_support_pct", DONOR_MEAN_SUPPORT_PCT),
                ("full_depth_donor_mean_eligible_sites", len(supported_sites)),
                ("max_coverage", args.max_coverage), ("min_donors", args.min_donors),
                ("boundary_exclude_bp", args.boundary_exclude_bp), ("boundary_excluded_sites", len(excluded)),
                ("boundary_excluded_full_depth_calls",
                 sum(len(sites.keys() & excluded) for sites in panels.values())),
                ("boundary_excluded_downsample_calls", sum(
                    len(sites.keys() & excluded) for (_, target, _), sites in calls.items() if target is not None
                )),
                ("boundary_excluded_donors", sum(not sites for sites in masked_panels.values())),
                ("bootstrap", args.bootstrap), ("bootstrap_seed", args.bootstrap_seed),
                ("run_status_source", "run_manifests" if args.sample_ids_file else "observed_calls_only"),
                ("sampling_depth_basis", depth_basis), (HIMITO_CUTOFF_FIELD, cutoff), ("donors", len(panels)),
            ),
        ),
    }
    for name, (header, rows) in tables.items():
        write_table(args.output_dir / name, header, rows)
    print(f"Wrote cohort figure tables for {len(panels)} donors to {args.output_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calls", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--target-depth", type=int, default=10)
    parser.add_argument("--score-cutoff", type=float, default=41.7)
    parser.add_argument("--max-coverage", type=int, default=30)
    parser.add_argument("--min-donors", type=int, default=20)
    parser.add_argument("--bootstrap", type=int, default=4000)
    parser.add_argument("--bootstrap-seed", type=int, default=2026)
    parser.add_argument("--contig-length", type=int, default=16569)
    parser.add_argument("--boundary-exclude-bp", type=int, default=BOUNDARY_EXCLUDE_BP,
                        help="Exclude CpGs touching this many reference bases at either end; use 0 to disable")
    parser.add_argument("--sample-ids-file", type=Path)
    parser.add_argument("--run-manifests-file", type=Path)
    try:
        analyze(parser.parse_args())
    except (OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
