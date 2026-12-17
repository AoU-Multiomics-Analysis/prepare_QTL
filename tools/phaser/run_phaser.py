"""Check the localized RNA alignment and run phASER on one selected VCF."""

import argparse
import csv
from pathlib import Path
import re
import subprocess
import sys

import pysam

from local_inputs import check_sample, local_file


def check_pair(sample, bam_sample):
    with pysam.AlignmentFile(
        "input.bam", "rb", require_index=True
    ) as bam, pysam.VariantFile("input.vcf.gz") as vcf:
        if not bam.is_bam or bam.header.get("HD", {}).get("SO") != "coordinate":
            raise SystemExit("Supply a sorted BAM with SO:coordinate in the header.")
        names = {rg["SM"] for rg in bam.header.get("RG", []) if rg.get("SM")}
        if names and names != {bam_sample or sample}:
            raise SystemExit("BAM SM mismatch. Check the RNA to VCF sample mapping.")
        if not names:
            if bam_sample:
                raise SystemExit("The BAM has no SM tag for the specified BAM sample.")
            print("[RunPhaser] WARNING - No BAM SM tag. Verify the sample mapping.")
        if list(vcf.header.samples) != [sample]:
            raise SystemExit("Expected one matching sample in the selected VCF.")
        if vcf.index is None or not vcf.index.keys():
            raise SystemExit("The selected VCF index is missing or empty.")
        shared = []
        for contig in vcf.index.keys():
            # phASER quotes contigs in a shell command and reserves '~' for IDs.
            if not re.fullmatch(r"[A-Za-z0-9_.][A-Za-z0-9_.-]*", contig):
                raise SystemExit("Unsupported contig name in the selected VCF.")
            if contig not in bam.references:
                if re.fullmatch(r"(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)", contig):
                    raise SystemExit(
                        f"Missing BAM chromosome {contig}. Check chromosome names."
                    )
                continue
            length = vcf.header.contigs[contig].length
            if length and length != bam.get_reference_length(contig):
                raise SystemExit(
                    f"Length mismatch for {contig}. Check the genome builds."
                )
            shared.append(contig)
        omitted = len(vcf.index.keys()) - len(shared)
    if not shared:
        raise SystemExit("No shared contigs. Check the builds and chromosome names.")
    if not omitted:
        return "input.vcf.gz", 0
    # The TOPMed RNA reference can omit alternate loci and decoy sequences.
    print(f"[RunPhaser] Skipping {omitted} non-primary contigs absent from the BAM.")
    subprocess.run(
        [
            "bcftools",
            "view",
            "--no-version",
            "-r",
            ",".join(shared),
            "-Oz",
            "--write-index=tbi",
            "-o",
            "shared.vcf.gz",
            "input.vcf.gz",
        ],
        check=True,
    )
    return "shared.vcf.gz", omitted


def write_summary(sample, omitted):
    with pysam.VariantFile("rna.vcf.gz") as result:
        if result.index is None or list(result.header.samples) != [sample]:
            raise SystemExit("Check the output VCF index and sample.")
        selected = phased = 0
        for record in result:
            selected += 1
            phased += int(record.samples[0].phased)
    with open("rna.allelic_counts.txt") as counts:
        covered = sum(1 for _ in counts) - 1
    with open("rna.haplotypes.txt") as haplotypes:
        sizes = [
            int(row["variants"])
            for row in csv.DictReader(haplotypes, delimiter="\t")
            if int(row["variants"]) > 1
        ]
    with open("rna.qc.tsv", "w") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "vcf_sample",
                "omitted_contigs",
                "selected_hets",
                "input_phased",
                "input_unphased",
                "covered_hets",
                "local_phased_hets",
                "local_blocks",
            ]
        )
        writer.writerow(
            [
                sample,
                omitted,
                selected,
                phased,
                selected - phased,
                covered,
                sum(sizes),
                len(sizes),
            ]
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--bam-sample")
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bai", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--tbi", required=True)
    parser.add_argument("--paired-end", required=True, choices=("0", "1"))
    parser.add_argument("--pass-only", required=True, choices=("0", "1"))
    parser.add_argument("--min-mapq", required=True, type=int)
    parser.add_argument("--min-baseq", required=True, type=int)
    parser.add_argument("--threads", required=True, type=int)
    parser.add_argument("--exclude-bed")
    parser.add_argument("--count-exclude-bed")
    args = parser.parse_args()
    check_sample(args.sample)
    if (
        not 0 <= args.min_mapq <= 255
        or not 0 <= args.min_baseq <= 93
        or args.threads < 1
    ):
        parser.error("Use MAPQ 0–255, base quality 0–93 and threads > 0.")

    # Cromwell can put each index in a separate directory. Do not modify the inputs.
    for name, value in [
        ("input.bam", args.bam),
        ("input.bam.bai", args.bai),
        ("input.vcf.gz", args.vcf),
        ("input.vcf.gz.tbi", args.tbi),
    ]:
        Path(name).symlink_to(local_file(value, name))

    if Path(args.tbi).name != Path(args.vcf).name + ".tbi":
        parser.error("The selected VCF and its index have different basenames.")

    options = []
    for flag, value in [
        ("--blacklist", args.exclude_bed),
        ("--haplo_count_blacklist", args.count_exclude_bed),
    ]:
        if value is not None:
            options.extend([flag, str(local_file(value, flag))])
    selected_vcf, omitted = check_pair(args.sample, args.bam_sample)
    Path("scratch").mkdir()
    # The VCF contains only selected sites. Preserve all input GT values.
    command = [
        sys.executable,
        str(Path(__file__).parent / "phaser" / "phaser.py"),
        "--bam",
        "input.bam",
        "--vcf",
        selected_vcf,
        "--sample",
        args.sample,
        "--o",
        "rna",
        "--temp_dir",
        "scratch",
        "--threads",
        str(args.threads),
        "--paired_end",
        args.paired_end,
        "--mapq",
        str(args.min_mapq),
        "--baseq",
        str(args.min_baseq),
        "--pass_only",
        args.pass_only,
        "--prefilter_hets",
        "0",
        "--reintegrate_vcf",
        "0",
        "--gw_phase_vcf",
        "0",
        "--unique_ids",
        "1",
        "--id_separator",
        "~",
        *options,
    ]
    print("[RunPhaser] Starting phASER. See phaser.log for details.", flush=True)
    with open("phaser.log", "w") as log:
        status = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if status.returncode:
        # Report the cause in the task log without copying the full per-sample log.
        tail = Path("phaser.log").read_text(errors="replace").splitlines()[-8:]
        print("\n".join(tail).replace(args.sample, "[sample]"), file=sys.stderr)
        raise SystemExit(f"phASER failed with exit status {status.returncode}.")
    write_summary(args.sample, omitted)


if __name__ == "__main__":
    main()
