version 1.0
import "../common/ExportRegenie.wdl" as Regenie

import "../common/calculate_phenotypePCs.wdl" as ComputePCs
import "../common/MergeCovariates.wdl" as CovariateMerge
import "MethBat_aggregate_profiles.wdl" as MethBatAggregation

task PrepareMethylationData {
    input {
        File MethylationBed
        File? SampleList
        String OutputPrefix
        Float MissingnessThreshold = 5.0

        Int memory
        Int disk_space
        Int num_threads
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
    }

    command <<<
        set -euo pipefail
        stage=prepare_methylation_data
        printf 'stage=%s start_time=%s dimensions=per-region outputs=raw,INT,scaled methylation BEDs\n' \
            "$stage" "$(date -u +%FT%TZ)"
        IFS= read -r methylation_bed < '~{write_lines([MethylationBed])}'
        IFS= read -r output_prefix < '~{write_lines([OutputPrefix])}'
        if [[ "$methylation_bed" == gs://* || ! -f "$methylation_bed" || ! -r "$methylation_bed" ]]; then
            printf 'ERROR localization: cannot read methylation BED %s\n' "$methylation_bed" >&2
            exit 1
        fi

        if ~{true="true" false="false" defined(SampleList)}; then
            IFS= read -r sample_list < '~{write_lines(select_all([SampleList]))}'
            if [[ "$sample_list" == gs://* || ! -f "$sample_list" || ! -r "$sample_list" ]]; then
                printf 'ERROR localization: cannot read sample list %s\n' "$sample_list" >&2
                exit 1
            fi
        else
            sample_list=all_samples.tsv
            Rscript --vanilla - "$methylation_bed" "$sample_list" <<'SAMPLE_LIST_R'
args <- commandArgs(trailingOnly = TRUE)
bed <- gzfile(args[[1L]], open = "rt", encoding = "UTF-8")
header <- readLines(bed, n = 1L, warn = FALSE)
close(bed)
if (length(header) != 1L) {
    stop("The methylation BED has no header")
}
columns <- names(data.table::fread(
    text = paste0(header, "\n"),
    sep = "\t",
    header = TRUE,
    nrows = 0L
))
if (length(columns) < 6L) {
    stop("The methylation BED must have four interval columns and at least two donor columns")
}
writeLines(c("sample_id", columns[-seq_len(4L)]), args[[2L]])
SAMPLE_LIST_R
            echo "Using all donor columns from the methylation BED"
        fi

        echo "Using a strict feature missingness threshold of < ~{MissingnessThreshold}%"
        Rscript /tmp/PrepareMethylation.R \
            --MethylationBed "$methylation_bed" \
            --SampleList "$sample_list" \
            --OutputPrefix "$output_prefix" \
            --MissingnessThreshold "~{MissingnessThreshold}"
        printf 'stage=%s completion_time=%s dimensions=complete outputs=raw,INT,scaled methylation BEDs\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    runtime {
        docker: docker_image
        memory: "~{memory}GB"
        disks: "local-disk ~{disk_space} HDD"
        cpu: "~{num_threads}"
    }

    output {
        File IntMethylationBed = "~{OutputPrefix}.methylation.INT.bed.gz"
        File ScaledMethylationBed = "~{OutputPrefix}.methylation.scaled.bed.gz"
        File RawMethylationBed = "~{OutputPrefix}.methylation.raw.bed.gz"
        File IntConnectivityOutliers = "~{OutputPrefix}.methylation.INT.connectivity_outliers.tsv"
        File ScaledConnectivityOutliers = "~{OutputPrefix}.methylation.scaled.connectivity_outliers.tsv"
    }
}

workflow mQTLPrepareData {
    input {
        Int RegeniePhenotypesPerFile = 100
        String calculate_phenotypepcs__computep_cs_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        String mergecovariates__merge_covariatesr_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        String prepare_mqtl__prepare_methylation_data_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        File? MethylationBed

        File? MethBatProfileManifest
        # Existing configurations can supply the aligned output arrays directly.
        Array[File] MethBatProfileBeds = []
        Array[File] MethBatRegionSummaries = []
        Array[File] MethBatVariabilityMoments = []
        Array[File] MethBatProfileMetadata = []
        Array[String] MethBatChromosomes = []
        Int MethBatMinDonorCallPercent = 95
        String MethBatImage = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
        File? SampleList
        String OutputPrefix
        File? AdditionalCovariates
        Float MissingnessThreshold = 5.0

        Int memory
        Int disk_space
        Int num_threads

    }

    parameter_meta {
        MethylationBed: "Existing merged phenotype BED. Omit when supplying MethBat chromosome outputs."
        MethBatProfileManifest: "TSV with chromosome, profile_bed, region_summary, variability_moments, and profile_metadata columns. Leave the explicit MethBat arrays empty when using a manifest."
        SampleList: "Optional TSV of analysis donor IDs. If omitted, use all donor columns in the phenotype BED."
        MethBatProfileBeds: "One combined methylation donor matrix from each expected chromosome."
        MethBatRegionSummaries: "One summary per chromosome in MethBatChromosomes order."
        MethBatVariabilityMoments: "One signed log2 M-value moments TSV per chromosome in MethBatChromosomes order. Older profile BEDs and folded-logit moments are accepted together for recomputation."
        MethBatProfileMetadata: "One profiling provenance TSV per chromosome in MethBatChromosomes order."
        MethBatChromosomes: "Expected chromosome labels, in the order of all four MethBat file arrays."
        MethBatMinDonorCallPercent: "Minimum percent of profiling donors with a combined phenotype after fitting the cohort trend."
        MethBatImage: "Published runtime with Python 3, R, scrapper 1.8.0, dplyr, and limma."
    }

    Boolean has_methbat_arrays =
        length(MethBatProfileBeds) + length(MethBatRegionSummaries) + length(MethBatVariabilityMoments) +
        length(MethBatProfileMetadata) + length(MethBatChromosomes) > 0
    Boolean use_methbat_profiles = defined(MethBatProfileManifest) || has_methbat_arrays || !defined(MethylationBed)

    if (defined(MethBatProfileManifest)) {
        call MethBatAggregation.ReadMethBatProfileManifest {
            input:
                manifest_file = select_first([MethBatProfileManifest]),
                conflicting_inputs = has_methbat_arrays || defined(MethylationBed),
                docker_image = MethBatImage
        }

        # Declare manifest paths as Files before Cromwell localizes the downstream tasks.
        Array[File] manifest_profile_beds = ReadMethBatProfileManifest.profile_beds
        Array[File] manifest_region_summaries = ReadMethBatProfileManifest.region_summaries
        Array[File] manifest_variability_moments = ReadMethBatProfileManifest.variability_moments
        Array[File] manifest_profile_metadata = ReadMethBatProfileManifest.profile_metadata
    }

    if (use_methbat_profiles) {
        call MethBatAggregation.MethBatAggregateProfiles as AggregateMethBat {
            input:
                profile_beds = select_first([manifest_profile_beds, MethBatProfileBeds]),
                region_summaries = select_first([manifest_region_summaries, MethBatRegionSummaries]),
                variability_moments = select_first([manifest_variability_moments, MethBatVariabilityMoments]),
                profile_metadata = select_first([manifest_profile_metadata, MethBatProfileMetadata]),
                chromosomes = select_first([ReadMethBatProfileManifest.chromosomes, MethBatChromosomes]),
                prefix = OutputPrefix,
                min_donor_call_percent = MethBatMinDonorCallPercent,
                docker_image = MethBatImage,
                legacy_bed_supplied = defined(MethylationBed)
        }
    }

    call PrepareMethylationData {
        input:
            MethylationBed = select_first([AggregateMethBat.combined_bed, MethylationBed]),
            SampleList = SampleList,
            OutputPrefix = OutputPrefix,
            MissingnessThreshold = MissingnessThreshold,
            memory = memory,
            disk_space = disk_space,
            num_threads = num_threads,
            docker_image = prepare_mqtl__prepare_methylation_data_image
    }

    call ComputePCs.PhenotypePCs as IntPhenotypePCs {
        input:
      calculate_phenotypepcs__computep_cs_image = calculate_phenotypepcs__computep_cs_image,

            BedFile = PrepareMethylationData.IntMethylationBed,
            OutputPrefix = OutputPrefix + ".methylation",
            OutputSuffix = ".INT",
            memory = memory,
            disk_space = disk_space,
            num_threads = num_threads
  }

    call ComputePCs.PhenotypePCs as ScaledPhenotypePCs {
        input:
      calculate_phenotypepcs__computep_cs_image = calculate_phenotypepcs__computep_cs_image,

            BedFile = PrepareMethylationData.ScaledMethylationBed,
            OutputPrefix = OutputPrefix + ".methylation",
            OutputSuffix = ".scaled",
            memory = memory,
            disk_space = disk_space,
            num_threads = num_threads
  }

    if (defined(AdditionalCovariates)) {
        call CovariateMerge.MergeCovariates as MergeIntAdditionalCovariates {
            input:
      mergecovariates__merge_covariatesr_image = mergecovariates__merge_covariatesr_image,

                GenotypePCs = select_first([AdditionalCovariates]),
                MolecularPCs = IntPhenotypePCs.OutPhenotypePCs,
                OutputPrefix = OutputPrefix + ".methylation",
                OutputSuffix = ".INT"
  }

        call CovariateMerge.MergeCovariates as MergeScaledAdditionalCovariates {
            input:
      mergecovariates__merge_covariatesr_image = mergecovariates__merge_covariatesr_image,

                GenotypePCs = select_first([AdditionalCovariates]),
                MolecularPCs = ScaledPhenotypePCs.OutPhenotypePCs,
                OutputPrefix = OutputPrefix + ".methylation",
                OutputSuffix = ".scaled"
  }
    }

    call Regenie.ExportRegenie as ExportIntRegenie {
        input:
            Bed = PrepareMethylationData.IntMethylationBed,
            Covariates = select_first([MergeIntAdditionalCovariates.QtlCovariates, IntPhenotypePCs.OutPhenotypePCs]),
            CovariateFormat = if defined(AdditionalCovariates) then "tensor" else "sample",
            OutputPrefix = OutputPrefix + ".methylation.INT",
            PhenotypesPerFile = RegeniePhenotypesPerFile,
            DiskGB = disk_space
    }

    call Regenie.ExportRegenie as ExportScaledRegenie {
        input:
            Bed = PrepareMethylationData.ScaledMethylationBed,
            Covariates = select_first([MergeScaledAdditionalCovariates.QtlCovariates, ScaledPhenotypePCs.OutPhenotypePCs]),
            CovariateFormat = if defined(AdditionalCovariates) then "tensor" else "sample",
            OutputPrefix = OutputPrefix + ".methylation.scaled",
            PhenotypesPerFile = RegeniePhenotypesPerFile,
            DiskGB = disk_space
    }

    call Regenie.ExportRegenie as ExportRawRegenie {
        input:
            Bed = PrepareMethylationData.RawMethylationBed,
            Covariates = AdditionalCovariates,
            CovariateFormat = "sample",
            OutputPrefix = OutputPrefix + ".methylation.raw",
            PhenotypesPerFile = RegeniePhenotypesPerFile,
            DiskGB = disk_space
    }

    output {
        File? MethBatFilteredBed = AggregateMethBat.combined_bed
        File? MethBatMergedRegionSummary = AggregateMethBat.merged_region_summary
        File? MethBatVariabilityStatistics = AggregateMethBat.variability_statistics
        String? MethBatVariabilityFitStatus = AggregateMethBat.variability_fit_status
        File? MethBatVariableRegionsBed = AggregateMethBat.variable_regions_bed

        Array[File] IntRegeniePhenotypes = ExportIntRegenie.Phenotypes
        File? IntRegenieCovariates = ExportIntRegenie.CovariatesOut
        File IntRegenieTraitMap = ExportIntRegenie.TraitMap
        File IntRegenieBatches = ExportIntRegenie.Batches
        File IntRegenieExcludedSamples = ExportIntRegenie.ExcludedSamples
        File IntRegenieLog = ExportIntRegenie.Log
        Array[File] ScaledRegeniePhenotypes = ExportScaledRegenie.Phenotypes
        File? ScaledRegenieCovariates = ExportScaledRegenie.CovariatesOut
        File ScaledRegenieTraitMap = ExportScaledRegenie.TraitMap
        File ScaledRegenieBatches = ExportScaledRegenie.Batches
        File ScaledRegenieExcludedSamples = ExportScaledRegenie.ExcludedSamples
        File ScaledRegenieLog = ExportScaledRegenie.Log
        Array[File] RawRegeniePhenotypes = ExportRawRegenie.Phenotypes
        File? RawRegenieCovariates = ExportRawRegenie.CovariatesOut
        File RawRegenieTraitMap = ExportRawRegenie.TraitMap
        File RawRegenieBatches = ExportRawRegenie.Batches
        File RawRegenieExcludedSamples = ExportRawRegenie.ExcludedSamples
        File RawRegenieLog = ExportRawRegenie.Log

        File IntBedFile = PrepareMethylationData.IntMethylationBed
        File ScaledBedFile = PrepareMethylationData.ScaledMethylationBed
        File RawBedFile = PrepareMethylationData.RawMethylationBed
        File IntConnectivityOutliers = PrepareMethylationData.IntConnectivityOutliers
        File ScaledConnectivityOutliers = PrepareMethylationData.ScaledConnectivityOutliers
        File IntPhenotypePCsOut = IntPhenotypePCs.OutPhenotypePCs
        File ScaledPhenotypePCsOut = ScaledPhenotypePCs.OutPhenotypePCs
        File? IntQtlCovariates = MergeIntAdditionalCovariates.QtlCovariates
        File? ScaledQtlCovariates = MergeScaledAdditionalCovariates.QtlCovariates
    }
}
