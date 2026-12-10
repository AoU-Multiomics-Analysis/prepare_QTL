version 1.0
import "../common/ExportRegenie.wdl" as Regenie

import "../common/calculate_phenotypePCs.wdl" as ComputePCs
import "../common/MergeCovariates.wdl" as CovariateMerge
import "MethBat_aggregate_profiles.wdl" as MethBatAggregation

task PrepareMethylationData {
    input {
        File MethylationBed
        String OutputPrefix

        Int memory
        Int disk_space
        Int num_threads
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
    }

    command <<<
        set -euo pipefail
        stage=prepare_methylation_data
        printf 'stage=%s start_time=%s dimensions=per-region outputs=raw,INT,scaled methylation BEDs\n' \
            "$stage" "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
        IFS= read -r methylation_bed < '~{write_lines([MethylationBed])}'
        IFS= read -r output_prefix < '~{write_lines([OutputPrefix])}'
        if [[ "$methylation_bed" == gs://* || ! -f "$methylation_bed" || ! -r "$methylation_bed" ]]; then
            printf 'ERROR localization: cannot read methylation BED %s\n' "$methylation_bed" >&2
            exit 1
        fi

        sample_list=all_samples.tsv
        Rscript --vanilla -e '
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
        ' "$methylation_bed" "$sample_list"
        echo "Using the donor columns selected during MethBat filtering"

        # The bundled R driver still needs a limit. This admits every region with a call.
        Rscript /tmp/PrepareMethylation.R \
            --MethylationBed "$methylation_bed" \
            --SampleList "$sample_list" \
            --OutputPrefix "$output_prefix" \
            --MissingnessThreshold 100
        printf 'stage=%s completion_time=%s dimensions=complete outputs=raw,INT,scaled methylation BEDs\n' \
            "$stage" "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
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
        Boolean PrepareRegeniePhenotypes = true
        Int RegeniePhenotypesPerFile = 100
        String calculate_phenotypepcs__computep_cs_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        String mergecovariates__merge_covariatesr_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        String prepare_mqtl__prepare_methylation_data_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
        File MethBatProfileManifest
        Int MethBatMinDonorCallPercent
        String MethBatImage = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
        File? SampleList
        String OutputPrefix
        File? AdditionalCovariates

        Int memory
        Int disk_space
        Int num_threads

    }

    parameter_meta {
        MethBatProfileManifest: "TSV with one row per chromosome and columns chromosome, profile_bed, region_summary, variability_moments, and profile_metadata."
        SampleList: "Optional TSV of analysis donor IDs. If omitted, use all profiling donors."
        MethBatMinDonorCallPercent: "Minimum percentage of the selected analysis donors with a combined methylation estimate. The cutoff is inclusive and accepts integers from 0 to 100."
        PrepareRegeniePhenotypes: "Enable the raw, scaled, and inverse-normal REGENIE exports."
        RegeniePhenotypesPerFile: "Maximum number of phenotypes per REGENIE file when export is enabled."
        MethBatImage: "Published runtime with Python 3, R, scrapper 1.8.0, dplyr, and limma."
    }

    call MethBatAggregation.ReadMethBatProfileManifest {
        input:
            manifest_file = MethBatProfileManifest,
            docker_image = MethBatImage
    }

    # Declare the manifest paths as Files for downstream localization.
    Array[File] profile_beds = ReadMethBatProfileManifest.profile_beds
    Array[File] region_summaries = ReadMethBatProfileManifest.region_summaries
    Array[File] variability_moments = ReadMethBatProfileManifest.variability_moments
    Array[File] profile_metadata = ReadMethBatProfileManifest.profile_metadata

    call MethBatAggregation.MethBatAggregateProfiles as AggregateMethBat {
        input:
            profile_beds = profile_beds,
            region_summaries = region_summaries,
            variability_moments = variability_moments,
            profile_metadata = profile_metadata,
            chromosomes = ReadMethBatProfileManifest.chromosomes,
            sample_list = SampleList,
            prefix = OutputPrefix,
            min_donor_call_percent = MethBatMinDonorCallPercent,
            docker_image = MethBatImage
    }

    call PrepareMethylationData {
        input:
            MethylationBed = AggregateMethBat.combined_bed,
            OutputPrefix = OutputPrefix,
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

    if (PrepareRegeniePhenotypes) {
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
    }

    output {
        File? MethBatFilteredBed = AggregateMethBat.combined_bed
        File? MethBatMergedRegionSummary = AggregateMethBat.merged_region_summary
        File? MethBatVariabilityStatistics = AggregateMethBat.variability_statistics
        String? MethBatVariabilityFitStatus = AggregateMethBat.variability_fit_status
        File? MethBatVariableRegionsBed = AggregateMethBat.variable_regions_bed

        Array[File] IntRegeniePhenotypes = select_first([ExportIntRegenie.Phenotypes, []])
        File? IntRegenieCovariates = ExportIntRegenie.CovariatesOut
        File? IntRegenieTraitMap = ExportIntRegenie.TraitMap
        File? IntRegenieBatches = ExportIntRegenie.Batches
        File? IntRegenieExcludedSamples = ExportIntRegenie.ExcludedSamples
        File? IntRegenieLog = ExportIntRegenie.Log
        Array[File] ScaledRegeniePhenotypes = select_first([ExportScaledRegenie.Phenotypes, []])
        File? ScaledRegenieCovariates = ExportScaledRegenie.CovariatesOut
        File? ScaledRegenieTraitMap = ExportScaledRegenie.TraitMap
        File? ScaledRegenieBatches = ExportScaledRegenie.Batches
        File? ScaledRegenieExcludedSamples = ExportScaledRegenie.ExcludedSamples
        File? ScaledRegenieLog = ExportScaledRegenie.Log
        Array[File] RawRegeniePhenotypes = select_first([ExportRawRegenie.Phenotypes, []])
        File? RawRegenieCovariates = ExportRawRegenie.CovariatesOut
        File? RawRegenieTraitMap = ExportRawRegenie.TraitMap
        File? RawRegenieBatches = ExportRawRegenie.Batches
        File? RawRegenieExcludedSamples = ExportRawRegenie.ExcludedSamples
        File? RawRegenieLog = ExportRawRegenie.Log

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
