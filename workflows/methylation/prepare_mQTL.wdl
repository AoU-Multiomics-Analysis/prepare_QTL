version 1.0
import "../common/ExportRegenie.wdl" as Regenie

import "../common/calculate_phenotypePCs.wdl" as ComputePCs
import "../common/MergeCovariates.wdl" as CovariateMerge
import "MethBat_aggregate_profiles.wdl" as MethBatAggregation

task PrepareMethylationData {
    input {
        File MethylationBed
        File SampleList
        String OutputPrefix
        Float MissingnessThreshold = 5.0

        Int memory
        Int disk_space
        Int num_threads
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b2791470359499910eb62cbdb69489e62892bf9c2b7b1b4cd58aa7d1d34bf578"
    }

command <<<
        set -euo pipefail
        echo "Starting methylation BED preparation for ~{MethylationBed}"
        echo "Using a strict feature missingness threshold of < ~{MissingnessThreshold}%"
        Rscript /tmp/PrepareMethylation.R \
            --MethylationBed "~{MethylationBed}" \
            --SampleList "~{SampleList}" \
            --OutputPrefix "~{OutputPrefix}" \
            --MissingnessThreshold ~{MissingnessThreshold}
        echo "Completed methylation BED preparation for ~{OutputPrefix}"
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

        # Supply the aligned chromosome outputs to prepare QTL data from MethBat.
        Array[File] MethBatProfileBeds = []
        Array[File] MethBatRegionSummaries = []
        Array[File] MethBatVariabilityMoments = []
        Array[File] MethBatProfileMetadata = []
        Array[String] MethBatChromosomes = []
        Int MethBatMinDonorCallPercent = 95
        String MethBatImage = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
        File SampleList
        String OutputPrefix
        File? AdditionalCovariates
        Float MissingnessThreshold = 5.0

        Int memory
        Int disk_space
        Int num_threads

    }

    parameter_meta {
        MethylationBed: "Existing merged phenotype BED. Omit when supplying MethBat chromosome outputs."
        MethBatProfileBeds: "One combined methylation donor matrix from each expected chromosome."
        MethBatRegionSummaries: "One summary per chromosome in MethBatChromosomes order."
        MethBatVariabilityMoments: "One signed log2 M-value moments TSV per chromosome in MethBatChromosomes order. Older profile BEDs and folded-logit moments are accepted together for recomputation."
        MethBatProfileMetadata: "One profiling provenance TSV per chromosome in MethBatChromosomes order."
        MethBatChromosomes: "Expected chromosome labels, in the order of all four MethBat file arrays."
        MethBatMinDonorCallPercent: "Minimum percent of profiling donors with a combined phenotype after fitting the cohort trend."
        MethBatImage: "Published runtime with Python 3, R, scrapper 1.8.0, dplyr, and limma."
    }

    Boolean use_methbat_profiles = !defined(MethylationBed) ||
        length(MethBatProfileBeds) + length(MethBatRegionSummaries) + length(MethBatVariabilityMoments) +
        length(MethBatProfileMetadata) + length(MethBatChromosomes) > 0

    if (use_methbat_profiles) {
        call MethBatAggregation.MethBatAggregateProfiles as AggregateMethBat {
            input:
                profile_beds = MethBatProfileBeds,
                region_summaries = MethBatRegionSummaries,
                variability_moments = MethBatVariabilityMoments,
                profile_metadata = MethBatProfileMetadata,
                chromosomes = MethBatChromosomes,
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
