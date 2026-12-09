library(tidyverse)
library(data.table)
library(PCAtools)
library(janitor)

script_file <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_file) > 0) {
    script_file <- sub("^--file=", "", script_file[[1]])
} else {
    script_file <- "scripts/common/calculate_PCs.R"
}
source(file.path(dirname(normalizePath(script_file)), "PCOutputUtils.R"))

########## PARSE COMMAND LINE ARGUMENTS ##########

option_list <- list(
    optparse::make_option(c("--bed_file"), type="character", default=NULL,
                        help="Sample to be used in processing expression marix", metavar = "type"),
    optparse::make_option(c("--output_prefix"), type="character", default=NULL,
                        help="Sample to be used in processing expression marix", metavar = "type"),
    optparse::make_option(c("--output_suffix"), type="character", default="",
                        help="Optional suffix to add before the .tsv extension", metavar = "type")
  #  optparse::make_option(c("--genetic_covariates"), type="character", default=NULL,
                        #help="Sample to be used in processing expression marix", metavar = "type")

    )
opt <- optparse::parse_args(optparse::OptionParser(option_list=option_list))



genetic_PCs <- opt$genetic_covariates
bed_file <- opt$bed_file
prefix <- opt$output_prefix
suffix <- opt$output_suffix

phenotype_pcs_out <- paste0(prefix,'_phenotype_PCs',suffix,'.tsv')
phenotype_pcs_all_out <- paste0(prefix,'_phenotype_PCs',suffix,'.all.tsv')
#QTL_covariates <- paste0(prefix,'_QTL_covariates.tsv')
message(paste0('Writing to: ' ,phenotype_pcs_out))

######## FUNCTIONS ########
compute_pcs <- function(expression_df){

subsetted_expression_dat <- expression_df[-seq_len(4)]
pca_standardized <- PCAtools::pca(subsetted_expression_dat)
n_pcs <- chooseGavishDonoho( subsetted_expression_dat ,  var.explained = pca_standardized$sdev^2, noise = 1)
message(paste0('Using' , n_pcs,' PCs'))
list(rotated = pca_standardized$rotated, n_pcs = n_pcs)
}




####### ANALYSIS BEGIN ########

bed_df <- readr::read_tsv(bed_file, name_repair = "minimal")
bed_columns <- names(bed_df)
if (any(!nzchar(bed_columns)) || anyDuplicated(bed_columns)) {
    stop("BED column names must be nonempty and unique")
}
message('Bed file loaded')

message('Computing PCs')
PCA_data <- compute_pcs(bed_df)
sample_ids <- bed_columns[-seq_len(4)]
if (!identical(rownames(PCA_data$rotated), sample_ids)) {
    stop("PCA row IDs do not match the BED sample IDs in order")
}
#genetic_PCs <- fread(genetic_PCs) %>% dplyr::rename( 'ID'= 'sample_id')

message('Writing PCs')
# writes phenotype PC to output
write_pca_outputs(
    rotated = PCA_data$rotated,
    n_pcs = PCA_data$n_pcs,
    selected_path = phenotype_pcs_out,
    all_path = phenotype_pcs_all_out
)

# merges genetic PCs and phenotype PCs
#merged_data <- genetic_PCs %>%
    #inner_join(PCA_data,by = 'ID') %>%
    #dplyr::select(ID,everything()) %>%
    #distinct()

## formats covariates data for tensorQTL
#output_data <- merged_data %>%
    #arrange(ID) %>%
    #t() %>%
    #data.frame()
    #janitor::row_to_names(row_number = 1) %>%
    #rownames_to_column('ID')

#output_data %>% write_tsv(QTL_covariates)
