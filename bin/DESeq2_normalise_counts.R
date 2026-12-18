#!/usr/bin/env Rscript

library(optparse)
library(DESeq2)
if (!require("tidyverse")) {
    lapply(c("readr", "tibble", "purrr", "tidyr", "stringr", "ggplot2"),
        library,
        character.only = TRUE
    )
} else {
    library(tidyverse)
}


option_list <- list(
    make_option(c("-c", "--counts"),
        type = "character", default = NULL,
        help = "table of read counts per gene", metavar = "character"
    ),
    make_option(c("-l", "--lengths"),
        type = "character", default = NULL,
        help = "table of effective lengths per gene", metavar = "character"
    ),
    make_option(c("-L", "--gene_lengths"),
        type = "character", default = NULL,
        help = "table of gene (target) lengths per gene; the nTPM divisor",
        metavar = "character"
    ),
    make_option(c("-m", "--metadata"),
        type = "character", default = NULL,
        help = "sample metadata (sample_name, dna_sample_id); used to take the
                median gene length over isolates, not samples",
        metavar = "character"
    ),
    make_option(c("-g", "--gpa"),
        type = "character", default = NULL,
        help = "optional Panaroo gene_presence_absence CSV: gene names and
                annotations for gene_info.tsv",
        metavar = "character"
    ),
    make_option(c("-o", "--outdir"),
        type = "character", default = NULL,
        help = "output directory for results", metavar = "character"
    )
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

counts_f <- opt$counts
lengths_f <- opt$lengths
metadata_f <- opt$metadata
outdir <- opt$outdir
gene_lengths_f <- opt$gene_lengths
if (is.null(counts_f) || is.null(lengths_f) || is.null(gene_lengths_f) ||
    is.null(metadata_f) || is.null(outdir)) {
    stop("--counts, --lengths, --gene_lengths, --metadata and --outdir are all required")
}


## Read data
counts_tab <- suppressMessages(read_tsv(counts_f))
lengths_tab <- suppressMessages(read_tsv(lengths_f))

lengths_tab <- lengths_tab[match(counts_tab$Gene, lengths_tab$Gene), ]
gene_lengths_tab <- suppressMessages(read_tsv(gene_lengths_f))
gene_lengths_tab <- gene_lengths_tab[match(counts_tab$Gene, gene_lengths_tab$Gene), ]

gene_ids <- counts_tab$Gene
## check.names = FALSE keeps sample names as given (e.g. "PA-01" or "1234"
## would otherwise become "PA.01" and "X1234")
counts_tab <- data.frame(counts_tab[, 2:ncol(counts_tab)], check.names = FALSE)
lengths_tab <- data.frame(lengths_tab[, 2:ncol(lengths_tab)], check.names = FALSE)
gene_lengths_tab <- data.frame(gene_lengths_tab[, colnames(lengths_tab)], check.names = FALSE)
rownames(counts_tab) <- rownames(lengths_tab) <- gene_ids

## isolate (dna_sample_id) of each sample
metadata <- suppressMessages(read_tsv(metadata_f, col_types = cols(.default = "c")))
isolate <- metadata$dna_sample_id[match(colnames(lengths_tab), metadata$sample_name)]
if (any(is.na(isolate))) {
    stop(paste(
        "samples missing from the metadata:",
        paste(colnames(lengths_tab)[is.na(isolate)], collapse = ", ")
    ))
}

## scale counts to reads per median gene length. The median is over isolates,
## so isolates with several RNA-seq samples don't count more than others:
## first each isolate's length (median over its samples' effective lengths,
## which differ slightly with each sample's fragment length distribution),
## then the median of those over isolates. NA (absent) is ignored throughout.
len_mat <- as.matrix(lengths_tab)
isolate_lens <- matrix(
    vapply(split(seq_len(ncol(len_mat)), isolate),
        function(j) rowMedians(len_mat[, j, drop = FALSE], na.rm = TRUE),
        FUN.VALUE = numeric(nrow(len_mat))
    ),
    nrow = nrow(len_mat)
)
median_lens <- rowMedians(isolate_lens, na.rm = TRUE)
names(median_lens) <- gene_ids

counts_tab_scaled <- (counts_tab / lengths_tab)
counts_tab_scaled <- sweep(counts_tab_scaled, 1, median_lens, "*")


colData <- data.frame(sample_name = colnames(counts_tab_scaled))

# get scaling factors from core gene set
counts_tab_core <- na.omit(counts_tab_scaled)

dds <- suppressMessages(DESeqDataSetFromMatrix(
    countData = round(counts_tab_core),
    colData = colData, design = ~1
))

dds <- estimateSizeFactors(dds)
size_factors <- sizeFactors(dds)

## size factors per sample, with how many core genes they rest on: the
## median-of-ratios uses only core genes with a non-zero count in every sample
## (a zero makes the gene's geometric mean 0, so DESeq2 skips it)
n_core <- nrow(counts_tab_core)
n_core_used <- sum(rowSums(round(counts_tab_core) > 0) == ncol(counts_tab_core))
MIN_CORE_GENES <- 500
sf_df <- data.frame(
    sample = colnames(counts_tab_scaled), dna_sample_id = isolate,
    size_factor = unname(size_factors), n_core_genes = n_core,
    n_core_genes_used = n_core_used, check.names = FALSE
)
if (n_core_used < MIN_CORE_GENES) {
    ## printed to stdout, which the pipeline shows as a warning
    cat(sprintf(paste(
        "Size factors rest on only %d core genes (present in every sample, with",
        "reads in every sample; %d core genes in all). Fewer than %d may give",
        "unreliable library-size normalisation: check for very divergent isolates",
        "or very shallow samples (gene_counts/size_factors.tsv)."
    ), n_core_used, n_core, MIN_CORE_GENES), "\n")
}

## one row per gene group: annotation, how widely it is carried, whether it is
## core (used for the size factors) and the length raw_counts are scaled to
gene_info <- data.frame(
    feature_id = gene_ids,
    n_isolates = rowSums(!is.na(isolate_lens)),
    n_samples = rowSums(!is.na(len_mat)),
    core = rowSums(is.na(counts_tab_scaled)) == 0,
    median_eff_length = round(median_lens, 2),
    check.names = FALSE
)
if (!is.null(opt$gpa)) {
    annot <- suppressMessages(read_csv(opt$gpa,
        col_types = cols(.default = "c"),
        col_select = any_of(c("Gene", "Non-unique Gene name", "Non.unique.Gene.name", "Annotation"))
    ))
    names(annot)[names(annot) %in% c("Non-unique Gene name", "Non.unique.Gene.name")] <- "gene_name"
    names(annot)[names(annot) == "Annotation"] <- "annotation"
    annot <- annot[match(gene_info$feature_id, annot$Gene), setdiff(names(annot), "Gene"), drop = FALSE]
    gene_info <- cbind(gene_info[, 1, drop = FALSE], annot, gene_info[, -1])
}



## get size factor-scaled counts (all genes; accessory genes stay NA)
res_df <- sweep(counts_tab_scaled, 2, size_factors, `/`)

## get nTPM values (see docs/normalisation.md):
##   x[g, s] = (counts / isolate's own gene length) / size factor
## The divisor is the plain gene (target) length, not kallisto's effective
## length (since v2.3.1): bacterial RNA-seq fragments tile the genome across
## gene boundaries, so counts are proportional to gene length; the effective
## length (length - fragment length) overstated short genes about 5-7-fold in
## a genome-placement simulation with known truth.
## i.e. reads per unit length, normalised for library size with the core-gene
## size factors (not per-sample totals, which depend on accessory gene content).
## A single global constant K puts values on a TPM-like scale: per-sample
## totals average 1e6 across samples. K is identical for every gene and sample,
## so it does not affect any comparison.
rate_df <- sweep(counts_tab / gene_lengths_tab, 2, size_factors, `/`)
K <- 1e6 / mean(colSums(rate_df, na.rm = TRUE))
ntpm_df <- rate_df * K


## NB: all outputs are on a linear scale (no log transform); downstream steps
## (e.g. umap.R) apply their own transform where needed.

## convert rownames to column
res_df <- tibble::rownames_to_column(as.data.frame(res_df), "feature_id")
ntpm_df <- tibble::rownames_to_column(as.data.frame(ntpm_df), "feature_id")
counts_tab_scaled <- tibble::rownames_to_column(as.data.frame(
    counts_tab_scaled
), "feature_id")

write.table(
    counts_tab_scaled, file.path(outdir, "raw_counts.tsv"),
    col.names = TRUE, row.names = FALSE,
    sep = "\t", quote = FALSE
)

write.table(
    res_df, file.path(outdir, "norm_counts.tsv"),
    col.names = TRUE, row.names = FALSE,
    sep = "\t", quote = FALSE
)

write.table(
    sf_df, file.path(outdir, "size_factors.tsv"),
    col.names = TRUE, row.names = FALSE,
    sep = "\t", quote = FALSE
)

write.table(
    gene_info, file.path(outdir, "gene_info.tsv"),
    col.names = TRUE, row.names = FALSE,
    sep = "\t", quote = FALSE, na = "NA"
)

write.table(
    ntpm_df, file.path(outdir, "ntpm.tsv"),
    col.names = TRUE, row.names = FALSE,
    sep = "\t", quote = FALSE
)
